import csv
import json
import sys
from pathlib import Path

import numpy as np


def native_properties(companion):
    library = companion / "Portable_Weld_Replay"
    catalog = json.loads((library / "cases.json").read_text(encoding="utf-8-sig"))
    case = next(c for c in catalog["cases"] if c["id"] == "plate20_bilateral_gravity")
    files = {f["destination"]: library / f["asset"] for f in case["files"]}
    deck = files["bilateral_gravity_C3D8.inp"].read_text(encoding="utf-8-sig")

    def block(header):
        rows = deck.split(header + "\n", 1)[1].split("*", 1)[0].strip().splitlines()
        return np.array([row.split(",") for row in rows], dtype=float)

    nodes = block("*NODE, NSET=ALLN")
    bricks = block("*ELEMENT, TYPE=C3D8, ELSET=ALLE").astype(int)
    elastic = block("*ELASTIC")
    if not np.array_equal(nodes[:, 0], np.arange(1, len(nodes) + 1)):
        raise ValueError("Node numbering")
    if not np.array_equal(bricks[:, 0], np.arange(1, len(bricks) + 1)):
        raise ValueError("Element numbering")
    return nodes[:, 1:], bricks[:, 1:] - 1, elastic


def volume_operator(xyz):
    corners = np.array([[-1,-1,-1],[1,-1,-1],[1,1,-1],[-1,1,-1],
                        [-1,-1,1],[1,-1,1],[1,1,1],[-1,1,1]], dtype=float)
    weights = []
    gradients = []
    for point in corners / np.sqrt(3):
        factors = 1 + point * corners
        dN = corners * np.roll(factors, 1, axis=1) * np.roll(factors, 2, axis=1) / 8
        jac = xyz.transpose(0, 2, 1) @ dN
        weights.append(np.linalg.det(jac))
        gradients.append(dN @ np.linalg.inv(jac))
    w = np.stack(weights, axis=1)
    if np.any(w <= 0):
        raise ValueError("Invalid C3D8 Jacobian")
    w /= w.sum(axis=1, keepdims=True)
    op = np.einsum("eg,egai->eai", w, np.stack(gradients, axis=1))
    np.testing.assert_allclose(xyz.transpose(0, 2, 1) @ op, np.broadcast_to(np.eye(3), (len(w), 3, 3)), atol=1e-11)
    return op, w


def stress(frame, mask, weights):
    values = frame["S"].astype(float).reshape(-1, 8, 6)[mask, :, :3].mean(axis=2)
    return np.sum(values * weights, axis=1)


def main(companion, sim, output):
    xyz, cells, elastic = native_properties(companion)
    ref = sim / "frames_reference"
    left,right=("e165.npz","e167.npz") if (ref / "e165.npz").is_file() else ("e164.npz","e168.npz")
    with np.load(ref / left) as a, np.load(ref / "e166.npz") as b, np.load(ref / right) as c:
        active = np.isfinite(b["TEMP"].reshape(-1, 8)).all(axis=1)
        for frame in (a, b, c):
            if frame["U"].dtype != np.float64:
                raise ValueError("Double-precision displacements required")
            np.testing.assert_array_equal(np.isfinite(frame["TEMP"].reshape(-1, 8)), np.repeat(active[:, None], 8, axis=1))
        labels = np.flatnonzero(active) + 1
        cells = cells[active]
        op, weights = volume_operator(xyz[cells])
        mid = 0.5 * (a["U"] + c["U"])
        div = np.einsum("eai,eai->e", op, (mid - b["U"])[cells])
        T = b["NT11"].reshape(-1)[cells].mean(axis=1)
        temp = b["TEMP"].reshape(-1, 8)[active]
        np.testing.assert_allclose(temp, np.repeat(T[:, None], 8, axis=1), rtol=1e-7, atol=1e-5)
        E = np.interp(T, elastic[:, 2], elastic[:, 0])
        nu = np.interp(T, elastic[:, 2], elastic[:, 1])
        bulk = E / (3 * (1 - 2 * nu))
        predicted = bulk * div
        reference = stress(b, active, weights)
    keys = ["element", "temperature_C", "bulk_MPa", "delta_dilatation", "predicted_delta_mean_stress_MPa"]
    columns = [labels, T, bulk, div, predicted]
    paired = sim / "frames_midpoint" / "e166.npz"
    if paired.is_file():
        with np.load(paired) as d:
            np.testing.assert_array_equal(temp, d["TEMP"].reshape(-1, 8)[active])
            live = np.unique(cells)
            np.testing.assert_allclose(mid[live], d["U"][live], rtol=0, atol=1e-10)
            observed = stress(d, active, weights) - reference
        residual = observed - predicted
        keys.extend(["observed_delta_mean_stress_MPa", "observed_minus_predicted_MPa"])
        columns.extend([observed, residual])
        k = np.argmax(abs(residual))
        print(f"Peak absolute residual {abs(residual[k]):.10g} MPa at element {labels[k]}")
        print(f"RMS residual {np.sqrt(np.mean(residual**2)):.10g} MPa")
    if not np.all(np.isfinite(columns)):
        raise ValueError("Nonfinite values")
    output.mkdir(parents=True, exist_ok=True)
    with (output / "dilatation.csv").open("w", encoding="utf-8", newline="") as f:
        writer = csv.writer(f)
        writer.writerow(keys)
        writer.writerows(zip(*columns))
    k = np.argmax(abs(predicted))
    print(f"{len(labels)} active elements. Maximum absolute prediction at element {labels[k]}")
    print(dict(zip(keys, [float(x[k]) for x in columns])))


if __name__ == "__main__":
    main(*map(Path, sys.argv[1:]))

