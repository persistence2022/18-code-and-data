import argparse
import csv
from pathlib import Path

import numpy as np


def trajectories():
    E, nu, yield_strength = 200000.0, 0.3, 350.0
    G = E / (2 * (1 + nu))
    bulk = E / (3 * (1 - 2 * nu))
    identity = np.array([1, 1, 1, 0, 0, 0])
    spherical = np.outer(identity, identity) / 3
    dev = np.eye(6) - spherical
    elastic = np.kron(np.eye(2), 3 * bulk * spherical + 2 * G * dev)
    weights = np.eye(12)
    full = np.eye(12)[:, [0, 6]]
    path = (full @ np.array([1e-4, 0.0]), np.zeros(12))
    for rule, second in (("free", full), ("restrained", full[:, 1:])):
        old_strain = np.zeros(12)
        old_shift = np.zeros(12)
        for step, (B, strain) in enumerate(zip((full, second), path), 1):
            stress = elastic @ strain
            adjoint = B.T @ weights
            stiffness = adjoint @ elastic @ B
            increment = strain - old_strain
            projection = B @ np.linalg.solve(stiffness, adjoint @ elastic @ increment)
            remainder = increment - projection
            displacement = np.linalg.solve(stiffness, adjoint @ (stress - old_shift))
            shift = old_shift + elastic @ B @ displacement
            balanced = stress - shift
            work = balanced @ weights @ increment
            q = np.sqrt(1.5) * np.linalg.norm(np.vstack([stress, balanced]).reshape(4, 6) @ dev, axis=1)
            assert q.max() < yield_strength
            assert np.allclose(adjoint @ balanced, 0.0, rtol=0, atol=1e-12)
            assert np.isclose(work, balanced @ weights @ remainder, rtol=0, atol=1e-12)
            defect = np.linalg.norm(remainder)
            yield (rule, step, B.shape[1], defect, q.max(), shift[0], balanced[0], work,
                   abs(balanced[0]), 0.0)
            old_shift, old_strain = shift, strain


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("destination", type=Path)
    folder = parser.parse_args().destination
    rows = list(trajectories())
    folder.mkdir(parents=True, exist_ok=False)
    fields = ("case step free_modes strain_remainder max_q_MPa shift11_MPa "
              "centre11_MPa work_N_mm formal_distance_MPa actual_error_MPa")
    with (folder / "increments.csv").open("w", encoding="utf-8", newline="") as f:
        writer = csv.writer(f, lineterminator="\n")
        writer.writerow(fields.split())
        for row in rows:
            writer.writerow([*row[:3], *(format(x, ".12g") for x in row[3:])])


if __name__ == "__main__":
    main()

