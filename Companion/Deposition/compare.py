from pathlib import Path
import argparse
import json
import numpy as np
import pandas as pd


def element_temperatures(companion, growth):
    replay = companion / "Portable_Weld_Replay"
    cases = json.loads((replay / "cases.json").read_text(encoding="utf-8-sig"))["cases"]
    case = next(c for c in cases if c["id"] == "plate20_contact")
    source = next(f for f in case["files"] if f["destination"] == "source_mesh.json")
    mesh = json.loads((replay / source["asset"]).read_text(encoding="utf-8-sig"))
    elements = mesh["elements"]
    nodes = mesh["nodes"]
    assert [e["id"] for e in elements] == list(range(1, 4001))
    assert [n[0] for n in nodes] == list(range(1, 5050))
    connectivity = np.asarray([e["connectivity"] for e in elements]) - 1
    activation = np.asarray([e["pass_id"] for e in elements])
    history = pd.read_csv(growth / "heating_events.csv")
    nodal = np.fromfile(growth / "nodal_temperatures.bin", dtype="<f4").reshape(-1, len(nodes))
    assert history.Event.tolist() == list(range(1, 384)) and len(nodal) == len(history)
    assert history.iloc[-8:].Name.eq("COOL_FINAL").all()
    steps = history[history.Name.str.startswith(("INTERPASS_", "COOL_FINAL"))]
    records = []
    means = {}
    for step in steps.itertuples():
        event = step.Event
        for t in (event - 1, event):
            if t not in means:
                means[t] = (nodal[t - 1].astype(float)[connectivity] - 16).mean(axis=1)
        before, after = means[event - 1], means[event]
        mask = (activation <= step.Pass)
        drop = before - after
        peak = np.where(mask, drop, -np.inf).argmax()
        elapsed = step.Time_s - history.Time_s.iloc[event - 2]
        records.append((event - 1, event, peak + 1, drop[peak], before[peak], after[peak],
                        step.Name, step.Frame, step.Saved, elapsed, mask.sum()))
    columns = "start end element max_drop_K before_C after_C step frame saved elapsed_s active".split()
    return pd.DataFrame(records, columns=columns), means


def contrasts(split, means):
    selected = split.loc[(split.Event >= 375) & split.Prediction.isin(["Endpoint", "Reference"])]
    fields = "Target Prediction Event Time Component Point Element Deposit Total Peak Unbalanced Plastic Birth"
    paths = selected[fields.split()].copy()
    assert len(paths) == 30 and np.allclose(paths.Peak, abs(paths.Total))
    paths["mean_C"] = [means[min(r.Event, 383)][r.Element - 1] for r in paths.itertuples()]
    paths["drop_K"] = [means[r.Event - 1][r.Element - 1] - r.mean_C
                       if 376 <= r.Event <= 383 else np.nan for r in paths.itertuples()]
    common = paths[paths.Target == "Fine"]
    keys = ["Event", "Element", "Point", "Component"]
    left = common[common.Prediction == "Endpoint"].set_index(keys)
    right = common[common.Prediction == "Reference"].set_index(keys)
    idx = left.index.intersection(right.index)
    terms = ["Total", "Unbalanced", "Plastic", "Birth"]
    full = left.loc[idx, terms]
    increment = right.loc[idx, terms]
    local = full - increment
    joined = pd.concat([frame.add_prefix(prefix) for frame, prefix in
                        [(local, "E_R_"), (increment, "R_F_"), (full, "E_F_")]], axis=1).reset_index()
    peaks = paths[paths.Target == "Reference"].set_index("Event").Peak
    joined["E_R_global_peak"] = joined.Event.map(peaks)
    joined["peak_gain"] = joined.E_F_Total.abs() - joined.E_R_global_peak
    joined["location_gap"] = joined.E_R_global_peak - joined.E_R_Total.abs()
    assert (joined.location_gap >= -1e-8).all()
    assert np.allclose(local.Total, local.Unbalanced + local.Plastic + local.Birth, atol=1e-8, rtol=0)
    return paths, joined


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("destination", type=Path)
    parser.add_argument("--source", type=Path, default=Path(__file__).resolve().parent.parent)
    args = parser.parse_args()
    source = args.source / "Enclosure" / "Complement"
    cooling, means = element_temperatures(args.source, source / "Growth")
    split = pd.read_csv(source / "Results" / "GrowthSplit.csv")
    fields = "Target Prediction Component Point Element Total Peak Unbalanced Plastic Birth".split()
    release = split.loc[split.Event == 384, fields]
    paths, joined = contrasts(split, means)
    output = args.destination
    output.mkdir(parents=True, exist_ok=False)
    cooling.iloc[-8:, :6].to_csv(output / "cooling.csv", index=False)
    cooling.to_csv(output / "intervals.csv", index=False)
    release.to_csv(output / "release.csv", index=False)
    paths.to_csv(output / "peak_paths.csv", index=False)
    joined.to_csv(output / "coincident.csv", index=False)


if __name__ == "__main__":
    main()
