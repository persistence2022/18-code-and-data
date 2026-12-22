from abaqusConstants import DOUBLE_PRECISION as _DOUBLE

def field_value_data(value):
    if getattr(value,'precision',None)==_DOUBLE:
        return value.dataDouble
    return value.data


import argparse
import bisect
import csv
import json
import math
from collections import defaultdict
from pathlib import Path

from abaqusConstants import CENTROID, ELEMENT_NODAL, ON
from odbAccess import openOdb


def read_json(path):
    return json.loads(Path(path).read_text(encoding="utf-8-sig"))


def write_json(path, value):
    Path(path).write_text(json.dumps(value, indent=2, ensure_ascii=True,
                                    allow_nan=False) + "\n", encoding="utf-8")


def write_csv(path, columns, rows):
    with Path(path).open("w", newline="", encoding="utf-8-sig") as stream:
        writer = csv.writer(stream)
        writer.writerow(columns)
        writer.writerows(rows)


def scalar(value):
    data = field_value_data(value)
    try:
        return float(data)
    except (TypeError, ValueError):
        return float(data[0])


def temperatures(frame):
    key = "NT11" if "NT11" in frame.fieldOutputs else "NT"
    if key not in frame.fieldOutputs:
        raise RuntimeError("Nodal temperature output NT/NT11 is missing.")
    result = {}
    for value in frame.fieldOutputs[key].values:
        label = int(value.nodeLabel)
        if label in result:
            raise RuntimeError("Repeated node labels across instances are unsupported: %s" % label)
        result[label] = scalar(value)
    return result


def metadata_steps(meta):
    steps = meta.get("steps", [])
    return {str(item["name"]): item for item in steps}


def step_start(step, info):
    return float(info.get("start_s", getattr(step, "totalTime", 0.0)))


def probe_value(probe, nodal):
    labels = [int(n) for n in probe["node_labels"]]
    weights = [float(w) for w in probe["weights"]]
    if not labels or len(labels) != len(weights):
        raise ValueError("Invalid interpolation nodes/weights for probe " + str(probe["name"]))
    if abs(sum(weights) - 1.0) > 1.e-7:
        raise ValueError("Probe weights do not sum to one: " + str(probe["name"]))
    missing = [n for n in labels if n not in nodal]
    if missing:
        raise RuntimeError("Probe %s missing temperature nodes %s" % (probe["name"], missing))
    return sum(w * nodal[n] for n, w in zip(labels, weights))


def pass_end_steps(meta, odb):
    
    selected = {}
    for item in meta.get("steps", []):
        name = str(item["name"])
        pid = int(item.get("pass_id", 0))
        if item.get("kind") == "weld" and pid > 0 and name in odb.steps:
            selected[pid] = name
    return selected


def thermal_snapshot_rows(writer, state, step_name, pid, time, nodal, nodes):
    available = 0
    for label, xyz in sorted(nodes.items()):
        has_temperature = label in nodal
        available += int(has_temperature)
        writer.writerow([state, step_name, pid, time, label, *xyz,
                         nodal.get(label), has_temperature])
    return {"state": state, "step_name": step_name, "pass_id": pid, "time_s": time,
            "node_count": len(nodes), "temperature_available_nodes": available}


def export_thermal(run_dir, heat, mesh, meta):
    steps = metadata_steps(meta)
    probes = mesh.get("probes", [])
    if not probes:
        raise ValueError("mesh.json must include at least one temperature probe.")
    probe_summaries = {str(p["name"]): {"peak_temperature_C": -math.inf,
                         "peak_time_s": None, "final_temperature_C": None}
                       for p in probes}
    peak, minimum, peak_time = -math.inf, math.inf, None
    final_values, final_time, frame_count = {}, 0.0, 0
    step_summaries = []
    nodes = {int(row[0]): [float(v) for v in row[1:4]] for row in mesh["nodes"]}
    pass_ends = {name: pid for pid, name in pass_end_steps(meta, heat).items()}
    snapshot_states = []
    peak_snapshot = None
    history_path = run_dir / "temperature_history.csv"
    snapshot_path = run_dir / "thermal_snapshots.csv"
    with history_path.open("w", newline="", encoding="utf-8-sig") as stream, \
            snapshot_path.open("w", newline="", encoding="utf-8-sig") as snapshot_stream:
        writer = csv.writer(stream)
        snapshot_writer = csv.writer(snapshot_stream)
        snapshot_writer.writerow(["state", "step_name", "pass_id", "time_s", "node_id",
                                  "x_mm", "y_mm", "z_mm", "temperature_C", "temperature_available"])
        writer.writerow(["time_s", "probe_name", "label_distance_mm", "x_mm",
                         "y_mm", "z_mm", "temperature_C"])
        for name, step in heat.steps.items():
            info = steps.get(name, {})
            start = step_start(step, info)
            local_peak = -math.inf
            for frame in step.frames:
                nodal = temperatures(frame)
                if not nodal:
                    raise RuntimeError("Empty nodal temperature field in " + name)
                time = start + float(frame.frameValue)
                max_temp, min_temp = max(nodal.values()), min(nodal.values())
                if max_temp > peak:
                    peak, peak_time = max_temp, time
                    peak_snapshot = (name, int(info.get("pass_id", 0)), time, dict(nodal))
                minimum = min(minimum, min_temp)
                local_peak = max(local_peak, max_temp)
                for probe in probes:
                    value = probe_value(probe, nodal)
                    pname = str(probe["name"])
                    writer.writerow([time, pname, probe.get("label_distance_mm", ""),
                                     probe["x_mm"], probe["y_mm"], probe["z_mm"], value])
                    ps = probe_summaries[pname]
                    if value > ps["peak_temperature_C"]:
                        ps["peak_temperature_C"], ps["peak_time_s"] = value, time
                    ps["final_temperature_C"] = value
                final_values, final_time = nodal, time
                frame_count += 1
            step_summaries.append({"name": name, "kind": info.get("kind"),
                                   "frames": len(step.frames), "end_time_s": final_time,
                                   "peak_temperature_C": local_peak})
            if name in pass_ends:
                pid = pass_ends[name]
                snapshot_states.append(thermal_snapshot_rows(snapshot_writer,
                    "PASS_%d_WELD_END" % pid, name, pid, final_time, final_values, nodes))
            elif name == "COOL_FINAL":
                snapshot_states.append(thermal_snapshot_rows(snapshot_writer,
                    "COOL_FINAL", name, int(info.get("pass_id", 0)), final_time, final_values, nodes))
        if peak_snapshot is not None:
            name, pid, time, nodal = peak_snapshot
            snapshot_states.append(thermal_snapshot_rows(snapshot_writer,
                "GLOBAL_PEAK", name, pid, time, nodal, nodes))
    summary = {"odb": "heat.odb", "temperature_history_csv": history_path.name,
               "time_history_scope": "Every saved frame including step-zero frames; boundary times may repeat.",
               "global_peak_temperature_C": peak, "global_peak_time_s": peak_time,
               "global_min_temperature_C": minimum,
               "final_min_temperature_C": min(final_values.values()),
               "final_max_temperature_C": max(final_values.values()),
               "final_time_s": final_time, "total_duration_s": final_time,
               "step_count": len(step_summaries), "frame_count": frame_count,
               "node_count": len(final_values), "probes": probe_summaries,
               "steps": step_summaries,
               "snapshots": {"csv": snapshot_path.name, "states": snapshot_states,
                             "state_count": len(snapshot_states),
                             "pass_end_definition": "Last saved frame of the final weld step of each pass; these are hot pass-end states, not individually cooled residual states.",
                             "global_peak_definition": "Actual saved nodal field at the first occurrence of the largest nodal temperature across all saved thermal frames; captured during the existing history traversal.",
                             "missing_values": "Unavailable nodal temperatures are blank and temperature_available is false; no value is fabricated."}}
    write_json(run_dir / "thermal_summary.json", summary)
    return summary


def expected_active(info):
    expected = info.get("expected_active_elements")
    if expected is None:
        expected = info.get("expected_active_element_count")
    if expected is None:
        return None, None
    if isinstance(expected, (int, float)):
        return int(expected), None
    labels = {int(label) for label in expected}
    return len(labels), labels


def stress_values(frame, position):
    if "S" not in frame.fieldOutputs:
        raise RuntimeError("Stress output S is missing.")
    return frame.fieldOutputs["S"].getSubset(position=position, readOnly=ON).values


def averaged_nodal_stresses(frame):
    totals = {}
    counts = defaultdict(int)
    for value in stress_values(frame, ELEMENT_NODAL):
        label = int(value.nodeLabel)
        data = [float(v) for v in field_value_data(value)]
        if len(data) < 3:
            raise RuntimeError("Three-dimensional stress components are required.")
        if label not in totals:
            totals[label] = [0.0] * len(data)
        for i, number in enumerate(data):
            totals[label][i] += number
        counts[label] += 1
    return {n: [v / counts[n] for v in data] for n, data in totals.items()}


def surface_rows(state, frame, nodes, section_y=None):
    
    
    y_min = min(p[1] for p in nodes.values())
    y_max = max(p[1] for p in nodes.values())
    z_min = min(p[2] for p in nodes.values())
    z_max = max(p[2] for p in nodes.values())
    y_mid = 0.5 * (y_min + y_max) if section_y is None else float(section_y)
    tol = max(1.e-8, max(y_max-y_min, z_max-z_min) * 1.e-8)
    nodal = averaged_nodal_stresses(frame)
    rows = []
    for surface, z in [("top", z_max), ("bottom", z_min)]:
        selected = [(n, p) for n, p in nodes.items()
                    if abs(p[1]-y_mid) <= tol and abs(p[2]-z) <= tol and n in nodal]
        if not selected:
            raise RuntimeError("No active nodes on %s y-midplane surface line." % surface)
        for n, p in sorted(selected, key=lambda pair: pair[1][0]):
            data = nodal[n]
            rows.append([state, surface, n, p[0], p[1], p[2], data[0], data[1], data[2]])
    return rows, {"y_mm": y_mid, "top_z_mm": z_max, "bottom_z_mm": z_min,
                  "node_selection_tolerance_mm": tol}


def centroid_rows(state, frame, elements):
    rows = []
    for value in stress_values(frame, CENTROID):
        label = int(value.elementLabel)
        info = elements[label]
        data = [float(v) for v in field_value_data(value)]
        data += [0.0] * (6-len(data))
        rows.append([state, label, info.get("pass_id", 0), info.get("segment", ""),
                     *info["center"], *data[:6], float(value.mises)])
    return sorted(rows, key=lambda row: row[1])


def plastic_rows(index, name, kind, time, frame, elements):
    if "PEEQ" not in frame.fieldOutputs:
        raise RuntimeError("PEEQ output is missing in " + name)
    groups = defaultdict(list)
    group_labels = defaultdict(set)
    for value in frame.fieldOutputs["PEEQ"].values:
        label = int(value.elementLabel)
        pid = int(elements[label].get("pass_id", 0))
        for key in [-1, pid]:
            groups[key].append(scalar(value))
            group_labels[key].add(label)
    rows = []
    for pid in sorted(groups):
        values = groups[pid]
        rows.append([index, name, kind, time, "all" if pid == -1 else "pass",
                     pid, len(group_labels[pid]), max(values), sum(values)/len(values)])
    return rows


def ranges_from_surface(rows):
    result = {}
    for state in sorted({r[0] for r in rows}):
        result[state] = {}
        for surface in ["top", "bottom"]:
            chosen = [r for r in rows if r[0] == state and r[1] == surface]
            if not chosen:
                continue
            result[state][surface] = {}
            for offset, component in [(6,"S11_MPa"), (7,"S22_MPa"), (8,"S33_MPa")]:
                low = min(chosen, key=lambda r: r[offset])
                high = max(chosen, key=lambda r: r[offset])
                result[state][surface][component] = {
                    "min": low[offset], "min_x_mm": low[3], "min_node": low[2],
                    "max": high[offset], "max_x_mm": high[3], "max_node": high[2]}
    return result


def history_at_time(series, time):
    
    if not series:
        return None
    times = [float(pair[0]) for pair in series]
    index = bisect.bisect_left(times, time)
    tolerance = max(1.e-10, abs(time)*1.e-10)
    if index < len(times) and abs(times[index]-time) <= tolerance:
        return float(series[index][1])
    if index > 0 and abs(times[index-1]-time) <= tolerance:
        return float(series[index-1][1])
    if index == 0 or index == len(times):
        return None
    ta, tb = times[index-1], times[index]
    va, vb = float(series[index-1][1]), float(series[index][1])
    return va+(vb-va)*(time-ta)/(tb-ta)


def export_energy(run_dir, mech, meta, cfg):
    names = ["ALLAE", "ALLIE", "ALLSE", "ALLPD", "ALLWK"]
    steps = metadata_steps(meta)
    records, missing_steps = [], []
    for index, (name, step) in enumerate(mech.steps.items(), 1):
        candidates = [(key, region) for key, region in step.historyRegions.items()
                      if "ALLAE" in region.historyOutputs and "ALLIE" in region.historyOutputs]
        if len(candidates) > 1:
            global_candidates = [(key, region) for key, region in candidates
                                 if key.upper() in ["ASSEMBLY ASSEMBLY", "WHOLE MODEL"]]
            if len(global_candidates) != 1:
                raise RuntimeError("Ambiguous whole-model energy history regions in " + name)
            candidates = global_candidates
        if not candidates:
            missing_steps.append(name)
            continue
        region_name, region = candidates[0]
        series = {key: list(region.historyOutputs[key].data)
                  for key in names if key in region.historyOutputs}
        times = sorted({float(pair[0]) for data in series.values() for pair in data})
        info = steps.get(name, {})
        for time in times:
            record = {"step_index": index, "step_name": name, "kind": info.get("kind", ""),
                      "time_s": step_start(step, info)+time, "step_time_s": time,
                      "history_region": region_name}
            record.update({key: history_at_time(series.get(key, []), time) for key in names})
            records.append(record)
    solver = cfg.get("solver", {})
    absolute_floor = float(solver.get("energy_ratio_min_allie_Nmm", 1.e-8))
    relative_floor = float(solver.get("energy_ratio_relative_floor", 1.e-9))
    if absolute_floor < 0 or relative_floor < 0:
        raise ValueError("Energy ratio denominator floors must be nonnegative.")
    largest_allie = max((abs(r["ALLIE"]) for r in records if r["ALLIE"] is not None), default=0.0)
    cutoff = max(absolute_floor, relative_floor*largest_allie)
    valid = []
    for record in records:
        ae, ie = record["ALLAE"], record["ALLIE"]
        included = ae is not None and ie is not None and abs(ie) > cutoff
        record["ratio_included"] = included
        record["abs_ALLAE_over_abs_ALLIE"] = abs(ae)/abs(ie) if included else None
        if included:
            valid.append(record)
    columns = ["step_index", "step_name", "kind", "time_s", "step_time_s", "history_region"]
    energy_columns = [key+"_Nmm" for key in names]
    write_csv(run_dir/"energy_history.csv", columns+energy_columns+
              ["abs_ALLAE_over_abs_ALLIE", "ratio_included"],
              [[r[key] for key in columns]+[r[key] for key in names]+
               [r["abs_ALLAE_over_abs_ALLIE"], r["ratio_included"]] for r in records])
    peak_record = max(valid, key=lambda r: r["abs_ALLAE_over_abs_ALLIE"]) if valid else None
    final_record = records[-1] if records else None
    step_ends = []
    for name in mech.steps.keys():
        selected = [r for r in records if r["step_name"] == name]
        if selected:
            step_ends.append(selected[-1])
    return {"csv": "energy_history.csv", "available_for_all_steps": not missing_steps,
            "missing_steps": missing_steps, "units": "N mm (1 N mm = 0.001 J)",
            "sampling_scope": "Saved whole-model history points; with builder frequency 999999 these are step-end samples, not every solver increment.",
            "ratio_definition": "abs(ALLAE)/abs(ALLIE)",
            "denominator_absolute_floor_Nmm": absolute_floor,
            "denominator_relative_floor": relative_floor,
            "denominator_cutoff_used_Nmm": cutoff,
            "ratio_exclusion_rule": "Exclude missing values and abs(ALLIE) <= cutoff.",
            "saved_sample_count": len(records), "ratio_sample_count": len(valid),
            "ratio_excluded_sample_count": len(records)-len(valid),
            "maximum_absolute_ratio": peak_record["abs_ALLAE_over_abs_ALLIE"] if peak_record else None,
            "maximum_ratio_percent": 100.*peak_record["abs_ALLAE_over_abs_ALLIE"] if peak_record else None,
            "maximum_ratio_sample": peak_record, "final_sample": final_record,
            "maximum_absolute_ALLAE_Nmm": max((abs(r["ALLAE"]) for r in records if r["ALLAE"] is not None), default=None),
            "step_end_samples": step_ends,
            "interpretation": "Artificial/internal energy is a numerical diagnostic; it does not establish mesh convergence or validate residual-stress accuracy."}


def export_final_nodal(run_dir, frame, nodes):
    if "U" not in frame.fieldOutputs:
        raise RuntimeError("Final displacement output U is missing.")
    displacements = {int(v.nodeLabel): [float(x) for x in field_value_data(v)]
                     for v in frame.fieldOutputs["U"].values}
    nodal_stress = averaged_nodal_stresses(frame)
    nodal_temperature = temperatures(frame)
    rows = []
    for label, xyz in sorted(nodes.items()):
        if label not in displacements or label not in nodal_temperature or label not in nodal_stress:
            raise RuntimeError("Final active node has incomplete output: %s" % label)
        u = displacements[label]
        stress = nodal_stress[label]
        rows.append(["released", label, *xyz, *u[:3], nodal_temperature[label], *stress[:3]])
    write_csv(run_dir/"final_nodal_fields.csv", ["state", "node_id", "x_mm", "y_mm", "z_mm",
              "U1_mm", "U2_mm", "U3_mm", "NT11_C", "S11_MPa", "S22_MPa", "S33_MPa"], rows)
    magnitude = {n: math.sqrt(sum(x*x for x in u[:3])) for n, u in displacements.items()}
    maximum_node = max(magnitude, key=magnitude.get)
    min_u3 = min(displacements, key=lambda n: displacements[n][2])
    max_u3 = max(displacements, key=lambda n: displacements[n][2])
    return {"csv": "final_nodal_fields.csv", "node_count": len(rows),
            "max_magnitude_mm": magnitude[maximum_node], "max_magnitude_node": maximum_node,
            "max_magnitude_coordinates_mm": nodes[maximum_node],
            "U3_min_mm": displacements[min_u3][2], "U3_min_node": min_u3,
            "U3_max_mm": displacements[max_u3][2], "U3_max_node": max_u3,
            "coordinates": "CSV x,y,z are undeformed coordinates; deformed positions equal x+U1,y+U2,z+U3.",
            "data_class": "Finite-element displacement prediction only; no primary-specimen experimental deformation validation is available."}


def export_mechanical_snapshots(run_dir, mech, nodes, meta, cfg):
    steps = metadata_steps(meta)
    selected = [("PASS_%d_WELD_END" % pid, name, pid)
                for pid, name in sorted(pass_end_steps(meta, mech).items())]
    if "RELEASE" in mech.steps:
        selected.append(("RELEASE", "RELEASE", int(steps.get("RELEASE", {}).get("pass_id", 0))))
    ys = [xyz[1] for xyz in nodes.values()]
    section_y = cfg.get("postprocess", {}).get("surface_section_y_mm", .5*(min(ys)+max(ys)))
    tolerance = max(1.e-8, (max(ys)-min(ys))*1.e-8)
    section_nodes = {label: xyz for label, xyz in nodes.items() if abs(xyz[1]-section_y) <= tolerance}
    if not section_nodes:
        raise RuntimeError("No nodes on the requested mechanical snapshot section.")
    states = []
    path = run_dir/"mechanical_pass_snapshots.csv"
    with path.open("w", newline="", encoding="utf-8-sig") as stream:
        writer = csv.writer(stream)
        writer.writerow(["state", "step_name", "pass_id", "time_s", "node_id", "x_mm", "y_mm", "z_mm",
                         "U1_mm", "U2_mm", "U3_mm", "NT11_C", "S11_MPa", "S22_MPa", "S33_MPa", "stress_available"])
        for state, name, pid in selected:
            step = mech.steps[name]
            frame = step.frames[-1]
            nodal_stress = averaged_nodal_stresses(frame)
            nodal_temperature = temperatures(frame)
            if "U" not in frame.fieldOutputs:
                raise RuntimeError("Displacement output U is missing in " + name)
            displacement = {int(v.nodeLabel): [float(x) for x in field_value_data(v)]
                            for v in frame.fieldOutputs["U"].values}
            time = step_start(step, steps.get(name, {}))+float(frame.frameValue)
            available = 0
            for label, xyz in sorted(section_nodes.items()):
                stress = nodal_stress.get(label)
                has_stress = stress is not None
                available += int(has_stress)
                u = displacement.get(label, [None, None, None])
                if stress is None:
                    stress = [None, None, None]
                writer.writerow([state, name, pid, time, label, *xyz, *u[:3],
                                 nodal_temperature.get(label), *stress[:3], has_stress])
            states.append({"state": state, "step_name": name, "pass_id": pid, "time_s": time,
                           "section_node_count": len(section_nodes), "stress_available_nodes": available})
    return {"csv": path.name, "section_y_mm": section_y, "states": states, "state_count": len(states),
            "pass_end_definition": "Last saved frame of each pass's final weld step; hot process states, not residual stress after separately cooling each pass.",
            "missing_values": "Nodes without active-element stress contributions have blank stress and stress_available=false; mask them in plots rather than interpreting them as zero stress.",
            "averaging": "Arithmetic mean of ELEMENT_NODAL extrapolated stresses from adjoining active elements.",
            "data_class": "Finite-element process predictions; these pass-wise fields are not independently measured experimental fields."}


def export_mechanical(run_dir, heat, mech, mesh, meta, cfg):
    nodes = {int(row[0]): [float(v) for v in row[1:4]] for row in mesh["nodes"]}
    elements = {int(item["id"]): item for item in mesh["elements"]}
    steps = metadata_steps(meta)
    checks, plastic = [], []
    max_temp_error = 0.0
    counts_passed, mapping_passed = True, True
    tolerance = float(cfg.get("solver", {}).get("temperature_mapping_tolerance_C", 0.005))
    for index, (name, step) in enumerate(mech.steps.items(), 1):
        info = steps.get(name, {})
        frame = step.frames[-1]
        if "S" not in frame.fieldOutputs:
            raise RuntimeError("No S field in mechanical step " + name)
        active = {int(v.elementLabel) for v in frame.fieldOutputs["S"].values}
        expected_count, expected_labels = expected_active(info)
        expectation_source = "model_meta.json"
        if expected_count is None and name == "RELEASE":
            expected_count, expected_labels = len(elements), set(elements)
            expectation_source = "all mesh elements expected after final cooling"
        count_ok = None if expected_count is None else len(active) == expected_count
        labels_ok = None if expected_labels is None else active == expected_labels
        if expected_count is None or count_ok is False or labels_ok is False:
            counts_passed = False
        check = {"index": index, "name": name, "kind": info.get("kind"),
                 "active_element_count": len(active), "expected_active_count": expected_count,
                 "active_expectation_source": expectation_source,
                 "active_count_matches": count_ok, "active_labels_match": labels_ok,
                 "temperature_step_end_max_difference_C": None}
        if name in heat.steps:
            source = temperatures(heat.steps[name].frames[-1])
            target = temperatures(frame)
            common = set(source).intersection(target)
            missing = sorted(set(source)-set(target))
            extra = sorted(set(target)-set(source))
            if not common:
                raise RuntimeError("No shared thermal/mechanical temperature nodes in " + name)
            error = max(abs(source[n]-target[n]) for n in common)
            source_duration = float(heat.steps[name].timePeriod)
            target_duration = float(step.timePeriod)
            duration_ok = abs(source_duration-target_duration) <= max(1.e-9, abs(source_duration)*1.e-9)
            check.update({"temperature_step_end_max_difference_C": error,
                          "temperature_nodes_compared": len(common),
                          "missing_mechanical_temperature_nodes": missing,
                          "extra_mechanical_temperature_nodes": extra,
                          "thermal_step_duration_s": source_duration,
                          "mechanical_step_duration_s": target_duration,
                          "step_durations_match": duration_ok})
            max_temp_error = max(max_temp_error, error)
            if error > tolerance or missing or extra or not duration_ok:
                mapping_passed = False
        elif info.get("kind") != "release" and name != "RELEASE":
            check["missing_corresponding_heat_step"] = True
            mapping_passed = False
        time = step_start(step, info) + float(frame.frameValue)
        plastic.extend(plastic_rows(index, name, info.get("kind", ""), time, frame, elements))
        checks.append(check)

    if "COOL_FINAL" not in mech.steps:
        raise RuntimeError("Mechanical ODB has no required COOL_FINAL step.")
    if "RELEASE" not in mech.steps:
        raise RuntimeError("Mechanical ODB has no required RELEASE step.")
    surfaces, centroids, section = [], [], None
    for state, name in [("clamped", "COOL_FINAL"), ("released", "RELEASE")]:
        frame = mech.steps[name].frames[-1]
        section_y = cfg.get("postprocess", {}).get("surface_section_y_mm")
        rows, section = surface_rows(state, frame, nodes, section_y)
        surfaces.extend(rows)
        centroids.extend(centroid_rows(state, frame, elements))
    write_csv(run_dir / "surface_stress.csv", ["state", "surface", "node_id", "x_mm",
              "y_mm", "z_mm", "S11_MPa", "S22_MPa", "S33_MPa"], surfaces)
    write_csv(run_dir / "element_centroid_stress.csv", ["state", "element_id", "pass_id",
              "segment", "x_mm", "y_mm", "z_mm", "S11_MPa", "S22_MPa", "S33_MPa",
              "S12_MPa", "S13_MPa", "S23_MPa", "Mises_MPa"], centroids)
    write_csv(run_dir / "plastic_history.csv", ["step_index", "step_name", "kind", "time_s",
              "group", "pass_id", "active_element_count", "max_PEEQ", "mean_PEEQ"], plastic)
    final_frame = mech.steps["RELEASE"].frames[-1]
    final_temp = temperatures(final_frame)
    max_rf = None
    if "RF" in final_frame.fieldOutputs:
        max_rf = max((math.sqrt(sum(float(x)**2 for x in field_value_data(v)))
                      for v in final_frame.fieldOutputs["RF"].values), default=0.0)
    energy = export_energy(run_dir, mech, meta, cfg)
    displacement = export_final_nodal(run_dir, final_frame, nodes)
    pass_snapshots = export_mechanical_snapshots(run_dir, mech, nodes, meta, cfg)
    return {"odb": "mech.odb", "temperature_validation_scope": "Step-end nodal values only; not a full-history verification.",
            "temperature_step_end_max_difference_C": max_temp_error,
            "temperature_validation_tolerance_C": tolerance,
            "temperature_step_end_validation_passed": mapping_passed,
            "active_element_validation_passed": counts_passed,
            "active_element_validation_coverage": sum(c["expected_active_count"] is not None for c in checks),
            "step_checks": checks, "surface_section": section,
            "surface_averaging": "Arithmetic average of ELEMENT_NODAL extrapolations across adjoining active elements.",
            "surface_stress_ranges": ranges_from_surface(surfaces),
            "final_min_temperature_C": min(final_temp.values()),
            "final_max_temperature_C": max(final_temp.values()),
            "final_max_nodal_reaction_N": max_rf,
            "anneal_temperature_C": cfg.get("material", {}).get("anneal_temperature_C"),
            "PEEQ_handling": (
                "Read stored PEEQ. The solver resets hardening memory above the configured anneal temperature; PEEQ is not total accumulated plastic deformation. PE is retained in the ODB."
                if cfg.get("material", {}).get("anneal_temperature_C") is not None else
                "Read stored material history without reset; rows report each step end and each pass."),
            "max_PEEQ_over_saved_step_ends": max(row[7] for row in plastic),
            "energy": energy,
            "final_displacement": displacement,
            "pass_snapshots": pass_snapshots,
            "exported_files": ["surface_stress.csv", "element_centroid_stress.csv", "plastic_history.csv", "energy_history.csv", "final_nodal_fields.csv", "mechanical_pass_snapshots.csv"]}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--run-dir", required=True)
    parser.add_argument("--thermal-only", action="store_true")
    args = parser.parse_args()
    run_dir = Path(args.run_dir).resolve()
    mesh = read_json(run_dir / "mesh.json")
    meta = read_json(run_dir / "model_meta.json")
    cfg = read_json(run_dir / "config.json")
    heat = openOdb(str(run_dir / "heat.odb"), readOnly=True)
    mech = None
    try:
        thermal = export_thermal(run_dir, heat, mesh, meta)
        summary = {"case_name": cfg.get("case_name"), "mode": "thermal" if args.thermal_only else "run",
                   "thermal": thermal, "mechanical": None}
        if not args.thermal_only:
            mech = openOdb(str(run_dir / "mech.odb"), readOnly=True)
            summary["mechanical"] = export_mechanical(run_dir, heat, mech, mesh, meta, cfg)
        summary["validation_passed"] = args.thermal_only or (
            summary["mechanical"]["temperature_step_end_validation_passed"] and
            summary["mechanical"]["active_element_validation_passed"])
        write_json(run_dir / "summary.json", summary)
        print("Export completed: " + str(run_dir / "summary.json"))
        if not summary["validation_passed"]:
            raise RuntimeError("Exported validation checks failed; inspect summary.json.")
    finally:
        if mech is not None:
            mech.close()
        heat.close()


if __name__ == "__main__":
    main()
