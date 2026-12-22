from __future__ import annotations

import csv
import hashlib
import json
from collections import Counter
from pathlib import Path

import pdfplumber
import argparse
parser=argparse.ArgumentParser()
parser.add_argument('--pdf',type=Path,required=True)
parser.add_argument('--output-dir',type=Path,required=True)
args=parser.parse_args()
PDF=args.pdf.resolve()
OUT=args.output_dir.resolve()
if not PDF.is_file():parser.error('The PDF must be an existing local file.')
if OUT.exists():parser.error('Choose a new output directory.')
if Path(__file__).resolve().parent in OUT.parents:parser.error('Use a destination outside the source directory.')
OUT.mkdir(parents=True)
HERE=OUT
DOI = "10.1016/j.ijfatigue.2022.106992"
PAGE_NUMBER = 12

PANELS = {
    "12c": {
        "component": "Sxx", "direction": "transverse",
        "frame_pt": [108.9892998, 281.9013999, 247.3154890, 379.6764890],
        "experiment_legend_pt": [122.1479999, 162.8379999, 253.3589890, 285.5499890],
    },
    "12d": {
        "component": "Syy", "direction": "longitudinal",
        "frame_pt": [326.9897999, 496.3617999, 248.9708892, 378.6188892],
        "experiment_legend_pt": [339.8709997, 380.0569997, 254.8719891, 285.5499891],
    },
}

def colour(value):
    if isinstance(value, (float, int)):
        return (value, value, value)
    return tuple(value) if value is not None else None

def center(obj):
    return (obj["x0"] + obj["x1"]) / 2, (obj["top"] + obj["bottom"]) / 2

def inside(point, bounds):
    x, y = point
    left, right, top, bottom = bounds
    return left <= x <= right and top <= y <= bottom

def scale_values(x_pt, y_pt, frame):
    left, right, top, bottom = frame
    return (-120 + (x_pt - left) * 240 / (right - left),
            280 - (y_pt - top) * 560 / (bottom - top))

def error_caps(page, marker, expected_colour):

    mx, my = center(marker)
    candidates = []
    for line in page.lines:
        if not (line["height"] < .001 and 2.25 < line["width"] < 2.7):
            continue
        if colour(line["stroking_color"]) != expected_colour:
            continue
        cx = (line["x0"] + line["x1"]) / 2
        cy = line["top"]
        if abs(cx - mx) >= .15 or abs(cy - my) >= 24:
            continue
        attached = [stem for stem in page.lines
                    if stem["width"] < .001
                    and stem["height"] > .02
                    and abs(stem["x0"] - mx) < .15
                    and colour(stem["stroking_color"]) == expected_colour
                    and min(abs(stem["top"] - cy), abs(stem["bottom"] - cy)) < .025]
        if attached:
            candidates.append(line)
    candidates.sort(key=lambda line: line["top"])
    if len(candidates) != 2:
        raise ValueError(f"Expected two error caps, got {len(candidates)} at {mx,my}")
    if not candidates[0]["top"] < my < candidates[1]["top"]:
        raise ValueError("Error caps do not straddle the experimental marker")
    return candidates

def extract(page):
    rows, raw = [], []
    for figure, panel in PANELS.items():
        left, right, top, bottom = panel["frame_pt"]
        for surface, objects in [("Top", page.rects), ("Bot", page.curves)]:
            expected_colour = (0., 0., 0.) if surface == "Top" else (1., 0., 0.)
            markers = []
            for obj in objects:
                x, y = center(obj)
                if not obj["fill"] or colour(obj["non_stroking_color"]) != expected_colour:
                    continue
                size_min, size_max = (2.2, 2.8) if surface == "Top" else (2.5, 3.2)
                if not (size_min < obj["width"] < size_max and size_min < obj["height"] < size_max):
                    continue
                if not (left - 2 < x < right + 2 and top < y < bottom):
                    continue
                if inside((x, y), panel["experiment_legend_pt"]):
                    continue
                markers.append(obj)
            markers.sort(key=lambda obj: center(obj)[0])
            expected_count = 21 if surface == "Top" else 23
            if len(markers) != expected_count:
                raise ValueError(f"Unexpected marker count in {figure}/{surface}: {len(markers)}")
            for index, marker in enumerate(markers, 1):
                x_pt, y_pt = center(marker)
                caps = error_caps(page, marker, expected_colour)
                x_mm, stress = scale_values(x_pt, y_pt, panel["frame_pt"])
                upper = scale_values(x_pt, caps[0]["top"], panel["frame_pt"])[1]
                lower = scale_values(x_pt, caps[1]["top"], panel["frame_pt"])[1]
                point_id = f"fig{figure}_{surface.lower()}_{index:02d}"
                rows.append({
                    "point_id": point_id,
                    "source_pdf": PDF.name, "source_doi": DOI,
                    "pdf_page": PAGE_NUMBER, "figure": f"Fig. {figure[:-1]}({figure[-1]})",
                    "plate_thickness_mm": 20, "component": panel["component"],
                    "direction": panel["direction"], "surface": surface,
                    "x_mm": round(x_mm, 3), "stress_MPa": round(stress, 3),
                    "error_lower_MPa": round(lower, 3), "error_upper_MPa": round(upper, 3),
                    "error_minus_MPa": round(stress - lower, 3),
                    "error_plus_MPa": round(upper - stress, 3),
                    "coordinate_unit": "mm", "stress_unit": "MPa",
                    "measurement_method": "XRD_cos_alpha",
                    "reported_value": "mean_of_at_least_3_readings",
                    "data_status": "digitized_from_published_experiment",
                    "digitization_method": "native_PDF_vector_markers_and_error_caps",
                    "errorbar_meaning": "not_reported_do_not_interpret_as_95pct_CI",
                })
                raw.append({"point_id": point_id, "figure": figure, "surface": surface,
                            "marker_center_pt": [x_pt, y_pt],
                            "cap_segments_pt": [[q["x0"], q["x1"], q["top"]] for q in caps]})
    return rows, raw

def main():
    with pdfplumber.open(PDF) as doc:
        page = doc.pages[PAGE_NUMBER - 1]
        rows, raw = extract(page)
        with (HERE / "exp_wang_surface_stress.csv").open("w", encoding="utf-8-sig", newline="") as stream:
            writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
            writer.writeheader()
            writer.writerows(rows)
        provenance = {
            "source": {"pdf": PDF.name, "sha256": hashlib.sha256(PDF.read_bytes()).hexdigest(),
                       "doi": DOI, "pdf_page": PAGE_NUMBER,
                       "page_width_pt": page.width, "page_height_pt": page.height},
            "panels": PANELS, "axis_ranges": {"x_mm": [-120, 120], "stress_MPa": [-280, 280]},
            "counts": dict(Counter(f"{r['component']}_{r['surface']}" for r in rows)),
            "measurement_provenance": "Section 3.4. X-ray diffraction at mid-length. Each marker is the mean of at least three readings.",
            "selection": "Black rectangles mark the top surface and red circles the bottom surface. Caps have matching colour and a connected vertical stem.",
            "measurement_precision": "Vector coordinates retain marker positions and both bar endpoints. The statistic represented by the bars is unspecified.",
            "native_vector_geometry": raw,
        }
        (HERE / "exp_wang_surface_stress.provenance.json").write_text(
            json.dumps(provenance, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    print(json.dumps({"points": len(rows), "counts": provenance["counts"],
                      "csv": str(HERE / "exp_wang_surface_stress.csv")}, ensure_ascii=True))

if __name__ == "__main__":
    main()
