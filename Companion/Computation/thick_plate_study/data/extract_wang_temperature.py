from pathlib import Path
import csv
import json
import pdfplumber
import numpy as np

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
source=PDF
with pdfplumber.open(PDF) as document:
    page=document.pages[11]
    geometry=page.curves
panels = [
    ('left', (108.4395, 279.8795, 71.4206891, 202.6769891), 300,
     [(0.0, -10), ((1.,0.,0.),-30), ((0.,0.,1.),-50), ((1.,0.,1.),-70), ((0.,.502,0.),-90)]),
    ('right', (325.3823, 494.8483, 71.2357894, 200.9767894), 600,
     [((0.,0.,.502),10), ((.502,0.,1.),30), ((.502,0.,.502),50), ((.502,0.,0.),70), ((.502,.502,0.),90)])
]
rows, manifest = [], []
for side, (x0,x1,y0,y1), tmax, colors in panels:
    for color, label in colors:
        curves = [c for c in geometry if c['stroke'] and not c['fill'] and len(c['pts']) > 10 and c['width'] > 10
                  and c['stroking_color'] == color and c['x0'] >= x0-.01 and c['x1'] <= x1+.01
                  and c['top'] >= y0-.01 and c['bottom'] <= y1+.01]
        points = sorted({(round((x-x0)/(x1-x0)*800,6), round((y1-y)/(y1-y0)*tmax,6))
                         for c in curves for x,y in c['pts']})
        assert points and points[0][0] < .1 and points[-1][0] > 799.9, (side,label, len(points))

        times = sorted(set(t for t,_ in points))
        temps = [float(np.mean([v for t,v in points if t==tm])) for tm in times]
        for t,v in zip(times,temps):
            rows.append([side,label,t,v,'vector_digitized_EXP',12,'12a' if side=='left' else '12b'])
        peak = max(zip(times,temps),key=lambda p:p[1])
        manifest.append({'side':side,'figure_label_distance_mm':label,'points':len(times),
                         'path_fragments':len(curves),'peak_time_s':peak[0],'peak_temperature_C':peak[1],
                         'initial_C':temps[0], 'final_C':temps[-1]})
with (OUT/'exp_wang_temperature.csv').open('w',newline='',encoding='utf-8') as f:
    w=csv.writer(f);w.writerow(['side','label_distance_mm','time_s','temperature_C','data_origin','pdf_page','figure']);w.writerows(rows)
(OUT/'temperature_digitization_manifest.json').write_text(json.dumps({
    'source':source.name,'source_page':12,'coordinate_units':'PDF points, top-origin y',
    'axes':panels,'curves':manifest,
    'interpretation':'Solid experimental paths at distances of 10 to 90 mm on either side of the fusion boundary.',
    'precision':'Coordinates retain their graphical precision. The published temperature paths have no uncertainty bars.'},ensure_ascii=False,indent=2),encoding='utf-8')
print(json.dumps(manifest,indent=2))
