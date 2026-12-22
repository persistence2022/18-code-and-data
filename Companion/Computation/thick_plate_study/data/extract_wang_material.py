from pathlib import Path
import csv
import hashlib
import json
import numpy as np
import pdfplumber

COLORS = {
    'cp': (.894, .102, .11),
    'k': (.216, .494, .722),
    'thermal_elongation': (.302, .686, .29),
    'yield': (.502, 0., 1.),
    'E': (1., .502, 0.),
}
NOMINAL_T = [20, 100, 200, 300, 400, 500, 600, 700, 800, 900, 1000, 1200]

def extract(pdf_path, output_dir):
    with pdfplumber.open(pdf_path) as pdf:
        page = pdf.pages[5]

        x0, x1 = 110.1241, 268.2389
        y0, y1 = 209.9382999, 323.2248999

        def raw_points(obj):
            return [(float(x), float(page.height-y)) for x, y in obj['pts']]

        curves = {}
        for name in ['cp', 'k', 'thermal_elongation', 'yield']:
            candidates = [o for o in page.curves
                          if o.get('stroking_color') == COLORS[name]
                          and not o.get('fill') and o['width'] > 150
                          and 208 < o['y0'] < 250 and o['y1'] < 267
                          and 110 < o['x0'] < 114 and 267 < o['x1'] < 270]
            if len(candidates) != 1:
                raise ValueError(f'{name}: expected one data polyline, got {len(candidates)}')
            curves[name] = np.asarray(raw_points(candidates[0]))

        xs = curves['cp'][:, 0]
        if len(xs) != 12:
            raise ValueError('Expected 12 specific-heat data points')
        t_digitized = (xs-x0)/(x1-x0)*1200
        if max(abs(t_digitized-np.asarray(NOMINAL_T))) > 1.0:
            raise ValueError('Temperature marker grid differs from visual labels')

        marker_objects = {}
        for name, color in COLORS.items():
            pool = page.rects if name == 'cp' else page.curves
            objs = [o for o in pool if o.get('stroking_color') == color
                    and o.get('fill') and 110 < o['x0'] < 270
                    and 208 < o['y0'] < 267 and 1.9 < o['width'] < 3.3
                    and 1.9 < o['height'] < 2.9]
            objs.sort(key=lambda o:o['x0'])
            if len(objs) != 12:
                raise ValueError(f'{name}: expected 12 data markers, got {len(objs)}')
            marker_objects[name] = objs

        E_y = np.asarray([page.height-o['path'][0][1][1]
                          for o in marker_objects['E']])
        E_x = np.asarray([(o['x0']+2*o['x1'])/3
                          for o in marker_objects['E']])
        if max(abs(E_x-xs)) > .2:
            raise ValueError('E markers do not align with the material grid')

        vals = {name:np.interp(xs, pts[:,0], pts[:,1])
                for name,pts in curves.items()}
        cp = (vals['cp']-y0)/(y1-y0)*20*100
        k = (vals['k']-y0)/(y1-y0)*20*10
        green = (vals['thermal_elongation']-y0)/(y1-y0)*20*1e-5
        fy_raw = (vals['yield']-y0)/(y1-y0)*1600
        E_raw = (E_y-y0)/(y1-y0)*1600*1000
        fy, E = fy_raw.copy(), E_raw.copy()

        if abs(fy[-1]) < .1: fy[-1] = 0.
        if abs(E[-1]) < 1.: E[-1] = 0.

        columns = ['temperature_C', 'temperature_digitized_C',
                   'specific_heat_J_kgK', 'thermal_conductivity_W_mK',
                   'thermal_elongation_fig5', 'youngs_modulus_MPa',
                   'yield_stress_MPa', 'pdf_page', 'figure']
        rows = []
        for i, t in enumerate(NOMINAL_T):
            rows.append(dict(zip(columns, [t,round(float(t_digitized[i]),4),
                        round(float(cp[i]),3), round(float(k[i]),4),
                        float(f'{green[i]:.8g}'),round(float(E[i]),2),
                        round(float(fy[i]),4),6,'5(a)'])))
        with (output_dir/'material_wang_fig5.csv').open('w',newline='',encoding='utf-8') as stream:
            writer=csv.DictWriter(stream,fieldnames=columns)
            writer.writeheader();writer.writerows(rows)

        metadata = {
            'source_pdf':pdf_path.name,
            'source_sha256':hashlib.sha256(pdf_path.read_bytes()).hexdigest(),
            'physical_page':6,'figure':'5(a)',
            'data_status':'Coordinates from published vector graphics',
            'axis_calibration_pdf_points_bottom_origin':{'x0':x0,'x1200':x1,'y0':y0,'y20_left_y1600_right':y1},
            'temperature_grid':'Nominal temperatures follow marker positions. The table also gives the mapped temperatures.',
            'left_axis_scaling':{'specific_heat_J_kgK':100,'thermal_conductivity_W_mK':10,'thermal_elongation_fig5':1e-5},
            'right_axis_scaling':{'yield_stress_MPa':1,'youngs_modulus_MPa':1000},
            'thermal_elongation':'The plotted values use the scale in Figure 5. The constitutive model specifies their interpretation.',
            'extraction_methods':{'cp':'native polyline vertices',
                                  'k':'native polyline at visible marker x. Collinear vertices at 900/1000 omitted in PDF path',
                                  'thermal_elongation':'native polyline at visible marker x. Collinear 400 C vertex omitted in PDF path',
                                  'yield':'native polyline at visible marker x. Constant 100/200/300 C vertices omitted in PDF path',
                                  'E':'native left-triangle marker left-tip y coordinate'},
            'zero_endpoint_snapping':{'yield_raw_MPa':float(fy_raw[-1]),'E_raw_MPa':float(E_raw[-1]),'reported_zero_C':1200},
            'raw_polyline_points':{k:v.tolist() for k,v in curves.items()},
            'raw_E_anchor_points':[[float(x),float(y)] for x,y in zip(E_x,E_y)],
            'data_marker_bboxes':{name:[[o['x0'],o['y0'],o['x1'],o['y1']] for o in objs]
                                  for name,objs in marker_objects.items()},
        }
        (output_dir/'material_wang_fig5.provenance.json').write_text(
            json.dumps(metadata,indent=2,ensure_ascii=False),encoding='utf-8')
    print(json.dumps({'csv':str(output_dir/'material_wang_fig5.csv'),
                      'rows':len(rows),'first':rows[0],'last':rows[-1]},ensure_ascii=False))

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
extract(PDF,OUT)
