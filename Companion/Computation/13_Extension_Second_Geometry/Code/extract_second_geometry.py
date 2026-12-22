from pathlib import Path
import csv,json,hashlib,collections
import numpy as np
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
def color(c):return tuple(c) if isinstance(c,(list,tuple)) else (c,c,c)
def center(o):return ((o['x0']+o['x1'])/2,(o['top']+o['bottom'])/2)
def inside(p,b):return b[0]<=p[0]<=b[1] and b[2]<=p[1]<=b[3]
def writecsv(file,rows):
 with file.open('w',newline='',encoding='utf-8-sig') as f:w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
def thermal(page):
 frame=(326.5398002,488.3388002,422.2271891,538.4731891)
 boxes=[(380.98,425.66,425.57,471.95),(433.76,477.32,425.40,471.87),(433.46,477.90,477.45,492.05)]
 colors=[(0.,0.,0.),(1.,0.,0.),(0.,0.,1.),(1.,0.,1.),(0.,.502,0.)]
 rows=[];raw=[];counts=[]
 for distance,c in zip([10,30,50,70,90],colors):
  for sign in [-1,1]:
   fragments=[]
   for o in page.curves+page.lines:
    if not o['stroke'] or o['fill'] or color(o['stroking_color'])!=c:continue
    if o['x0']<frame[0]-.03 or o['x1']>frame[1]+.03 or o['top']<frame[2] or o['bottom']>frame[3]:continue
    if any(inside(center(o),box) for box in boxes):continue
    if sign<0:
     if len(o['pts'])<100 or o['width']<150:continue
    else:
     if len(o['pts'])>20 or o['width']>8 or o['height']>15:continue
     if o['top']<frame[2]+10 or o['bottom']>frame[3]-8:continue
     if c==(0.,0.,0.) and o['height']<.01 and (abs(o['x0']-frame[0])<.05 or abs(o['x1']-frame[1])<.05):continue
     if c==(0.,0.,0.) and o['height']<.01 and abs(o['top']-528.653289)<.04:continue
    fragments.append(o)
   points={tuple(p) for o in fragments for p in o['pts']};group=collections.defaultdict(list)
   for x,y in points:group[400*(x-frame[0])/(frame[1]-frame[0])].append(400*(frame[3]-y)/(frame[3]-frame[2]))
   vals=sorted((t,float(np.mean(v))) for t,v in group.items());assert len(vals)>30 and vals[0][0]>=-.01 and 395<vals[-1][0]<400.01,(distance,sign,len(vals),vals[:1],vals[-1:])
   assert max(v for _,v in vals)<340 and min(v for _,v in vals)>25
   for t,v in vals:rows.append({'label_distance_mm':sign*distance,'time_s':t,'temperature_C':v,'data_status':'graph_extracted_experiment','pdf_page':7,'figure':'Fig6b','plate_thickness_mm':10,'line_style':'solid' if sign<0 else 'dashed'})
   counts.append({'label_distance_mm':sign*distance,'points':len(vals),'fragments':len(fragments),'first_time_s':vals[0][0],'last_time_s':vals[-1][0],'peak_temperature_C':max(v for _,v in vals),'peak_time_s':max(vals,key=lambda p:p[1])[0]})
   raw.append({'label_distance_mm':sign*distance,'fragments_pdf_points':[o['pts'] for o in fragments]})
 return rows,{'frame_pdf_points':frame,'axis_time_s':[0,400],'axis_temperature_C':[0,400],'excluded_boxes':boxes,'curves':counts,'raw':raw,'ambient_reference_exclusion':'Black horizontal dashed line at PDF top528.653289 is a separate ambient reference line, visually verified and excluded from the positive-side temperature curve.'}
PANELS={
 'top':{'frame':(116.0055,274.2615,70.8286,184.3576),'legend':(211.05,263.4,81.65,101.22),'x_ticks_pt':[120.3380004,164.3044004,208.2712004,252.2780004],'y_ticks_pt':[184.3379891,157.5826891,130.8667891,104.1914891,77.5562891]},
 'bottom':{'frame':(329.1696,488.3846,68.6704,184.6764),'legend':(426.57,478.36,81.85,101.54),'x_ticks_pt':[333.5417005,377.7487005,421.9938005,466.2409005],'y_ticks_pt':[184.6568894,157.3423894,130.0284894,102.7935894,75.5186894]}}
def stress(page):
 rows=[];raw=[]
 for surface,p in PANELS.items():
  xfit=np.polyfit(p['x_ticks_pt'],[0,50,100,150],1);yfit=np.polyfit(p['y_ticks_pt'],[-200,-100,0,100,200],1);p['x_affine']=xfit.tolist();p['y_affine']=yfit.tolist();p['tick_fit_max_x_mm']=float(max(abs(np.polyval(xfit,p['x_ticks_pt'])-[0,50,100,150])));p['tick_fit_max_stress_MPa']=float(max(abs(np.polyval(yfit,p['y_ticks_pt'])-[-200,-100,0,100,200])))
  for sign in [-1,1]:
   c=((0.,0.,0.) if sign<0 else (1.,0.,0.)) if surface=='top' else ((0.,0.,1.) if sign<0 else (1.,0.,1.))
   objects=page.rects if surface=='top' and sign<0 else page.curves;markers=[]
   for o in objects:
    if not o['fill'] or color(o['non_stroking_color'])!=c:continue
    if surface=='top':sizeok=2.1<o['width']<2.9 and 2.0<o['height']<2.7
    else:sizeok=2.85<o['width']<3.25 and 2.35<o['height']<2.75
    if not sizeok or not inside(center(o),p['frame']) or inside(center(o),p['legend']):continue
    markers.append(o)
   markers.sort(key=lambda o:center(o)[0]);assert len(markers)==(16 if surface=='top' else 15),(surface,sign,len(markers))
   for index,o in enumerate(markers,1):
    x,y=center(o);candidates=[]
    for line in page.lines:
     if color(line['stroking_color'])!=c or line['height']>.01 or not 1.5<line['width']<4:continue
     cx=(line['x0']+line['x1'])/2;cy=line['top']
     if abs(cx-x)>.18 or abs(cy-y)>20:continue
     attached=[stem for stem in page.lines if stem['width']<.01 and stem['height']>.01 and color(stem['stroking_color'])==c and abs(stem['x0']-cx)<.1 and min(abs(stem['top']-cy),abs(stem['bottom']-cy))<.1]
     if attached:candidates.append(line)
    candidates.sort(key=lambda v:v['top']);assert len(candidates)==2,(surface,sign,index,x,y,len(candidates))
    lower=float(np.polyval(yfit,candidates[1]['top']));upper=float(np.polyval(yfit,candidates[0]['top']));v=float(np.polyval(yfit,y));xa=float(np.polyval(xfit,x));assert lower<=v<=upper
    id=f'fig7_{surface}_{"negative" if sign<0 else "positive"}_{index:02d}'
    rows.append({'point_id':id,'surface':surface,'side':sign,'absolute_x_graph_mm':xa,'x_mm':sign*xa,'stress_MPa':v,'error_lower_MPa':lower,'error_upper_MPa':upper,'error_minus_MPa':v-lower,'error_plus_MPa':upper-v,'component':'S11','plate_thickness_mm':10,'pdf_page':8,'figure':'Fig7a' if surface=='top' else 'Fig7b','data_status':'graph_extracted_experiment','errorbar_meaning':'not_reported'})
    raw.append({'point_id':id,'center_pdf_points':[x,y],'caps_pdf_points':[[k['x0'],k['x1'],k['top']] for k in candidates]})
 return rows,{'panels':PANELS,'raw':raw,'coordinate_rule':'The source uses absolute x on the horizontal axes. The legend assigns the sign. Values near zero retain plotted deviations rather than snapping to a nominal coordinate.','errorbar_rule':'Actual same-color horizontal caps require attached vertical stems. The bar statistic is unspecified.'}
with pdfplumber.open(PDF) as doc:
 temperatures,tmeta=thermal(doc.pages[6]);stresses,smeta=stress(doc.pages[7])
writecsv(OUT/'exp_10mm_temperature.csv',temperatures);writecsv(OUT/'exp_10mm_surface_stress.csv',stresses)
meta={'source_pdf':PDF.name,'doi':'10.1016/j.ijfatigue.2022.106992','sha256':hashlib.sha256(PDF.read_bytes()).hexdigest(),'thermal':tmeta,'stress':smeta,'precision':'Coordinates retain the precision of the vector graphics. Thermocouple positions follow the stated coordinate model.','counts':{'thermal_points':len(temperatures),'stress_points':len(stresses)}}
(OUT/'extraction_provenance.json').write_text(json.dumps(meta,indent=2),'utf-8');print(json.dumps({'curves':tmeta['curves'],'counts':meta['counts']},indent=2))
