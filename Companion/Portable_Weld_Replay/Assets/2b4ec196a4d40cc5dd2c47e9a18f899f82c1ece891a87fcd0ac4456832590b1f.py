
import argparse
import bisect
import csv
import hashlib
import json
import math
from collections import defaultdict
from pathlib import Path


FACE_NODES = [(0, 1, 2, 3), (4, 5, 6, 7), (0, 1, 5, 4),
              (1, 2, 6, 5), (2, 3, 7, 6), (3, 0, 4, 7)]
LAYER_TOPS = [10./3., 20./3., 10.]
PASS_TOP = {1: LAYER_TOPS[0], 2: LAYER_TOPS[1], 3: LAYER_TOPS[2]}


def read_json(path):
    return json.loads(Path(path).read_text(encoding='utf-8-sig'))


def write_json(path, value):
    Path(path).write_text(json.dumps(value, indent=2, ensure_ascii=True,
                                    allow_nan=False)+'\n', encoding='utf-8')


def number(value):
    return format(float(value), '.12g')


def positive(value, name, allow_zero=False):
    value = float(value)
    if not math.isfinite(value) or value < 0 or (value == 0 and not allow_zero):
        raise ValueError(name+' must be finite and '+('nonnegative' if allow_zero else 'positive'))
    return value


def integer(value, name):
    result = int(value)
    if result != value or result < 1:
        raise ValueError(name+' must be a positive integer')
    return result


def per_pass(value, pid, name):
    if isinstance(value, list):
        if len(value) != 3:
            raise ValueError(name+' must have three entries')
        value = value[pid-1]
    return positive(value, name)


def linspace(a, b, n):
    return [a+(b-a)*i/n for i in range(n+1)]


def half_width(z):
    return .75+z*math.tan(math.pi/6.)


def mesh_parameters(cfg):
    m = cfg.get('mesh', {})
    ny = integer(m.get('ny', 10), 'mesh.ny')
    nw = integer(m.get('weld_columns', m.get('n_weld', 6)), 'mesh.weld_columns')
    near = integer(m.get('near_base_columns', m.get('n_near_base', 4)), 'mesh.near_base_columns')
    mid_spacing = positive(m.get('mid_dx_mm', 5.), 'mesh.mid_dx_mm')
    max_dz = positive(m.get('max_dz_mm', 3.5), 'mesh.max_dz_mm')
    if ny % 2:
        raise ValueError('mesh.ny must be even to include the y=20 mm measurement section')
    if nw % 6:
        raise ValueError('mesh.weld_columns must be divisible by six for 2/3 bead subdivisions')
    mid = max(1, int(math.ceil(30./mid_spacing)))
    return {'ny': ny, 'weld_columns': nw, 'near_base_columns': near,
            'mid_columns': mid, 'mid_dx_mm': 30./mid, 'far_dx_mm': 10.,
            'max_dz_mm': max_dz}


def build_mesh(cfg):
    pars = mesh_parameters(cfg)
    ny, nw, near = pars['ny'], pars['weld_columns'], pars['near_base_columns']
    zs = [0.]
    layer_for_k = []
    bottom = 0.
    for layer, top in enumerate(LAYER_TOPS):
        count = int(math.ceil((top-bottom)/pars['max_dz_mm']))
        zs.extend(linspace(bottom, top, count)[1:])
        layer_for_k.extend([layer]*count)
        bottom = top
    ys = linspace(0., 40., ny)

    def x_row(z):
        w = half_width(z)
        positive_x = (linspace(w, 20., near) +
                      linspace(20., 50., pars['mid_columns'])[1:] +
                      linspace(50., 170., 12)[1:])
        return [-x for x in reversed(positive_x)]+linspace(-w, w, nw)[1:]+positive_x[1:]

    x_rows = [x_row(z) for z in zs]
    nx = len(x_rows[0])-1
    outer_columns = near+pars['mid_columns']+12
    nodes = []
    lookup = {}
    for k, z in enumerate(zs):
        for j, y in enumerate(ys):
            for i, x in enumerate(x_rows[k]):
                label = len(nodes)+1
                nodes.append([label, x, y, z])
                lookup[(i, j, k)] = label
    elements = []
    sets = defaultdict(list)
    volume_by_pass = defaultdict(float)
    for k in range(len(zs)-1):
        z0, z1 = zs[k:k+2]
        for j in range(ny):
            y0, y1 = ys[j:j+2]
            for i in range(nx):
                left0, right0 = x_rows[k][i:i+2]
                left1, right1 = x_rows[k+1][i:i+2]
                wb, wt, h = right0-left0, right1-left1, z1-z0
                if min(wb, wt, h, y1-y0) <= 0:
                    raise ValueError('Nonpositive mapped cell dimension')
                area = (wb+wt)*h*.5
                volume = area*(y1-y0)
                
                cz = z0+h*(wb+2*wt)/(3*(wb+wt))
                cx = h*(right0*right0+right0*right1+right1*right1-
                        left0*left0-left0*left1-left1*left1)/(6*area)
                wc = i-outer_columns
                pid = 0
                if 0 <= wc < nw:
                    layer = layer_for_k[k]
                    pid = layer+1
                conn = [lookup[t] for t in [(i,j,k),(i+1,j,k),(i+1,j+1,k),(i,j+1,k),
                         (i,j,k+1),(i+1,j,k+1),(i+1,j+1,k+1),(i,j+1,k+1)]]
                eid = len(elements)+1
                element = {'id': eid, 'connectivity': conn, 'conn': conn, 'pass_id': pid,
                           'segment': j+1 if pid else 0,
                           'center': [cx, .5*(y0+y1), cz], 'volume': volume,
                           'volume_mm3': volume, 'grid_index': [i,j,k]}
                elements.append(element)
                sets['PASS_%d' % pid].append(eid)
                if pid:
                    sets['WELD'].append(eid)
                    sets['P%d_SEG_%03d' % (pid,j+1)].append(eid)
                volume_by_pass[pid] += volume

    total_volume = math.fsum(e['volume'] for e in elements)
    weld_volume = math.fsum(e['volume'] for e in elements if e['pass_id'])
    analytical_weld = 40.*(1.5*10.+math.tan(math.pi/6.)*10.**2)
    if abs(total_volume-340.*40.*10.) > 1.e-6 or abs(weld_volume-analytical_weld) > 1.e-6:
        raise ValueError('Exact trapezoid volume check failed')
    face_map = defaultdict(list)
    for e in elements:
        for face, idx in enumerate(FACE_NODES, 1):
            key = tuple(sorted(e['connectivity'][n] for n in idx))
            face_map[key].append((e['id'], face))
    if any(len(sides)>2 for sides in face_map.values()):
        raise ValueError('Nonmanifold mesh face')
    adjacency = {e['id']:[] for e in elements}
    for sides in face_map.values():
        for eid, face in sides:
            other = [pair[0] for pair in sides if pair[0] != eid]
            adjacency[eid].append((face, other[0] if other else None))

    nsets = {'BOTTOM': [], 'TOP_CLAMPS': [], 'ANCHOR_A': [], 'ANCHOR_B': [], 'ANCHOR_C': []}
    for label, x, y, z in nodes:
        if abs(z) < 1.e-8: nsets['BOTTOM'].append(label)
        if abs(z-10.) < 1.e-8 and 120.-1.e-8 <= abs(x) <= 150.+1.e-8:
            nsets['TOP_CLAMPS'].append(label)
        for name, xyz in [('ANCHOR_A',(-170.,0.,0.)),('ANCHOR_B',(170.,0.,0.)),
                          ('ANCHOR_C',(-170.,40.,0.))]:
            if max(abs(a-b) for a,b in zip([x,y,z],xyz)) < 1.e-8:
                nsets[name].append(label)
    if any(len(nsets[name]) != 1 for name in ['ANCHOR_A','ANCHOR_B','ANCHOR_C']):
        raise ValueError('Could not identify the three release anchors')
    probes = []
    offset = float(cfg.get('probes', {}).get('fusion_offset_mm', half_width(10.)))
    labels = cfg.get('probes', {}).get('label_distances_mm', [-90,-70,-50,-30,-10,10,30,50,70,90])
    top_x = x_rows[-1]
    for d in labels:
        d = float(d)
        if d == 0: raise ValueError('A signed nonzero probe distance is required')
        x = math.copysign(offset+abs(d), d)
        if not top_x[0] <= x <= top_x[-1]: raise ValueError('Probe outside plate')
        i = bisect.bisect_left(top_x, x)
        if i<len(top_x) and abs(top_x[i]-x)<1.e-8:
            ns, weights = [lookup[(i,ny//2,len(zs)-1)]], [1.]
        else:
            lo, hi = i-1, i
            w = (x-top_x[lo])/(top_x[hi]-top_x[lo])
            ns = [lookup[(lo,ny//2,len(zs)-1)],lookup[(hi,ny//2,len(zs)-1)]]
            weights = [1.-w,w]
        probes.append({'name':'TC_%s' % format(d,'+g'), 'label_distance_mm':d,
                       'x_mm':x,'y_mm':20.,'z_mm':10.,'node_labels':ns,'weights':weights,
                       'node_coordinates_mm':[nodes[n-1][1:] for n in ns],
                       'mapping':'linear interpolation in x at y=20,z=10',
                       'fusion_offset_mm':offset})
    mesh = {'nodes':nodes,'elements':elements,'probes':probes,
            'node_sets':nsets,'element_sets':dict(sets),'parameters':pars,
            'axes':{'x':'transverse','y':'welding direction','z':'thickness'},
            'coordinates':{'x_rows_mm':x_rows,'y_mm':ys,'z_mm':zs},
            'checks':{'total_volume_mm3':total_volume,'analytical_volume_mm3':136000.,
                      'weld_volume_mm3':weld_volume,'analytical_weld_volume_mm3':analytical_weld,
                      'volume_by_pass_mm3':dict(volume_by_pass),
                      'nonmanifold_faces':0,'interior_face_count':sum(len(v)==2 for v in face_map.values()),
                      'external_face_count':sum(len(v)==1 for v in face_map.values())}}
    return mesh, adjacency


def read_material(cfg, config_path):
    material = cfg.get('material', {})
    if not material.get('table_csv'):
        raise ValueError('material.table_csv is required')
    source = Path(material['table_csv'])
    if not source.is_absolute(): source = config_path.parent/source
    with source.open(newline='',encoding='utf-8-sig') as stream:
        table = [{k:float(row[k]) for k in ['temperature_C','specific_heat_J_kgK',
                  'thermal_conductivity_W_mK','thermal_elongation_fig5',
                  'youngs_modulus_MPa','yield_stress_MPa']} for row in csv.DictReader(stream)]
    table.sort(key=lambda r:r['temperature_C'])
    if len(table)<2 or any(table[i]['temperature_C']>=table[i+1]['temperature_C'] for i in range(len(table)-1)):
        raise ValueError('Material table temperatures must be strictly increasing')
    if abs(table[-1]['temperature_C']-1200.)>1.e-6:
        raise ValueError('This implementation expects the published table to end at 1200 C')
    if table[0]['yield_stress_MPa']<=0: raise ValueError('Reference yield stress must be positive')
    floor_E=positive(material.get('E_floor_MPa',100.),'material.E_floor_MPa')
    floor_y=positive(material.get('yield_floor_MPa',1.),'material.yield_floor_MPa')
    chaboche = {'sigma0_MPa':503.06,'C1_MPa':16907.,'gamma1':64.008,
                'C2_MPa':21607.,'gamma2':461.79,'Qinf_MPa':-67.44,'b':1.048}
    chaboche.update(material.get('chaboche',{}))
    chaboche={k:float(v) for k,v in chaboche.items()}
    ref_yield = table[0]['yield_stress_MPa']
    for row in table:
        if min(row['specific_heat_J_kgK'],row['thermal_conductivity_W_mK'])<=0:
            raise ValueError('Thermal material properties must be positive')
        factor = max(row['yield_stress_MPa']/ref_yield, floor_y/chaboche['sigma0_MPa'])
        row.update({'E_input_MPa':max(row['youngs_modulus_MPa'],floor_E),
                    'sigma0_input_MPa':chaboche['sigma0_MPa']*factor,
                    'C1_input_MPa':chaboche['C1_MPa']*factor,
                    'C2_input_MPa':chaboche['C2_MPa']*factor,
                    'Qinf_input_MPa':chaboche['Qinf_MPa']*factor,
                    'strength_scale':factor})
    extended=dict(table[-1]);extended['temperature_C']=2000.;table.append(extended)
    anneal = material.get('anneal_temperature_C')
    if anneal is not None:
        anneal = positive(anneal, 'material.anneal_temperature_C')
        
        
        if not any(abs(row['temperature_C']-anneal)<1.e-9 for row in table):
            raise ValueError('anneal_temperature_C must coincide with an existing temperature-table row')
        if anneal <= table[0]['temperature_C']:
            raise ValueError('Annealing temperature must exceed the reference material temperature')
        for row in table:
            if row['temperature_C'] >= anneal:
                
                
                row['C1_input_MPa'] = 0.
                row['C2_input_MPa'] = 0.
                row['Qinf_input_MPa'] = 0.
    return table, {'table_csv':str(source.resolve()),
                   'table_sha256':hashlib.sha256(source.read_bytes()).hexdigest(),
                   'chaboche_20C':chaboche,'E_floor_MPa':floor_E,'yield_floor_MPa':floor_y,
                   'poisson_ratio':float(material.get('poisson_ratio',.3)),
                   'density_tonne_mm3':7.85e-9,
                   'anneal_temperature_C':anneal,
                   'anneal_assumption':('Disabled; accumulated material history is retained.' if anneal is None else
                       'Sensitivity assumption, not a measured S550 annealing temperature. PEEQ and backstress reset above threshold; C1,C2,Qinf are zero at and above it, PE is retained.'),
                   'green_curve_interpretation':'Assumed secant thermal-expansion coefficient 1/K; figure label is thermal elongation; ZERO=ambient.',
                   'strength_temperature_assumption':'sigma0,C1,C2,Qinf scaled by figure-yield/reference-figure-yield; b,gamma1,gamma2 constant; yield floor applied to scale.',
                   'extension':'Properties held constant from 1200 to 2000 C; Abaqus endpoint extrapolation also remains constant.',
                   'rows_used':table}


def source_parameters(cfg):
    h = cfg.get('heat_source', {})
    pars = {k:positive(h.get(k,v),'heat_source.'+k) for k,v in
            [('a_front_mm',7.),('a_rear_mm',12.),('b_mm',8.),('c_mm',4.)]}
    af,ar=pars['a_front_mm'],pars['a_rear_mm']
    pars['ff']=2.*af/(af+ar);pars['fr']=2.*ar/(af+ar)
    pars['integration']=h.get('integration','centroid')
    if pars['integration'] not in ['centroid','gauss2']:
        raise ValueError('heat_source.integration must be centroid or gauss2')
    return pars


def gauss2_quadrature(mesh):
    
    signs=[(-1,-1,-1),(1,-1,-1),(1,1,-1),(-1,1,-1),
           (-1,-1,1),(1,-1,1),(1,1,1),(-1,1,1)]
    natural=[tuple(v/math.sqrt(3.) for v in s) for s in signs]
    shape=[]
    for xi,eta,zeta in natural:
        ns=[(1+a*xi)*(1+b*eta)*(1+c*zeta)/8. for a,b,c in signs]
        ds=[[a*(1+b*eta)*(1+c*zeta)/8., b*(1+a*xi)*(1+c*zeta)/8., c*(1+a*xi)*(1+b*eta)/8.] for a,b,c in signs]
        shape.append((ns,ds))
    nodes={n[0]:n[1:] for n in mesh['nodes']}
    result={};max_error=0.;min_jacobian=float('inf')
    for e in mesh['elements']:
        coords=[nodes[n] for n in e['connectivity']]
        points=[]
        for ns,ds in shape:
            xyz=[math.fsum(ns[n]*coords[n][k] for n in range(8)) for k in range(3)]
            j=[[math.fsum(coords[n][r]*ds[n][c] for n in range(8)) for c in range(3)] for r in range(3)]
            det=j[0][0]*(j[1][1]*j[2][2]-j[1][2]*j[2][1])-j[0][1]*(j[1][0]*j[2][2]-j[1][2]*j[2][0])+j[0][2]*(j[1][0]*j[2][1]-j[1][1]*j[2][0])
            if det<=0: raise ValueError('Nonpositive Gauss-point geometry Jacobian')
            min_jacobian=min(min_jacobian,det)
            points.append((xyz[0],xyz[1],xyz[2],det))
        error=abs(math.fsum(p[3] for p in points)/e['volume']-1.)
        max_error=max(max_error,error)
        if error>1.e-10: raise ValueError('Gauss constant-field integration failed exact volume check')
        result[e['id']]=points
    return result,{'rule':'2x2x2 Gauss-Legendre on actual mapped HEX geometry',
                   'max_constant_field_volume_relative_error':max_error,
                   'minimum_gauss_jacobian_mm3':min_jacobian}


def process_for_pass(cfg,pid):
    proc=cfg.get('process', {})
    
    values={}
    for key in ['current_A','voltage_V','speed_mm_s','efficiency']:
        if key not in proc: raise ValueError('process.'+key+' is required')
        values[key]=per_pass(proc[key],pid,'process.'+key)
    if values['efficiency']>1: raise ValueError('Thermal efficiency must not exceed one')
    return values


def schedule(cfg,mesh):
    timing=cfg.get('time', {})
    ny=mesh['parameters']['ny']
    substeps=integer(timing.get('substeps_per_segment',1),'time.substeps_per_segment')
    activation=positive(timing.get('activation_s',.001),'time.activation_s')
    initial=positive(timing.get('initial_s',.001),'time.initial_s')
    final=positive(timing.get('final_cooling_s',3600.),'time.final_cooling_s')
    waits=timing.get('interpass_s',[5.]*2)
    if not isinstance(waits,list) or len(waits)!=2:
        raise ValueError('time.interpass_s must have two entries')
    waits=[positive(v,'time.interpass_s',True) for v in waits]
    active=len(mesh['element_sets']['PASS_0'])
    steps=[];now=0.
    def append(name,kind,duration,pid=0,seg=0,**extra):
        nonlocal now
        row={'index':len(steps)+1,'name':name,'kind':kind,'pass_id':pid,'segment':seg,
             'duration_s':duration,'start_s':now,'end_s':now+duration,
             'expected_active_elements':active}
        row.update(extra);steps.append(row);now+=duration
    append('INITIAL_REMOVE','initial',initial)
    for pid in range(1,4):
        process=process_for_pass(cfg,pid)
        period=40./ny/process['speed_mm_s']/substeps
        for seg in range(1,ny+1):
            active+=len(mesh['element_sets']['P%d_SEG_%03d'%(pid,seg)])
            append('ADD_P%d_S%03d'%(pid,seg),'activate',activation,pid,seg)
            z=PASS_TOP[pid];w=half_width(z)
            x=0.
            for sub in range(1,substeps+1):
                y=(seg-1+(sub-.5)/substeps)*40./ny
                append('WELD_P%d_S%03d_U%02d'%(pid,seg,sub),'weld',period,pid,seg,
                       subsegment=sub,source_position_mm=[x,y,z],
                       target_power_W=process['efficiency']*process['current_A']*process['voltage_V'],
                       process=process)
        if pid<3 and waits[pid-1]>0:
            append('INTERPASS_%d'%pid,'interpass',waits[pid-1],pid)
    append('COOL_FINAL','cooling',final,3)
    if active!=len(mesh['elements']): raise ValueError('Not all elements activated')
    append('RELEASE','release',positive(timing.get('release_s',1.),'time.release_s'),3)
    return steps


def exposed_faces(active,adjacency):
    return [(eid,face) for eid in sorted(active) for face,other in adjacency[eid]
            if other is None or other not in active]


def normalized_heat(step, active, elements, pars, quadrature=None):
    sx,sy,sz=step['source_position_mm']
    weighted=[]
    for eid in sorted(active):
        e=elements[eid-1];x,y,z=e['center']
        if pars.get('integration','centroid')=='centroid' and z>sz+1.e-10: continue
        if pars.get('integration','centroid')=='gauss2':
            if quadrature is None: raise ValueError('Gauss source requires geometry quadrature')
            terms=[]
            for qx,qy,qz,dv in quadrature[eid]:
                if qz>sz+1.e-10: continue
                dy=qy-sy
                a=pars['a_front_mm'] if dy>=0 else pars['a_rear_mm']
                f=pars['ff'] if dy>=0 else pars['fr']
                exponent=-3.*((dy/a)**2+((qx-sx)/pars['b_mm'])**2+((qz-sz)/pars['c_mm'])**2)
                terms.append(dv*f/a*math.exp(exponent))
            weight=math.fsum(terms)/e['volume']
        else:
            dy=y-sy
            a=pars['a_front_mm'] if dy>=0 else pars['a_rear_mm']
            f=pars['ff'] if dy>=0 else pars['fr']
            exponent=-3.*((dy/a)**2+((x-sx)/pars['b_mm'])**2+((z-sz)/pars['c_mm'])**2)
            weight=f/a*math.exp(exponent)
        if weight>0: weighted.append((eid,weight,e['volume']))
    integral=math.fsum(w*v for _,w,v in weighted)
    if integral<=0: raise ValueError('Heat source has no overlap with active material')
    factor=1000.*step['target_power_W']/integral
    loads=[(eid,w*factor) for eid,w,_ in weighted]
    
    written_power=math.fsum(float(number(q))*elements[eid-1]['volume'] for eid,q in loads)/1000.
    if abs(written_power-step['target_power_W'])>max(1.e-8,step['target_power_W']*1.e-10):
        raise ValueError('Written heat-source power normalization failed')
    return loads,{'step_index':step['index'],'step_name':step['name'],
                  'pass_id':step['pass_id'],'segment':step['segment'],
                  'source_x_mm':sx,'source_y_mm':sy,'source_z_mm':sz,
                  'target_power_W':step['target_power_W'],'actual_power_W':written_power,
                  'duration_s':step['duration_s'],
                  'target_energy_J':step['target_power_W']*step['duration_s'],
                  'actual_energy_J':written_power*step['duration_s'],
                  'active_element_count':len(active),'heated_element_count':len(loads),
                  'heated_volume_mm3':math.fsum(v for _,_,v in weighted),
                  'raw_weight_volume_integral':integral,'normalization_factor':factor}


def emit_set(stream, keyword, name, ids):
    stream.write('*%s, %s=%s\n'%(keyword,keyword,name))
    for start in range(0,len(ids),16):
        stream.write(','.join(str(i) for i in ids[start:start+16])+'\n')


def model_header(stream,mesh,table,material,cfg,mechanical):
    stream.write('*HEADING\nS550 10 mm three-pass welding; mm N s tonne C\n')
    stream.write('*PREPRINT, ECHO=NO, MODEL=NO, HISTORY=NO\n')
    stream.write('*NODE, NSET=ALLN\n')
    for n in mesh['nodes']:
        stream.write('%d, %s\n'%(n[0],','.join(number(x) for x in n[1:])))
    mechanical_type=cfg.get('solver',{}).get('mechanical_element','C3D8R')
    if mechanical_type not in ['C3D8','C3D8R','C3D8I']:
        raise ValueError('Mechanical element must be C3D8, C3D8R or C3D8I')
    stream.write('*ELEMENT, TYPE=%s, ELSET=ALLE\n'%(mechanical_type if mechanical else 'DC3D8'))
    for e in mesh['elements']:
        stream.write('%d, %s\n'%(e['id'],','.join(str(n) for n in e['connectivity'])))
    for name, ids in sorted(mesh['element_sets'].items()): emit_set(stream,'ELSET',name,ids)
    for name, ids in sorted(mesh['node_sets'].items()): emit_set(stream,'NSET',name,ids)
    stream.write('*SOLID SECTION, ELSET=ALLE, MATERIAL=S550\n,\n*MATERIAL, NAME=S550\n')
    ambient=float(cfg.get('thermal',{}).get('ambient_C',20.))
    if mechanical:
        stream.write('*ELASTIC\n')
        for row in table:
            stream.write(','.join(number(v) for v in [row['E_input_MPa'],material['poisson_ratio'],row['temperature_C']])+'\n')
        stream.write('*EXPANSION, ZERO=%s\n'%number(ambient))
        for row in table:
            stream.write('%s,%s\n'%(number(row['thermal_elongation_fig5']),number(row['temperature_C'])))
        ch=material['chaboche_20C']
        stream.write('*PLASTIC, HARDENING=COMBINED, DATA TYPE=PARAMETERS, NUMBER BACKSTRESSES=2\n')
        for row in table:
            stream.write(','.join(number(v) for v in [row['sigma0_input_MPa'],row['C1_input_MPa'],ch['gamma1'],
                             row['C2_input_MPa'],ch['gamma2'],row['temperature_C']])+'\n')
        stream.write('*CYCLIC HARDENING, PARAMETERS\n')
        for row in table:
            stream.write(','.join(number(v) for v in [row['sigma0_input_MPa'],row['Qinf_input_MPa'],ch['b'],row['temperature_C']])+'\n')
        if material['anneal_temperature_C'] is not None:
            stream.write('*ANNEAL TEMPERATURE\n%s\n'%number(material['anneal_temperature_C']))
        stream.write('*BOUNDARY\nBOTTOM,3,3,0.\nTOP_CLAMPS,1,2,0.\n')
    else:
        stream.write('*DENSITY\n7.85e-9\n*CONDUCTIVITY\n')
        for row in table: stream.write('%s,%s\n'%(number(row['thermal_conductivity_W_mK']),number(row['temperature_C'])))
        stream.write('*SPECIFIC HEAT\n')
        for row in table: stream.write('%s,%s\n'%(number(row['specific_heat_J_kgK']*1.e6),number(row['temperature_C'])))
        stream.write('*PHYSICAL CONSTANTS, ABSOLUTE ZERO=-273.15, STEFAN BOLTZMANN=5.670374419e-11\n')
    stream.write('*INITIAL CONDITIONS, TYPE=TEMPERATURE\nALLN,%s\n'%number(ambient))


def increment_controls(step,cfg,mechanical):
    period=step['duration_s'];kind=step['kind']
    minimum=min(float(cfg.get('solver',{}).get('minimum_increment_s',1.e-9)),period*1.e-5)
    if mechanical:
        initial=min(.001,period/100.)
        if kind in ['initial','activate']:
            fraction=float(cfg.get('solver',{}).get('activation_initial_fraction',.01))
            if not math.isfinite(fraction) or not 0.<fraction<=.5:
                raise ValueError('solver.activation_initial_fraction must lie in (0, 0.5]')
            initial=min(.001,period*fraction)
    elif kind=='weld': initial=min(.02,period/10.)
    elif kind in ['initial','activate']: initial=period/10.
    else: initial=min(.05,period/10.)
    maximum=min(period/2.,30.) if kind in ['weld','initial','activate','release'] else min(period,30.)
    return initial,period,minimum,maximum


def build_inputs(cfg,config_path,output):
    output.mkdir(parents=True,exist_ok=True)
    for name in ['heat.inp','mech.inp','mesh.json','model_meta.json','heat_source_audit.csv']:
        if (output/name).exists():
            raise FileExistsError('Refusing to overwrite existing build output: '+str(output/name))
    mesh,adjacency=build_mesh(cfg)
    table,material=read_material(cfg,config_path)
    steps=schedule(cfg,mesh)
    source=source_parameters(cfg)
    quadrature=None;quadrature_audit={'rule':'Exact-volume-centroid source evaluation'}
    if source['integration']=='gauss2':
        quadrature,quadrature_audit=gauss2_quadrature(mesh)
    thermal=cfg.get('thermal',{})
    ambient=float(thermal.get('ambient_C',20.))
    film=positive(thermal.get('film_W_m2K',15.),'thermal.film_W_m2K',True)*.001
    emissivity=positive(thermal.get('emissivity',.8),'thermal.emissivity',True)
    if emissivity>1: raise ValueError('Emissivity cannot exceed one')
    active=set(mesh['element_sets']['PASS_0'])
    audit=[]
    with (output/'heat.inp').open('x',encoding='ascii',newline='\n') as heat, \
         (output/'mech.inp').open('x',encoding='ascii',newline='\n') as mech:
        model_header(heat,mesh,table,material,cfg,False)
        model_header(mech,mesh,table,material,cfg,True)
        for step in steps:
            kind=step['kind'];name=step['name']
            if kind=='activate':
                active.update(mesh['element_sets']['P%d_SEG_%03d'%(step['pass_id'],step['segment'])])
            if len(active)!=step['expected_active_elements']:
                raise ValueError('Schedule active-element count is inconsistent')
            if kind!='release':
                heat.write('*STEP, NAME=%s, INC=100000, AMPLITUDE=STEP\n'%name)
                heat.write('*HEAT TRANSFER, DELTMX=%s\n'%number(cfg.get('solver',{}).get('deltmx_C',80.)))
                heat.write(','.join(number(v) for v in increment_controls(step,cfg,False))+'\n')
                if kind=='initial': heat.write('*MODEL CHANGE, REMOVE\nWELD\n')
                elif kind=='activate':
                    heat.write('*MODEL CHANGE, ADD\nP%d_SEG_%03d\n'%(step['pass_id'],step['segment']))
                heat.write('*DFLUX, OP=NEW\n')
                if kind=='weld':
                    loads,record=normalized_heat(step,active,mesh['elements'],source,quadrature)
                    audit.append(record)
                    for eid,q in loads: heat.write('%d,BF,%s\n'%(eid,number(q)))
                else: heat.write('ALLE,BF,0.\n')
                if kind in ['initial','activate']:
                    faces=exposed_faces(active,adjacency)
                    step['exposed_face_count']=len(faces)
                    heat.write('*FILM, OP=NEW\n')
                    for eid,face in faces: heat.write('%d,F%d,%s,%s\n'%(eid,face,number(ambient),number(film)))
                    heat.write('*RADIATE, OP=NEW\n')
                    for eid,face in faces: heat.write('%d,R%d,%s,%s\n'%(eid,face,number(ambient),number(emissivity)))
                heat.write('*OUTPUT, FIELD, FREQUENCY=1\n*NODE OUTPUT\nNT\n*END STEP\n')

            nlgeom='YES' if cfg.get('solver',{}).get('nlgeom',False) else 'NO'
            mech.write('*STEP, NAME=%s, INC=100000, NLGEOM=%s\n*STATIC\n'%(name,nlgeom))
            mech.write(','.join(number(v) for v in increment_controls(step,cfg,True))+'\n')
            if kind=='initial': mech.write('*MODEL CHANGE, REMOVE\nWELD\n')
            elif kind=='activate':
                mech.write('*MODEL CHANGE, ADD=STRAIN FREE\nP%d_SEG_%03d\n'%(step['pass_id'],step['segment']))
            if kind=='release':
                mech.write('*BOUNDARY, OP=NEW\nANCHOR_A,1,3,0.\nANCHOR_B,2,3,0.\nANCHOR_C,3,3,0.\n')
                
                
            else:
                mech.write('*TEMPERATURE, FILE=heat.odb, BSTEP=%d, BINC=1, ESTEP=%d\n'%(step['index'],step['index']))
            mech.write('*OUTPUT, FIELD, FREQUENCY=999999\n*NODE OUTPUT\nU,NT,RF\n')
            mech.write('*ELEMENT OUTPUT\nS,PEEQ'+(',PE,ALPHA' if material['anneal_temperature_C'] is not None else '')+'\n')
            mech.write('*OUTPUT, HISTORY, FREQUENCY=999999\n*ENERGY OUTPUT\nALLAE,ALLIE,ALLSE,ALLPD,ALLWK\n*END STEP\n')
    with (output/'heat_source_audit.csv').open('x',newline='',encoding='utf-8') as stream:
        writer=csv.DictWriter(stream,fieldnames=list(audit[0]));writer.writeheader();writer.writerows(audit)
    meta={'case_name':cfg.get('case_name','S550_10mm_3pass'),
          'source_config':str(config_path.resolve()),'config':cfg,
          'builder_sha256':hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
          'units':{'length':'mm','force':'N','time':'s','mass':'tonne','temperature':'C',
                   'heat_flux_BF':'N/(mm^2 s)','power_internal':'N mm/s','audit_power':'W'},
          'node_count':len(mesh['nodes']),'element_count':len(mesh['elements']),
          'mesh_checks':mesh['checks'],'steps':steps,
          'thermal_step_count':len(steps)-1,'mechanical_step_count':len(steps),
          'material':material,'heat_source':source,
          'source_quadrature_audit':quadrature_audit,
          'heat_source_audit':{'csv':'heat_source_audit.csv',
                   'maximum_relative_power_error':max(abs(r['actual_power_W']/r['target_power_W']-1) for r in audit),
                   'total_target_energy_J':math.fsum(r['target_energy_J'] for r in audit),
                   'total_actual_energy_J':math.fsum(r['actual_energy_J'] for r in audit)},
          'assumptions':[
              'S550 340x40x10 mm flat rectangular plate; 60 degree V groove and 1.5 mm root gap; no reinforcement.',
              'Bead layer interfaces z=10/3,20/3,10 mm are an equal-depth simplification of the published three-layer schematic and are not measured bead boundaries.',
              'Shared mapped HEX nodes; each of three successive passes fills the full groove width of its layer.',
              'All passes move in positive y; no weaving, run-on/off tabs, filler mass-transfer or melt-flow model.',
              'Full weld is removed in the initial step; each spatial segment is added before separate heating, with an unheated activation interval.',
              ('Source is averaged using 2x2x2 Gauss quadrature over actual element geometry; element-constant loads are held in each temporal subsegment.'
               if source['integration']=='gauss2' else 'Source is evaluated at exact element volume centroids and held constant in each temporal subsegment.'),
              'Goldak front/rear weights ff=2*af/(af+ar), fr=2*ar/(af+ar) ensure ff+fr=2 and continuity ff/af=fr/ar; this partition is an assumption.',
              'Source is truncated at z<=source_z and inactive material. Its discrete integral over actual active mesh volumes is renormalized to eta*U*I each substep.',
              'Thermal radiation/convection act on all currently exposed faces, including groove walls; faces bordering inactive elements count as exposed.',
              'No latent heat or solid-state phase transformation is modeled because numerical inputs were not supplied in the selected paper.',
              'Density 7850 kg/m3 and Poisson ratio 0.3; same material for base and deposited weld.',
              'Thermal elongation figure values are interpreted as secant expansion coefficients in 1/K, referenced to ambient.',
              'Temperature-dependent Chaboche strengths use figure-yield scaling; gamma and b are constant; high-temperature floors/extension are explicit in material metadata.',
              material['anneal_assumption'],
              'Initial stress-free ambient state; possible pre-existing manufacturing stress is excluded.',
              'During welding all bottom nodes have U3=0 and top x in +/-[120,150] mm bands have U1=U2=0.',
              'RELEASE retains final mapped temperatures and replaces clamps by three-point 3-2-1 supports; COOL_FINAL remains available as clamped comparison.',
              'Temperature transfer uses identical labels, synchronized step periods, BSTEP=ESTEP and BINC=1.',
              'NT is stored each thermal increment; mechanical fields/energies are saved at step ends; energy output supports hourglass assessment.'
          ]}
    write_json(output/'mesh.json',mesh)
    write_json(output/'model_meta.json',meta)
    print(json.dumps({'output':str(output.resolve()),'nodes':len(mesh['nodes']),
                      'elements':len(mesh['elements']),'thermal_steps':len(steps)-1,
                      'mechanical_steps':len(steps),'power_relative_error':meta['heat_source_audit']['maximum_relative_power_error']}))
    return mesh,meta


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--config',required=True,type=Path)
    parser.add_argument('--output',required=True,type=Path)
    parser.add_argument('--dryrun',action='store_true',help='Builder always generates files only; accepted for explicit dry-run calls.')
    args=parser.parse_args()
    build_inputs(read_json(args.config),args.config.resolve(),args.output.resolve())


if __name__=='__main__':
    main()
