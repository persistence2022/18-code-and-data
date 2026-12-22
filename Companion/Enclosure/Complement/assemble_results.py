import argparse
import csv
from pathlib import Path

def combine(dest,inputs,omit=(),rename=None):
    out_columns=None
    count=0
    rename=rename or {}
    with dest.open('x',encoding='utf-8',newline='') as target:
        out=csv.writer(target,lineterminator='\n')
        for src in inputs:
            label=None
            if isinstance(src,tuple):
                label,src=src
            with src.open('r',encoding='utf-8-sig',newline='') as stream:
                rows=csv.reader(stream)
                names=next(rows)
                pick=[i for i,key in enumerate(names) if key not in omit]
                header=(['Case'] if label is not None else [])+[rename.get(names[i],names[i]) for i in pick]
                assert len(set(header))==len(header)
                if out_columns is None:
                    out.writerow(header)
                    out_columns=header
                assert out_columns==header,(src,header)
                for row in rows:
                    assert len(row)==len(names),(src,row)
                    out.writerow(([label] if label is not None else [])+[row[i] for i in pick])
                    count+=1
    assert count>0
    return count

def numerical(out,root,elapsed):
    ids=range(1,21)
    names=[root/('Blocks' if i<=10 else 'Mapped')/('case%02d'%i) for i in ids]
    controls=[root/'Controls'/p.name for p in names]
    optimal=[root/'StableOptimum'/p.name for p in names]
    def join(file,sources,*args,**kwargs):
        return combine(out/(file+'.csv'),sources,*args,**kwargs)
    join('Intervals',[d/'intervals.csv' for d in names],['Disjoint'],{'Measured':'ReferenceError','MeasuredPath':'ReferencePeak'})
    join('Work',[d/'cost.csv' for d in names],['Setup_s','Solve_s','Bounds_s','Replay'])
    join('Increments',[d/'history.csv' for d in names])
    join('PredictionBounds',[d/'own.csv' for d in names])
    join('Trajectories',[d/'predictions.csv' for i,d in enumerate(names,1) if i!=8],rename={'Actual':'ReferenceError','DualL':'HybridL','DualU':'HybridU'})
    for dest,src in [('Intersection','decisions'),('Lifts','lifts'),('CostComparison','work')]:
        join(dest,[d/(src+'.csv') for d in controls])
    for dest,src in [('StoppingCost','performance'),('StoppingBands','decisions'),('StoppingSteps','stopping')]:
        join(dest,[root/'Budget'/p.name/(src+'.csv') for p in names])
    join('Timing',[elapsed/('elapsed_%02d.csv'%i) for i in [6,7,11,14]])
    join('Contraction',[root/'Stopping'/'contraction.csv'])
    for dest,src in [('OptimalBands','band'),('OptimalRadii','radii'),('DualBounds','dual')]:
        join(dest,[d/(src+'_%d.csv'%l) for d in optimal for l in (1,2,3)])
    for dest,group,name in [('Transport','Transport','estimates'),('TransportPaths','Transport','curves'),('Screen','Screen','screen'),('Forces','Screen','forces')]:
        join(dest,[root/group/(name+'_%02d.csv'%i) for i in ids],['Regenerated'])
    for dest,name in [('NestedPredictions','fixed'),('NestedReferences','reference')]:
        join(dest,[root/'Nested'/(name+'_%02d.csv'%i) for i in [1,2,3,4,5,6,7,9,10]])
    join('GridChanges',[root/'Grids'/('grid_%02d.csv'%i) for i in range(11,16)])
    join('Drift',[(i,root/'Grids'/('drift_%02d.csv'%i)) for i in range(11,16)])
    for group,files in {
        'Dual':['adjoint','adjoint_terms'],
        'Modes':['modes','increment','admissible','change'],
        'Optimum':['convex_duality'],
        'Locations':['grid_components','grid_maximum','grid_memory']
    }.items():
        for name in files:
            join(name,[root/group/(name+'.csv')])

def physical(out,obs,native,field=None):
    field=field or (Path(__file__).resolve().parent/'Released')
    for label,suffix in [('PhysicalHistory','history'),('PhysicalPeaks','peaks')]:
        combine(out/(label+'.csv'),[field/(family+'_'+suffix+'.csv') for family in ('Bilateral','Contact','Wide','Narrow')])
    for label,suffix in [('ControlHistory','history'),('ControlPeaks','peaks')]:
        combine(out/(label+'.csv'),[field/(family+'_'+suffix+'.csv') for family in ('Switch','Support')])
    for label,suffix in [('InterventionHistory','history'),('InterventionPeaks','peaks')]:
        combine(out/(label+'.csv'),[field/('Contrasts'+cap+'_'+suffix+'.csv') for cap in ('2','32','64')])
    for name in ('support_modes','support_increments','control_observed_paths','contact_models','contact_range','control_equilibrium','control_observation_transfer','control_operator_comparison','control_marker_transfer'):
        combine(out/(name+'.csv'),[obs/(name+'.csv')])
    for name in ('discretization','influence','marker_contrasts','path_contrasts','path_weighting','registration','registration_traces','support_effect','support_equilibrium','support_profiles','thermal_equal_weight','thermal_paths','thermal_samples','observed_paths','surface_profiles','pooled_envelopes','envelope_curves','observation_transfer','marker_transfer','operator_comparison'):
        combine(out/(name+'.csv'),[obs/(name+'.csv')])
    locations=['SevenChannels','ThreeChannels','Seven','ThreeWide','ThreeNarrow']
    combine(out/'NativeComparison.csv',[native/tag/'bridge_differences.csv' for tag in locations])

def deposition(out,root,native):
    for name in ('Section','Envelope','GoalChecks','Goals','Gram','Schedules','Paths','Samples','Comparisons','Released','Observations'):
        file='Growth'+name+'.csv'
        combine(out/file,[root/'Deposition'/file])
    for name in ('Tangent','Elastic','RMSChecks','CurvatureChecks','SegmentChecks'):
        file='Growth'+name+'.csv'
        combine(out/file,[root/'BirthTests'/file])
    pairs=['Reference_Grouped','Auxiliary_Grouped','Fine_GroupedFine']
    for name in ('Clock','Witness','Divergence'):
        combine(out/('Growth'+name+'.csv'),[root/'Deposition'/('Growth'+name+'_'+key+'.csv') for key in pairs])
    for name in ('EnrichedClock','EnrichedWitness'):
        combine(out/('Growth'+name+'.csv'),[root/'Deposition'/('Growth'+name+'_'+key+'.csv') for key in ['Reference_Thermal','Fine_ThermalFine']])
    joint=['Fine_Endpoint','Reference_Grouped','Reference_Endpoint','Fine_GroupedFine','Fine_Reference','Reference_Thermal','Fine_ThermalFine']
    for name in ('Split','SplitMarkers'):
        combine(out/('Growth'+name+'.csv'),[root/'Deposition'/('Growth'+name+'_'+key+'.csv') for key in joint])
    combine(out/'GrowthCurvature.csv',[root/'Deposition'/('GrowthCurvature_'+target+'.csv') for target in ('Reference','Fine')])
    combine(out/'GrowthNative.csv',[native/'GrowthNative.csv'])


def activation(out,controller,carry,visibility,gauges):
    for filename in ['PlateIncrements','PlateWork','PlateDecisions','PlatePaths','PlateGoals','InterfaceLine','InterfaceMemory']:
        name=filename+'.csv'
        combine(out/name,[controller/name])
    for dest,source in [('CarrySummary','Status'),('CarryPaths','Accepted'),('CarryLine','Curve')]:
        paths=[(j,carry/('transport_%02d'%j)/(source+'.csv')) for j in range(1,7)]
        if dest=='CarrySummary':
            combine(out/(dest+'.csv'),[p for _,p in paths])
        else:
            if dest=='CarryLine':
                paths=[p for p in paths if p[1].is_file()]
            combine(out/(dest+'.csv'),paths)
    for folder,files in [(visibility,('SliceDistances','SlicePeaks','SliceResponses','SliceTests','SliceVisibility')),(gauges,('ChannelPolicy','ChannelSelection','ChannelTransfer','ChannelGeometry','Channels_Reference','Channels_Fine','ChannelSection'))]:
        for filename in files:
            name=filename+'.csv'
            combine(out/name,[folder/name])

def main():
    parser=argparse.ArgumentParser()
    for name in ['history','observations','native','output']:
        parser.add_argument(name,type=Path)
    parser.add_argument("--field",type=Path)
    parser.add_argument("--deposition",type=Path)
    parser.add_argument("--growing",type=Path,required=True)
    parser.add_argument("--timing",type=Path)
    for k in ['plate','carry','slices','gauges','durations']:
        parser.add_argument('--'+k,type=Path)
    args=parser.parse_args()
    out=args.output.resolve()
    out.mkdir(exist_ok=False,parents=True)
    numerical(out,args.history,args.timing or args.history/'Elapsed')
    deposition(out,args.deposition or args.history,args.growing)
    activation(out,args.plate or args.history/'Anchored',args.carry or args.plate or args.history/'Anchored',args.slices or args.history/'Slice',args.gauges or args.history/'Probe')
    if args.durations:
        combine(out/'PlateDurations.csv',[args.durations/'PlateDurations.csv'])
    physical(out,args.observations,args.native,args.field)
    print('Scientific tables',len(list(out.glob('*.csv'))))

if __name__=='__main__':
    main()

