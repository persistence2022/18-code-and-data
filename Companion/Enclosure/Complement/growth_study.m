function report=growth_study(entries,obs)
report=growth_analysis(entries,obs);
for centre=["Reference","Fine"]
 if centre=="Reference",pred="Grouped";else,pred="GroupedFine";end
 growth_clock(entries,centre,pred);
 growth_curvature(entries,centre);
 if centre=="Reference",z="Thermal";else,z="ThermalFine";end
 growth_clock(entries,centre,z);
end
growth_clock(entries,"Auxiliary","Grouped");
joint=["Fine","Endpoint";"Reference","Grouped";"Reference","Endpoint";"Fine","GroupedFine";"Fine","Reference";"Reference","Thermal";"Fine","ThermalFine"];
for j=1:size(joint,1)
 growth_split(entries,obs,joint(j,1),joint(j,2));
end
growth_section(entries);
end

