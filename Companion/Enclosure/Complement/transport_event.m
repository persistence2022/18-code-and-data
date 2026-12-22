function results=transport_event(path,output)
m=growth_model;keys=[150 152 154 155 157 159];results=table;fit=table;
for event=keys
 left=event-1;
 if startsWith(m.events.Name(event),"WELD_"),left=event-2;end
 z=load(fullfile(path,'control_13',sprintf('state_%03d.mat',left)));
 A=growth_domain(m,m.batchEvent(left),false);budget=(.175/m.beta)^2*(height0(m,event)/243);
 [out,curve]=interface_diagnostic(m,A,z,left,event,budget-z.total);
 results=[results;out];
 if event==159,fit=curve;end
 clear A
end
assert(height(fit)>0)
if ~isfolder(output),mkdir(output);end
writetable(results,fullfile(output,'InterfaceMemory.csv'))
writetable(fit,fullfile(output,'InterfaceLine.csv'))
end
function n=height0(m,ev)
n=nnz(~startsWith(m.events.Name(2:ev),"WELD_")|ismember(m.events.Within(2:ev),[2 4]));
end

