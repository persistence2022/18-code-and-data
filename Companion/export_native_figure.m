function export_native_figure(source,folder)
arguments
 source (1,:) char
 folder (1,:) char
end
assert(isfile(source))
if ~isfolder(folder),mkdir(folder);end
[~,base,ext]=fileparts(source);
assert(strcmpi(ext,'.fig'))
p=fullfile(folder,base);
assert(~isfile([p '.pdf']) && ~isfile([p '.emf']))
f=openfig(source,'new','invisible');
onFinish=onCleanup(@()close(f));
set(f,'Units','points','Renderer','painters','InvertHardcopy','off')
wh=f.Position(3:4);
set(f,'PaperUnits','points','PaperPosition',[0 0 wh],'PaperSize',wh,'PaperPositionMode','manual')
drawnow
print(f,[p '.emf'],'-dmeta','-painters')
edge=0.75./wh;
annotation(f,'rectangle',[edge 1-2*edge],'Color','white','FaceColor','none','LineWidth',0.1,'LineStyle','-','HandleVisibility','off');
drawnow
exportgraphics(f,[p '.pdf'],'ContentType','vector','BackgroundColor','white')
end
