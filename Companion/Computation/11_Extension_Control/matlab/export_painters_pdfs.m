function export_painters_pdfs()
root=fileparts(fileparts(mfilename('fullpath')));files=dir(fullfile(root,'figures','E*.fig'));
for k=1:numel(files)
 f=openfig(fullfile(files(k).folder,files(k).name),'invisible');f.Units='centimeters';sizecm=f.Position(3:4);set(f,'PaperUnits','centimeters','PaperSize',sizecm,'PaperPosition',[0 0 sizecm]);
 [~,name]=fileparts(files(k).name);print(f,fullfile(files(k).folder,[name '.pdf']),'-dpdf','-painters');close(f);
end
end
