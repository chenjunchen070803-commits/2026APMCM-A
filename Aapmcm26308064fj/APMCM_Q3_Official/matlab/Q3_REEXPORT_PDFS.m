function Q3_REEXPORT_PDFS(root)
% Refresh font embedding from frozen existing FIGs, without redrawing data.
if nargin<1,root=fileparts(fileparts(mfilename('fullpath')));end
folder=fullfile(root,'figures');files=dir(fullfile(folder,'Q3_Fig*.fig'));
assert(numel(files)==5,'Expected five frozen formal figures');
for k=1:numel(files)
 f=openfig(fullfile(files(k).folder,files(k).name),'invisible');
 f.Units='points';pdfPosition=f.Position;
 for dim=3:4,if ceil(pdfPosition(dim))>round(pdfPosition(dim)),pdfPosition(dim)=round(pdfPosition(dim));end,end
 f.Position=pdfPosition;
 fontObjects=findall(f,'-property','FontName');
 for j=1:numel(fontObjects)
  if startsWith(lower(fontObjects(j).FontName),'helvetica'),fontObjects(j).FontName='Arial';end
 end
 anchor=annotation(f,'rectangle',[0 0 1 1],'Color','white','FaceColor','none','LineWidth',.01);
 [~,name]=fileparts(files(k).name);
 exportgraphics(f,fullfile(folder,[name '.pdf']),'ContentType','vector','BackgroundColor','white');
 delete(anchor);close(f);
 fprintf('REEXPORTED %s\n',name);
end
end
