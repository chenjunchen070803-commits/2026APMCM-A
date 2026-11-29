function sample_export(f,out,name)
if ~isfolder(out),mkdir(out);end
drawnow;
savefig(f,fullfile(out,[name '.fig']));
originalUnits=f.Units;originalPosition=f.Position;f.Units='points';pdfPosition=f.Position;
% Match print's rounded whole-point canvas when exportgraphics would ceil.
for dim=3:4,if ceil(pdfPosition(dim))>round(pdfPosition(dim)),pdfPosition(dim)=round(pdfPosition(dim));end,end
f.Position=pdfPosition;
fontObjects=findall(f,'-property','FontName');originalFonts=cell(numel(fontObjects),1);
for k=1:numel(fontObjects)
 originalFonts{k}=fontObjects(k).FontName;
 if startsWith(lower(originalFonts{k}),'helvetica'),fontObjects(k).FontName='Arial';end
end
anchor=annotation(f,'rectangle',[0 0 1 1],'Color','white','FaceColor','none','LineWidth',.01);
exportgraphics(f,fullfile(out,[name '.pdf']),'ContentType','vector','BackgroundColor','white');
delete(anchor);
f.Units=originalUnits;f.Position=originalPosition;
for k=1:numel(fontObjects),fontObjects(k).FontName=originalFonts{k};end
print(f,fullfile(out,[name '.svg']),'-dsvg','-painters');
print(f,fullfile(out,[name '.png']),'-dpng','-r400');
close(f);
end
