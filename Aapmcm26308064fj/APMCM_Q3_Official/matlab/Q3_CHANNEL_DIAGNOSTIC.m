function Q3_CHANNEL_DIAGNOSTIC(root)
if nargin<1,root=fileparts(fileparts(mfilename('fullpath')));end
addpath(fullfile(root,'matlab'));D=load(fullfile(root,'results/geography/aligned_preview.mat'));C=sample_theme();
f=sample_canvas(170,145);annotation(f,'textbox',[.03 .95 .95 .035],'String','RPC + DEM resampling | stored-channel diagnosis','EdgeColor','none','FontSize',11,'FontWeight','bold');
for c=1:4
 a=squeeze(D.before(c,:,:));b=squeeze(D.after(c,:,:));pooled=[a(isfinite(a));b(isfinite(b))];cl=quantile(pooled,[.01 .99]);
 for r=1:2
  ax=axes(f,'Position',[.035+(c-1)*.245 .53-(r-1)*.40 .215 .33]);if r==1,z=a;d='08 Jan';else,z=b;d='13 Jul';end
  imagesc(ax,z,cl);colormap(ax,gray(256));axis(ax,'image');axis(ax,'off');title(ax,sprintf('%s | channel %d',d,c),'FontSize',9,'FontWeight','normal');
 end
end
annotation(f,'textbox',[.03 .005 .95 .05],'String',{'Same pooled 1–99% display range per channel across both dates; original values retained.',...
 '20 m UTM49 grid; RPC/DEM geometry, cross-date registration still to be checked.'},'EdgeColor','none','FontSize',9,'Color',C.ink);
sample_export(f,fullfile(root,'results/diagnostics'),'Q3_stored_channels');
end
