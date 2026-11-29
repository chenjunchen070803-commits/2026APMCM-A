function Q3_PLOT_NEAR_EVENT(root)
% Real separately acquired S2 evidence; frozen main mask is read only.
if nargin<1,root=fileparts(fileparts(mfilename('fullpath')));end
addpath(fullfile(root,'matlab'));C=sample_theme();
D=load(fullfile(root,'../shared_external/sentinel2/near_event_evidence.mat'));
T=readtable(fullfile(root,'results/near_event/support_audit.csv'),'Delimiter',',','TextType','string');
f=sample_canvas(170,180);
annotation(f,'textbox',[.03 .954 .95 .035],'String','Near-event observations provide limited water support','EdgeColor','none','FontSize',11,'FontWeight','bold','Color',C.ink,'Margin',0);
rgb={D.july03_falsecolor,D.july13_falsecolor};clear={logical(D.july03_clear),logical(D.july13_clear)};water={logical(D.july03_water),logical(D.july13_water)};
for c=1:3
 a=rgb{1}(:,:,c);b=rgb{2}(:,:,c);z=[a(D.roi>0);b(D.roi>0)];q=quantile(z(isfinite(z)),[.01 .99]);
 for k=1:2,rgb{k}(:,:,c)=max(0,min(1,(rgb{k}(:,:,c)-q(1))/(q(2)-q(1))));end
end
for k=1:2
 ax=axes(f,'Position',[.11+(k-1)*.46 .565 .35 .33]);
 image(ax,D.x_km,D.y_km,rgb{k});sty(ax,k==1);
 title(ax,{sprintf('%c  %s','a'+k-1,T.date(k)),'Sentinel-2C | NIR / red / green'},'FontSize',9.5,'FontWeight','normal');
 ax=axes(f,'Position',[.11+(k-1)*.46 .195 .35 .275]);
 z=zeros(size(D.roi));z(clear{k})=1;z(water{k})=2;z(logical(D.main)&clear{k}&~water{k})=3;z(logical(D.main)&water{k})=4;z(~logical(D.roi))=0;
 imagesc(ax,D.x_km,D.y_km,z,[0 4]);colormap(ax,[C.gray;1 1 1;C.blue;C.orange;C.teal]);sty(ax,k==1);
 title(ax,{sprintf('%c  Clear core: %.4f km² (%.2f%%)','c'+k-1,T.main_clear_km2(k),T.main_clear_percent(k)),sprintf('SCL water on core: %.4f km²',T.scl_water_on_main_km2(k))},'FontSize',9.5,'FontWeight','normal');
end
names={'Unavailable','Clear nonwater','SCL water','Core / nonwater','Core / water'};pal=[C.gray;1 1 1;C.blue;C.orange;C.teal];
for j=1:5
 x=.025+(j-1)*.195;annotation(f,'rectangle',[x .107 .015 .010],'FaceColor',pal(j,:),'EdgeColor',C.gray,'LineWidth',.4);
 annotation(f,'textbox',[x+.020 .097 .177 .027],'String',names{j},'EdgeColor','none','Margin',0,'FontSize',9.5);
end
annotation(f,'textbox',[.03 .015 .94 .065],'String',{'False color: shared pooled 1–99% stretch; clouds retained. Gray = excluded / outside AOI.',...
 'Clear support: SCL 4/5/6 with 40 m bad-pixel buffer. Main July7 candidate is frozen.',...
 'July3 is pre-event; July13 is six days after SAR. These are temporal support diagnostics.'},'EdgeColor','none','Margin',0,'FontSize',9.5,'Color',C.ink,'VerticalAlignment','bottom');
sample_export(f,fullfile(root,'figures'),'Q3_Fig05_near_event_support');
end
function sty(ax,showy)
set(ax,'YDir','normal','FontSize',10,'XTick',[318 322 326],'YTick',[2532 2536 2540 2544]);axis(ax,'image');xlabel(ax,'Easting (km)','FontSize',9.5);
if showy,ylabel(ax,'UTM49 northing (km)','FontSize',9.5);else,set(ax,'YTickLabel',[]);end
end
