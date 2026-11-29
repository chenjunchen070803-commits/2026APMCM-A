function Q3_MAP_PREVIEW(root)
if nargin<1,root=fileparts(fileparts(mfilename('fullpath')));end
addpath(fullfile(root,'matlab'));D=load(fullfile(root,'results/change/q3_figure_data.mat'));C=sample_theme();
f=sample_canvas(170,170);annotation(f,'textbox',[.025 .958 .95 .03],'String','Real observations and spatial water-change candidates','EdgeColor','none','FontSize',11,'FontWeight','bold');
limits=quantile(D.hh(D.roi),[.01 .99]);
for k=1:4
 ax=axes(f,'Position',[.075+mod(k-1,2)*.49 .55-floor((k-1)/2)*.43 .39 .36]);
 if k==1,z=D.precontrast;imagesc(ax,D.x(1,:)/1000,D.y(:,1)/1000,z,[-.5 .3]);colormap(ax,parula(256));ttl='a  08 Jan | stored contrast C24';
 elseif k==2,imagesc(ax,D.x(1,:)/1000,D.y(:,1)/1000,D.hh,limits);colormap(ax,gray(256));ttl='b  07 Jul | HH log-DN power';
 elseif k==3,z=double(D.classes);imagesc(ax,D.x(1,:)/1000,D.y(:,1)/1000,z,[0 4]);colormap(ax,[C.gray;1 1 1;C.blue;C.orange;C.purple]);ttl='c  Central change classification';
 else,imagesc(ax,D.x(1,:)/1000,D.y(:,1)/1000,D.dem);colormap(ax,gray(256));hold(ax,'on');contour(ax,D.x(1,:)/1000,D.y(:,1)/1000,D.newcentral,[.5 .5],'Color',C.orange,'LineWidth',.6);ttl='d  New core over real DEM';end
 set(ax,'YDir','normal','FontSize',9.4);axis(ax,'image');xlabel(ax,'UTM49 easting (km)','FontSize',9);ylabel(ax,'Northing (km)','FontSize',9);title(ax,ttl,'FontSize',9,'FontWeight','normal');
end
annotation(f,'textbox',[.03 .008 .95 .045],'String',{'Gray unknown; blue persistent; orange newly observed core; purple retreat.',...
 'Jan–Jul seasonal contrast; 20 m cells. Candidate interpretation, not pixel-truth validation.'},'EdgeColor','none','FontSize',9,'Color',C.ink);
sample_export(f,fullfile(root,'results/diagnostics'),'Q3_map_diagnostic');
end
