function plot_q3_evidence_comparison()
root=fileparts(fileparts(mfilename('fullpath')));
d=load(fullfile(root,'publication_data','comparison_plot_data.mat'));
f=figure('Visible','off','Color','white','Units','centimeters', ...
    'Position',[2 2 18 11.5]);
t=tiledlayout(f,1,2,'Padding','compact','TileSpacing','compact');
ax=nexttile(t,1);
v=double(d.branch_area(:));
b=barh(ax,1:numel(v),v,.58,'FaceColor','flat','EdgeColor','none');
b.CData=[.55 .65 .72;.38 .54 .65;.04 .31 .45;.32 .52 .59;.83 .47 .22];
set(ax,'YDir','reverse','YTick',1:numel(v),'YTickLabel',d.branch_labels, ...
    'YLim',[.3 numel(v)+.7]);
xlim(ax,[0 2]);xticks(ax,[0 .5 1 1.5]);
xline(ax,1.3804,':','Color',[.3 .3 .3],'LineWidth',.8);
for k=1:numel(v)
    text(ax,1.45,k,sprintf('%.4f',v(k)), ...
        'FontName','Times New Roman','FontSize',10.2);
end
xlabel(ax,'Intersection area (km^2)');
title(ax,'(a) Frozen-model intersections','FontWeight','normal','FontSize',10.8);
ax2=nexttile(t,2);n=numel(d.visible_percent);
barh(ax2,1:n,100*ones(n,1),.65,'FaceColor',[.9 .9 .9],'EdgeColor','none');
hold(ax2,'on');
barh(ax2,1:n,double(d.visible_percent(:)),.65, ...
    'FaceColor',[.29 .49 .64],'EdgeColor','none');
set(ax2,'YDir','reverse','YTick',1:n,'YTickLabel',d.labels, ...
    'YLim',[.3 n+.7]);
xlim(ax2,[0 137]);xticks(ax2,[0 50 100]);
for k=1:n
    if d.available(k),s=sprintf('%.4f',d.water_km2(k));else,s='NA';end
    text(ax2,103,k,s,'FontName','Times New Roman','FontSize',10.2);
end
yline(ax2,4.5,':','Color',[.5 .5 .5],'LineWidth',.6);
xlabel(ax2,'Valid core support (%)');
title(ax2,{'(b) Dated valid support','Right: water-like area (km^2)'}, ...
    'FontWeight','normal','FontSize',10.8);
for a=[ax ax2]
    set(a,'FontName','Times New Roman','FontSize',10.5, ...
        'Box','off','TickDir','out','LineWidth',.65);
end
target=fullfile(root,'figures','Q3R_Fig03_evidence_comparison');
exportgraphics(f,[target '.pdf'],'ContentType','vector','BackgroundColor','white');
exportgraphics(f,[target '.png'],'Resolution',300,'BackgroundColor','white');
savefig(f,[target '.fig']);close(f);
end
