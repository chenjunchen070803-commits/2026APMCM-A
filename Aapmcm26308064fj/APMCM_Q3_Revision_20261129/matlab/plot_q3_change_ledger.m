function plot_q3_change_ledger()
% Central masks and counts are read from the verified baseline ledger.
root=fileparts(fileparts(mfilename('fullpath')));
d=load(fullfile(root,'ledger','ledger_plot_data.mat'), ...
    'classes','common','x','y');
out=fullfile(root,'figures');if ~exist(out,'dir'),mkdir(out);end
x=double(d.x(1,:))/1000;y=double(d.y(:,1))/1000;
C=double(d.classes);C(C==255)=5;
pal=[.95 .95 .95;.27 .45 .64;.03 .34 .43;.64 .64 .64;.85 .49 .22;1 1 1];
f=figure('Visible','off','Color','white','Units','centimeters', ...
    'Position',[2 2 18 12.5]);
t=tiledlayout(f,2,2,'TileSpacing','compact','Padding','compact');
ax=nexttile(t,1,[2 1]);imagesc(ax,x,y,C);axis(ax,'image');
set(ax,'YDir','normal');colormap(ax,pal);caxis(ax,[-.5 5.5]);
hold(ax,'on');contour(ax,x,y,double(d.common),[.5 .5], ...
    'Color',[.3 .3 .3],'LineWidth',.55);
title(ax,'(a) Central water-change ledger','FontWeight','normal');
xlabel(ax,'Easting (km)');ylabel(ax,'Northing (km)');
hh=gobjects(4,1);names={'Persistent water','Consensus candidate', ...
    'Unresolved candidate','Water retreat'};
for k=1:4
    hh(k)=plot(ax,nan,nan,'s','MarkerSize',6, ...
        'MarkerFaceColor',pal(k+1,:),'MarkerEdgeColor',pal(k+1,:));
end
lg=legend(ax,hh,names,'Location','southoutside','NumColumns',2, ...
    'Box','off','FontSize',10.2);lg.ItemTokenSize=[10 8];
ax2=nexttile(t,2);
a=[1.3828 0 2.2464;1.3828 1.6104 0];
bb=barh(ax2,1:2,a,'stacked','BarWidth',.55,'EdgeColor','none');
cols=[pal(2,:);[.20 .58 .61];pal(5,:)];
for k=1:3,bb(k).FaceColor=cols(k,:);end
set(ax2,'YDir','reverse','YTick',1:2,'YTickLabel', ...
    {'Jan reference','Jul 7 candidate'},'YLim',[.45 2.55]);
xlim(ax2,[0 4.25]);xticks(ax2,0:1:4);xlabel(ax2,'Area (km^2)');
title(ax2,'(b) Persistent, new and retreat','FontWeight','normal');
totals=sum(a,2);
for k=1:2
    text(ax2,totals(k)+.06,k,sprintf('%.4f',totals(k)), ...
        'FontName','Times New Roman','FontSize',10);
end
lg=legend(ax2,bb,{'Persistent','Raw new','Retreat'},'Location', ...
    'southoutside','Orientation','horizontal','Box','off','FontSize',10);
lg.ItemTokenSize=[10 8];
ax3=nexttile(t,4);
v=[1.6104;1.3804;1.2220];
b=barh(ax3,1:3,v,.58,'FaceColor','flat','EdgeColor','none');
b.CData=[.20 .58 .61;.50 .66 .73;pal(3,:)];
set(ax3,'YDir','reverse','YTick',1:3,'YTickLabel', ...
    {'Raw new','Local screen','Consensus'},'YLim',[.4 3.6]);
xlim(ax3,[0 2]);xticks(ax3,0:.5:2);xlabel(ax3,'Candidate area (km^2)');
title(ax3,'(c) Screening the raw new set','FontWeight','normal');
for k=1:3
    text(ax3,v(k)+.035,k,sprintf('%.4f',v(k)), ...
        'FontName','Times New Roman','FontSize',10);
end
for axx=[ax ax2 ax3]
    set(axx,'FontName','Times New Roman','FontSize',10.8, ...
        'Box','off','LineWidth',.65,'TickDir','out');
end
for axx=[ax2 ax3]
    set(axx,'XGrid','on','GridAlpha',.14,'YGrid','off');
end
target=fullfile(out,'Q3R_Fig02_change_ledger');
exportgraphics(f,[target '.pdf'],'ContentType','vector','BackgroundColor','white');
exportgraphics(f,[target '.png'],'Resolution',300,'BackgroundColor','white');
savefig(f,[target '.fig']);close(f);
end
