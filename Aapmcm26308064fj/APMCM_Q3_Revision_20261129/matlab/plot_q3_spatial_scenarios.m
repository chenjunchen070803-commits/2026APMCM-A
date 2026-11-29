function plot_q3_spatial_scenarios()
root=fileparts(fileparts(mfilename('fullpath')));
d=load(fullfile(root,'model_study','FINAL_PLOT_BUNDLE.mat'), ...
    'x','y','common','canonical_core','gmm_k2_core','gmm_k4_core', ...
    'k3_pre_linear_hh_p_fused','coupled_newlocal_newscreen_coupled');
x=double(d.x(1,:))/1000;y=double(d.y(:,1))/1000;
names={'gmm_k2_core','gmm_k4_core','k3_pre_linear_hh_p_fused', ...
    'coupled_newlocal_newscreen_coupled'};
titles={'(a) Two-component GMM','(b) Four-component GMM', ...
    '(c) Linear-HH encoding','(d) Coupled linear-DN test'};
pal=[.95 .95 .95;.08 .34 .47;.86 .49 .22;.57 .68 .74;1 1 1];
f=figure('Visible','off','Color','white','Units','centimeters', ...
    'Position',[2 2 16 20]);
t=tiledlayout(f,2,2,'Padding','compact','TileSpacing','compact');
for k=1:4
    a=logical(d.(names{k}));b=logical(d.canonical_core);valid=logical(d.common);
    c=zeros(size(a));c(a&b)=1;c(a&~b)=2;c(~a&b)=3;c(~valid)=4;
    ax=nexttile(t,k);imagesc(ax,x,y,c);axis(ax,'image');
    set(ax,'YDir','normal','FontName','Times New Roman','FontSize',10.5, ...
        'Box','off','TickDir','out','LineWidth',.65);
    colormap(ax,pal);caxis(ax,[-.5 4.5]);
    title(ax,{titles{k},sprintf('Candidate %.4f km^2',sum(a&valid,'all')*.0004)}, ...
        'FontWeight','normal','FontSize',10.5);
    xlabel(ax,'Easting (km)');ylabel(ax,'Northing (km)');
end
ax=t.Children(end);hold(ax,'on');hh=gobjects(3,1);
for k=1:3
    hh(k)=plot(ax,nan,nan,'s','MarkerSize',6,'MarkerFaceColor',pal(k+1,:), ...
        'MarkerEdgeColor',pal(k+1,:));
end
lg=legend(ax,hh,{'Both masks','Scenario only','Reference only'}, ...
    'Orientation','horizontal','Box','off','FontSize',10.5);
lg.Layout.Tile='south';lg.ItemTokenSize=[10 8];
target=fullfile(root,'figures','Q3R_FigS01_spatial_scenarios');
exportgraphics(f,[target '.pdf'],'ContentType','vector','BackgroundColor','white');
exportgraphics(f,[target '.png'],'Resolution',300,'BackgroundColor','white');
savefig(f,[target '.fig']);close(f);
end
