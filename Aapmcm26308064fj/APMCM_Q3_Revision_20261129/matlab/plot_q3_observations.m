function plot_q3_observations()
root=fileparts(fileparts(mfilename('fullpath')));
d=load(fullfile(root,'ledger','ledger_plot_data.mat'), ...
    'x','y','before','core','common','sar_hh');
s=load(fullfile(root,'near_event','sar_comparison_arrays.mat'), ...
    'S1_20260704_vv_db');
x=double(d.x(1,:))/1000;y=double(d.y(:,1))/1000;
rgb=permute(double(d.before([3 2 1],:,:)),[2 3 1]);
for k=1:3
    a=rgb(:,:,k);z=a(logical(d.common));q=prctile(z,[2 98]);
    rgb(:,:,k)=max(0,min(1,(a-q(1))/max(q(2)-q(1),eps)));
end
for k=1:3
    a=rgb(:,:,k);a(~logical(d.common))=1;rgb(:,:,k)=a;
end
f=figure('Visible','off','Color','white','Units','centimeters', ...
    'Position',[2 2 18 10.5]);
t=tiledlayout(f,1,3,'Padding','compact','TileSpacing','compact');
titles={'(a) Jan 8 MUX: optical input','(b) Jul 4 S1: pre-event check', ...
    '(c) Jul 7 GF3B: SAR input'};
for k=1:3
    ax=nexttile(t,k);
    if k==1
        imagesc(ax,x,y,rgb);
    else
        if k==2,z=double(s.S1_20260704_vv_db);else,z=double(d.sar_hh);end
        h=imagesc(ax,x,y,z);h.AlphaData=double(logical(d.common)&isfinite(z));
        colormap(ax,gray(256));q=prctile(z(logical(d.common)&isfinite(z)),[2 98]);
        caxis(ax,q);cb=colorbar(ax,'Location','southoutside');
        if k==2,cb.Label.String='VV gamma^0 (dB)';
        else,cb.Label.String='HH relative log-DN^2';end
        cb.FontName='Times New Roman';cb.FontSize=10;
    end
    set(ax,'YDir','normal','FontName','Times New Roman','FontSize',10.5, ...
        'Box','off','TickDir','out','LineWidth',.65);
    axis(ax,'image');hold(ax,'on');
    contour(ax,x,y,double(d.core),[.5 .5],'Color',[.00 .42 .65],'LineWidth',.6);
    title(ax,titles{k},'FontWeight','normal','FontSize',10.5);
    xlabel(ax,'Easting (km)');xticks(ax,[318 322]);
    if k==1,ylabel(ax,'Northing (km)');else,yticklabels(ax,{});end
end
target=fullfile(root,'figures','Q3R_Fig01_observations');
exportgraphics(f,[target '.pdf'],'ContentType','vector','BackgroundColor','white');
exportgraphics(f,[target '.png'],'Resolution',300,'BackgroundColor','white');
savefig(f,[target '.fig']);close(f);
end
