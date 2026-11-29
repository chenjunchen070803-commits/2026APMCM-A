function PLOT_REPLAYED_CV()
% New 2026-11-28 train-only protocol, not a replacement of historical CV.
root=fileparts(mfilename('fullpath'));
assert(isfile(fullfile(root,'results','COMPLETE.json')),'CV must finish first.');
opts=detectImportOptions(fullfile(root,'results','summary.csv'),'TextType','string');
opts=setvartype(opts,{'fold','model','region'},'string');
T=readtable(fullfile(root,'results','summary.csv'),opts);
f=figure('Visible','off','Color','w','Units','centimeters','Position',[2 2 16 7.2]);
tl=tiledlayout(f,1,2,'TileSpacing','compact','Padding','compact');
models=["RF7","RF22"]; folds=["0","1","2","pooled"];
colors=[.25 .36 .57;.08 .46 .43];
for panel=1:2
    ax=nexttile(tl); vals=zeros(4,2);
    for i=1:4
        for j=1:2
            z=T(string(T.fold)==folds(i)&string(T.model)==models(j)&string(T.region)=="all",:);
            assert(height(z)==1);
            if panel==1,vals(i,j)=100*z.iou;else,vals(i,j)=z.area_weighted_MAE_km2;end
        end
    end
    b=bar(ax,1:4,vals,.78,'EdgeColor','none');
    for j=1:2,b(j).FaceColor=colors(j,:);end
    set(ax,'FontName','Times New Roman','FontSize',10,'Box','off',...
        'XTick',1:4,'XTickLabel',{'Fold 1','Fold 2','Fold 3','Pooled'},...
        'TickDir','out','LineWidth',.8);
    grid(ax,'on');ax.XGrid='off';ax.GridAlpha=.12;
    xlim(ax,[.4 4.8]);
    if panel==1
        ylabel(ax,'Held-out IoU (%)');ylim(ax,[0 100]);title(ax,'a  Spatial overlap','FontWeight','normal');
    else
        ylabel(ax,'Area-weighted MAE (km^2 / tile)');ylim(ax,[0 max(vals(:))*1.20]);
        title(ax,'b  Absolute area error','FontWeight','normal');
    end
    for j=1:2
        for i=4
            if panel==1,s=sprintf('%.1f',vals(i,j));else,s=sprintf('%.3f',vals(i,j));end
            if j==1,align='right';else,align='left';end
            text(ax,b(j).XEndPoints(i),vals(i,j)+.012*diff(ax.YLim),s,...
                'HorizontalAlignment',align,'VerticalAlignment','bottom',...
                'FontName','Times New Roman','FontSize',9.5);
        end
    end
    if panel==1,legend(ax,{'7F RF','22F RF'},'Location','southoutside','Orientation','horizontal','Box','off');end
end
title(tl,'New buffered spatial CV: 551 training tiles only',...
    'FontName','Times New Roman','FontSize',11,'FontWeight','normal');
subtitle(tl,'Coordinate-column thirds; one-column training buffer; same sampled pixels',...
    'FontName','Times New Roman','FontSize',9);
out=fullfile(root,'results','Replay_CV_20261128');
exportgraphics(f,[out '.pdf'],'ContentType','vector');
exportgraphics(f,[out '.png'],'Resolution',300);
savefig(f,[out '.fig']);close(f);
end
