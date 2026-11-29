function plot_area_balance_audit()
% Compare audited scalar errors; never modify any model prediction.
here = fileparts(fileparts(mfilename('fullpath')));
T = readtable(fullfile(here,'study_data','Q2','scalar_metrics.csv'), ...
    'TextType','string');
ids = ["anchor_RF","anchor_raw_map","original_regional_L1", ...
    "anchor_half_RF_map","regional_zero_sum_bounded"];
names = {'RF22','Grid map','L1 total','Fixed-half','OOF zero-sum'};
sets = ["development","historical"];
colors = [0.55 0.64 0.72;0.29 0.43 0.55;0.62 0.62 0.62; ...
    0.08 0.29 0.47;0.83 0.46 0.21];
fig = figure('Color','w','Units','centimeters', ...
    'Position',[2 2 18 12.6],'Visible','off');
tl = tiledlayout(fig,2,2,'Padding','compact','TileSpacing','compact');
for metric = 1:2
    for phase = 1:2
        ax = nexttile(tl,(metric-1)*2+phase);
        vals = zeros(5,1);
        for j = 1:5
            row = T(T.phase==sets(phase) & T.region=="all" ...
                & T.estimator==ids(j),:);
            assert(height(row)==1);
            if metric==1
                vals(j) = row.mae_km2;
            else
                vals(j) = row.signedBias_km2;
            end
        end
        b = barh(ax,1:5,vals,0.64,'FaceColor','flat','EdgeColor','none');
        b.CData = colors;
        set(ax,'FontName','Times New Roman','FontSize',11, ...
            'YDir','reverse','YTick',1:5,'YLim',[0.4 5.6], ...
            'TickDir','out','Box','off','LineWidth',0.65, ...
            'XGrid','on','GridAlpha',0.14,'YGrid','off');
        if phase==1
            yticks(ax,1:5);yticklabels(ax,names);
        else
            yticklabels(ax,{});
        end
        if metric==1
            xlim(ax,[0 0.105]);xticks(ax,[0 .03 .06 .09]);
            xlabel(ax,'MAE (km^2 / tile)');
            panel = char('a'+phase-1);
            if phase==1
                title(ax,['(' panel ') Development (110 tiles)'], ...
                    'FontWeight','normal','FontSize',11);
            else
                title(ax,['(' panel ') Historical (157 tiles)'], ...
                    'FontWeight','normal','FontSize',11);
            end
            for j=1:5
                text(ax,vals(j)+0.002, j,sprintf('%.4f',vals(j)), ...
                    'FontName','Times New Roman','FontSize',10, ...
                    'VerticalAlignment','middle');
            end
        else
            xlim(ax,[-0.075 0.035]);xticks(ax,[-.06 -.03 0 .03]);
            xlabel(ax,'Signed Bias (km^2 / tile)');
            xline(ax,0,'-','Color',[.2 .2 .2],'LineWidth',0.8);
            title(ax,['(' char('c'+phase-1) ') Signed balance'], ...
                'FontWeight','normal','FontSize',11);
            for j=1:5
                delta=0.002;align='left';
                if vals(j)<0,delta=-delta;align='right';end
                text(ax,vals(j)+delta,j,sprintf('%+.4f',vals(j)), ...
                    'FontName','Times New Roman','FontSize',10, ...
                    'HorizontalAlignment',align,'VerticalAlignment','middle');
            end
        end
    end
end
target=fullfile(here,'figures','Q2_Fig05_area_balance_audit');
exportgraphics(fig,[target '.pdf'],'ContentType','vector','BackgroundColor','white');
exportgraphics(fig,[target '.png'],'Resolution',300,'BackgroundColor','white');
savefig(fig,[target '.fig']);close(fig);
end
