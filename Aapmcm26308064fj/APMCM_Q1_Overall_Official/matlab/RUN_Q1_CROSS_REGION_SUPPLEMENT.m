function RUN_Q1_CROSS_REGION_SUPPLEMENT()
% Supplement only: source-based full two-way transfer evaluation.
root=fileparts(fileparts(mfilename('fullpath')));
T=readtable(fullfile(root,'data','cross_region_summary.csv'),'TextType','string');
figDir=fullfile(root,'figures','matlab_output');
if ~exist(figDir,'dir'),mkdir(figDir);end
f=figure('Color','w','Units','centimeters','Position',[2 2 15 7]);
ax=axes(f);hold(ax,'on');
for j=1:2
    models=["base","cooc"];
    sel=T.model==models(j) & T.train_region~=T.eval_region;
    A=T(sel,:);
    % The first two rows correspond to independently evaluated directions.
    names=A.train_region+" to "+A.eval_region;
    if j==1
        bar(ax,(1:height(A))-.17,A.iou_pct,.32,'FaceColor',[.62 .68 .77], ...
            'EdgeColor','none','DisplayName','Base RF');
        ax.XTick=1:height(A);ax.XTickLabel=cellstr(names);
    else
        bar(ax,(1:height(A))+.17,A.iou_pct,.32,'FaceColor',[.27 .36 .56], ...
            'EdgeColor','none','DisplayName','Enhanced RF');
    end
end
xlabel(ax,'Training to evaluation region');ylabel(ax,'IoU (%)');
ylim(ax,[0 55]);grid(ax,'on');ax.GridAlpha=.13;
legend(ax,'Box','off','Location','northwest');ax.FontName='Times New Roman';
exportgraphics(f,fullfile(figDir,'Supplement_S1_Cross_Region.pdf'),'ContentType','vector');
exportgraphics(f,fullfile(figDir,'Supplement_S1_Cross_Region.png'),'Resolution',300);
close(f);
end
