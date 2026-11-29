function RUN_Q2_FIGURES()
% Final Q2 figures: immutable Python results, native MATLAB PDF/PNG/FIG.
root=fileparts(fileparts(mfilename('fullpath')));d=fullfile(root,'data');out=fullfile(root,'figures');
if ~isfolder(out),mkdir(out);end
set(groot,'defaultFigureVisible','off','defaultFigureColor','w','defaultAxesFontName','Times New Roman', ...
    'defaultTextFontName','Times New Roman','defaultAxesFontSize',10,'defaultTextFontSize',10, ...
    'defaultAxesLineWidth',.7,'defaultAxesBox','off','defaultTextInterpreter','none','defaultLegendInterpreter','none',...
    'defaultLegendFontSize',9.5);
blue=[.20 .36 .56];teal=[.15 .51 .49];gray=[.64 .69 .73];orange=[.77 .43 .29];ink=[.15 .20 .27];
P=jsondecode(fileread(fullfile(d,'EXPERIMENT_PROTOCOL.json')));
F=jsondecode(fileread(fullfile(root,'results','FROZEN_SELECTION.json')));
% Figure 1: scientific workflow, distinct map and area outputs.
f=canvas(17,6.9);axes(f,'Position',[0 0 1 1],'Visible','off');
titles={'Frozen predictors','Fit on 57 calibration tiles','Spatial map','Area estimate'; ...
    '57 residual-only tiles','Signed block residuals','Joint area draws','Four-level output'};
body={'22F RF + two U-Nets','DE / grid / random; 128 each','Constrained fusion + threshold','Separate L1 total calibration'; ...
    'Geographic columns held aside','No fitted-residual recycling','Draw A, then set r = A / S','Probabilities + review flags'};
x=[.025 .275 .525 .775];y=[.60 .13];
for row=1:2
    for col=1:4
        color=blue;if row==2,color=teal;end
        annotation(f,'rectangle',[x(col) y(row) .20 .28],'Color',color,'FaceColor',[.96 .97 .98],'LineWidth',.8);
        annotation(f,'textbox',[x(col)+.006 y(row)+.145 .188 .11],'String',titles{row,col},'LineStyle','none','FontWeight','bold','FontSize',10,'Margin',0,'Color',ink,'HorizontalAlignment','center');
        annotation(f,'textbox',[x(col)+.008 y(row)+.015 .184 .12],'String',body{row,col},'LineStyle','none','FontSize',9.5,'Margin',0,'Color',ink,'HorizontalAlignment','center');
        if col<4,annotation(f,'arrow',[x(col)+.205 x(col+1)-.009],[y(row)+.14 y(row)+.14],'Color',color,'LineWidth',.8);end
    end
end
annotation(f,'arrow',[.875 .625],[.59 .425],'Color',teal);
annotation(f,'textbox',[.03 .915 .94 .07],'String','Image segmentation, area accounting and uncertainty remain separate outputs','LineStyle','none','FontSize',10,'Margin',0,'FontWeight','bold','Color',ink);
saveall(f,out,'Q2_Fig01_workflow');
% Figure 2: every fixed pixel-fusion candidate and its constraints.
A=readtable(fullfile(d,'ablation_summary.csv'),'TextType','string');
constraintMet=ismember(lower(string(A.spatial_constraint_met)),["true","1"]);
labels=replace(A.model,["RF22","Ordinary_UNet","Area_UNet","Equal_ordinary","Equal_area","DE_ordinary","Random_ordinary","Grid_ordinary","DE_area","Random_area","Grid_area"], ...
    ["22F RF","Ordinary U-Net","Area U-Net","Equal + ordinary","Equal + area","DE + ordinary","Random + ordinary","Grid + ordinary","DE + area","Random + area","Grid + area"]);
f=canvas(17,9.3);t=tiledlayout(f,1,2,'TileSpacing','loose','Padding','compact');
for pane=1:2
    ax=nexttile(t);hold(ax,'on');
    for i=1:height(A)
        color=gray;if A.model(i)=="RF22",color=blue;end;if A.model(i)==string(F.map.model),color=teal;end
        value=A.mae_km2(i);if pane==2,value=100*A.iou(i);end
        barh(ax,i,value,.62,'FaceColor',color,'EdgeColor','none');
        if ~constraintMet(i),plot(ax,value,i,'x','Color',orange,'MarkerSize',5,'LineWidth',.8);end
    end
    ax.YDir='reverse';ax.YTick=1:height(A);ax.YLim=[.3 height(A)+.7];
    if pane==1,ax.YTickLabel=labels;xlabel(ax,'Hard-map area MAE (km²)');title(ax,'a  Area error','FontWeight','normal');
    else,ax.YTickLabel={};xlabel(ax,'Pooled IoU (%)');title(ax,'b  Spatial overlap','FontWeight','normal');end
    style(ax,'x');
end
saveall(f,out,'Q2_Fig02_fusion_comparison');
% Figure 3: paired area error, not a changed segmentation boundary.
U=readtable(fullfile(d,'development_area_units.csv'),'TextType','string');
f=canvas(17,8.0);t=tiledlayout(f,1,2,'TileSpacing','loose','Padding','compact');
ax=nexttile(t);hold(ax,'on');
scatter(ax,U.A_ref_km2,U.A_RF22_hard_km2,17,gray,'o','DisplayName','22F RF map');
scatter(ax,U.A_ref_km2,U.A_est_km2,23,teal,'+','DisplayName','Calibrated total');
mx=1.03*max([U.A_ref_km2;U.A_RF22_hard_km2;U.A_est_km2]);plot(ax,[0 mx],[0 mx],'--','Color',ink,'HandleVisibility','off');
xlim(ax,[0 mx]);ylim(ax,[0 mx]);xlabel(ax,'Reference class-1 area (km²)');ylabel(ax,'Estimated area (km²)');title(ax,'a  Area agreement','FontWeight','normal');legend(ax,'Location','northwest','Box','off','FontSize',9.5);style(ax,'y');
ax=nexttile(t);hold(ax,'on');old=abs(U.A_RF22_hard_km2-U.A_ref_km2);new=abs(U.A_est_km2-U.A_ref_km2);
for region=["east","west"]
    ix=U.region==region;color=blue;marker='o';if region=="west",color=orange;marker='^';end
    scatter(ax,old(ix),new(ix),22,color,marker,'DisplayName',char(region));
end
mx=1.03*max([old;new]);plot(ax,[0 mx],[0 mx],'--','Color',ink,'HandleVisibility','off');xlim(ax,[0 mx]);ylim(ax,[0 mx]);
xlabel(ax,'22F RF absolute error (km²)');ylabel(ax,'Calibrated absolute error (km²)');title(ax,'b  Paired image errors','FontWeight','normal');legend(ax,'Location','northwest','Box','off','FontSize',9.5);style(ax,'y');
saveall(f,out,'Q2_Fig03_area_calibration');
% Figure 4: ordered rules and empirically audited uncertainty.
f=canvas(17,12.2);t=tiledlayout(f,2,2,'TileSpacing','loose','Padding','compact');
ax=nexttile(t);hold(ax,'on');colors=[.78 .87 .89;.46 .69 .74;.25 .48 .62;.15 .29 .45];
for level=1:4
    ix=U.point_grade==level;scatter(ax,U.A_est_km2(ix),100*U.r_est(ix),18,colors(level,:),'filled','DisplayName',sprintf('Level %d',level));
end
for q=reshape(P.area_thresholds_km2,1,[]),xline(ax,q,':','Color',gray,'HandleVisibility','off');end
for q=reshape(P.fraction_thresholds,1,[]),yline(ax,100*q,':','Color',gray,'HandleVisibility','off');end
xlabel(ax,'Calibrated area (km²)');ylabel(ax,'Relative extent (%)');title(ax,'a  Joint area / extent rule','FontWeight','normal');style(ax,'y');
legend(ax,'Location','northwest','Box','off','FontSize',9.5);
ax=nexttile(t);M=zeros(4);for i=1:height(U),M(U.reference_grade(i),U.point_grade(i))=M(U.reference_grade(i),U.point_grade(i))+1;end
imagesc(ax,M);colormap(ax,graymap());axis(ax,'square');ax.XTick=1:4;ax.YTick=1:4;xlabel(ax,'Point-estimate grade');ylabel(ax,'Reference-rule grade');
for i=1:4,for j=1:4,text(ax,j,i,sprintf('%d',M(i,j)),'HorizontalAlignment','center','Color',ink,'FontSize',10);end,end
title(ax,'b  Rule agreement (110 tiles)','FontWeight','normal');
ax=nexttile(t);S=readtable(fullfile(d,'development_uncertainty_summary.csv'),'TextType','string');hold(ax,'on');
bar(ax,1:3,100*S.area_interval_coverage,.6,'FaceColor',teal,'EdgeColor','none');yline(ax,90,'--','Color',orange,'LineWidth',.8);ax.XTick=1:3;ax.XTickLabel={'All','East','West'};ylim(ax,[0 105]);ylabel(ax,'Area interval coverage (%)');title(ax,'c  Empirical 5-95% envelopes','FontWeight','normal');style(ax,'y');
ax=nexttile(t);hold(ax,'on');
stable=~ismember(lower(string(U.boundary_unstable)),["true","1"]);scatter(ax,100*U.r_est(stable),U.stability(stable),22,teal,'o','DisplayName','Stable');scatter(ax,100*U.r_est(~stable),U.stability(~stable),23,orange,'x','DisplayName','Review flag');
ylim(ax,[.2 1.03]);xlabel(ax,'Estimated extent (%)');ylabel(ax,'Maximum grade probability');title(ax,'d  Boundary ambiguity','FontWeight','normal');legend(ax,'Location','southeast','Box','off','FontSize',9.5);style(ax,'y');
saveall(f,out,'Q2_Fig04_grading_uncertainty');
fprintf('Q2 MATLAB figures rebuilt from frozen source tables.\n');
end
function f=canvas(w,h)
f=figure('Units','centimeters','Position',[2 2 w h],'PaperUnits','centimeters','PaperSize',[w h],'PaperPosition',[0 0 w h],'Color','w');
end
function style(ax,direction)
ax.Box='off';ax.TickDir='out';ax.XColor=[.2 .25 .3];ax.YColor=[.2 .25 .3];ax.GridColor=[.85 .88 .9];ax.GridAlpha=.5;
if direction=='y',ax.YGrid='on';else,ax.XGrid='on';end;ax.Layer='top';
end
function c=graymap()
c=[linspace(.95,.60,128)',linspace(.98,.77,128)',linspace(.99,.82,128)'];
end
function saveall(f,out,name)
handles=findall(f,'-property','FontSize');
sizes=arrayfun(@(h)double(h.FontSize),handles);
assert(all(sizes>=9.5-1e-6),'Ordinary figure text fell below 9.5 source pt.');
fprintf('%s minimum ordinary source FontSize %.2f pt\n',name,min(sizes));
drawnow;
% Allow a sub-point clearance for the workflow header's TrueType ascent box.
header=findall(f,'String','Image segmentation, area accounting and uncertainty remain separate outputs');
if ~isempty(header)
    oldHeaderPosition=header.Position;
    header.Position=oldHeaderPosition-[0 .4/(f.Position(4)*72/2.54) 0 0];
end
% Anchor the full canvas: unguarded exportgraphics can crop outer text.
guard=annotation(f,'rectangle',[0 0 1 1],...
    'Color','white','FaceColor','none','LineWidth',.01);
exportgraphics(f,fullfile(out,[name '.pdf']),...
    'ContentType','vector','BackgroundColor','white');
delete(guard);
if ~isempty(header),header.Position=oldHeaderPosition;end
print(f,fullfile(out,[name '.png']),'-dpng','-r300');
savefig(f,fullfile(out,[name '.fig']));close(f);
end
