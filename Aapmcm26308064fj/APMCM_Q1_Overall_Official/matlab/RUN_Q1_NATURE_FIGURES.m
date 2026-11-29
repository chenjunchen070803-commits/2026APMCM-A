function RUN_Q1_NATURE_FIGURES()
% Python-computed source tables, final figures rebuilt natively in MATLAB.
% No fitting, threshold selection or modification of observations.
root=fileparts(fileparts(mfilename('fullpath')));
d=fullfile(root,'data'); out=fullfile(root,'figures','matlab_output');
if ~isfolder(out),mkdir(out);end
set(groot,'defaultFigureVisible','off','defaultFigureColor','w', ...
 'defaultAxesFontName','Times New Roman','defaultTextFontName','Times New Roman', ...
 'defaultAxesFontSize',11,'defaultTextFontSize',11,'defaultAxesLineWidth',.7, ...
 'defaultAxesBox','off','defaultTextInterpreter','none','defaultLegendInterpreter','none');
ink=[.15 .22 .30];blue=[.25 .36 .57];slate=[.61 .68 .76];orange=[.77 .43 .31];
D=readtable(fullfile(d,'development_summary.csv'),'TextType','string');
P=readtable(fullfile(d,'development_tile_metrics.csv'),'TextType','string');
assert(numel(unique(P.id(P.model=="cooc")))==110);
% Fig 1. Overall allocation; no regional performance panels.
S=readtable(fullfile(d,'spatial_split.csv'),'TextType','string');
states=["train","calibration","validation","test","buffer","quarantine"];
labels={'Training','Calibration','Development','Historical test','Spatial buffer','Georef. excluded'};
n=arrayfun(@(x)nnz(S.split==x),states);assert(sum(n)==1000);
f=canvas(17,5.8);ax=axes(f,'Position',[.27 .19 .68 .72]);hold(ax,'on');
cc=[blue;slate;.38 .54 .64;orange;.76 .78 .79;.88 .88 .88];
for j=1:6
 barh(ax,j,n(j),.60,'FaceColor',cc(j,:),'EdgeColor','none');
 text(ax,n(j)+8,j,sprintf('%d (%.1f%%)',n(j),n(j)/10),'FontSize',11,'Color',ink);
end
ax.YTick=1:6;ax.YTickLabel=labels;ax.YDir='reverse';ax.YLim=[.4 6.6];ax.XLim=[0 710];ax.XTick=0:200:600;
xlabel(ax,'Image triplets (256 x 256 pixels)');style(ax,'x');savefigures(f,out,'Q1_Fig01_protocol');
% Fig 2. All panels use the freshly trained BASE model, never legacy.
mods=["base","multi","opt","cooc","lee"];iou=zeros(1,5);mae=iou;
for j=1:5
 z=D(D.model==mods(j)&D.region=="overall",:);assert(height(z)==1);iou(j)=z.iou;mae(j)=z.area_mae_km2;
end
assert(abs(iou(1)-39.2847096153073)<1e-8);assert(abs(mae(4)-.070407539489864)<1e-10);
f=canvas(17,7.4);t=tiledlayout(f,1,3,'Padding','compact','TileSpacing','loose');
colors=[slate;.43 .60 .70;.35 .52 .64;blue;orange];
for j=1:2
 ax=nexttile(t);hold(ax,'on');if j==1,v=iou;else,v=mae;end
 for k=1:5,bar(ax,k,v(k),.72,'FaceColor',colors(k,:),'EdgeColor','none');end
 ax.XTick=1:5;ax.XTickLabel={'7F','13F','18F','22F','24F'};xtickangle(ax,45);xlabel(ax,'RF features');
 if j==1,ylabel(ax,'IoU (%)');ylim(ax,[0 60]);panel(ax,'a  Spatial overlap');
 else,ylabel(ax,'Area MAE (km²)');ylim(ax,[0 .20]);panel(ax,'b  Area error');end
 style(ax,'y');
end
ax=nexttile(t);hold(ax,'on');
z=P(P.model=="base",:);scatter(ax,z.ref_km2,z.pred_km2,15,slate,'o','DisplayName','7F RF');
z=P(P.model=="cooc",:);scatter(ax,z.ref_km2,z.pred_km2,15,blue,'+','DisplayName','22F RF');
z0=P(P.model=="base",:);mx=max([z.ref_km2;z.pred_km2;z0.ref_km2;z0.pred_km2]);mx=ceil(mx*10)/10;
plot(ax,[0 mx],[0 mx],'--','Color',ink,'HandleVisibility','off');xlim(ax,[0 mx]);ylim(ax,[0 mx]);
xlabel(ax,'Reference (km²)');ylabel(ax,'Predicted (km²)');panel(ax,'c  Area agreement');style(ax,'y');
legend(ax,'Location','northwest','Box','off','FontSize',11);
savefigures(f,out,'Q1_Fig02_ablation');
% Fig 3. Fixed small-area bins and exact FP-FN areas; normalize appearances.
R=readtable(fullfile(d,'q1_independent_reaggregation.csv'),'TextType','string');
G=readtable(fullfile(d,'development_rgb_strata_summary.csv'),'TextType','string');
f=canvas(17,10.2);t=tiledlayout(f,2,2,'Padding','compact','TileSpacing','loose');
ax=nexttile(t);hold(ax,'on');mod2=["base","cooc"];edges=[0 .01 .05 .20 inf];
for j=1:2
 z=P(P.model==mod2(j),:);med=zeros(1,4);
 for k=1:4
  sel=z.ref_fraction>=edges(k)&z.ref_fraction<edges(k+1)&z.ref_km2>0;
  med(k)=median(z.relative_abs_error_pct(sel));
 end
 if j==1,c=slate;mk='s';else,c=blue;mk='o';end
 plot(ax,1:4,med,['-' mk],'Color',c,'LineWidth',1.5,'MarkerSize',5,'DisplayName',sprintf('%dF RF',7+15*(j-1)));
end
ax.XTick=1:4;ax.XTickLabel={'<1%','1-5%','5-20%','>=20%'};ax.XLim=[.75 4.25];ax.YLim=[0 260];
ylabel(ax,'Median |RAE| (%)');xlabel(ax,'Reference inundation share');panel(ax,'a  Small-area errors');style(ax,'y');
legend(ax,'Box','off','Location','northeast','FontSize',11);
ax=nexttile(t);hold(ax,'on');fp=zeros(1,2);fn=fp;
for j=1:2,z=R(R.model==mod2(j),:);fp(j)=z.fp_area_km2;fn(j)=z.fn_area_km2;end
barh(ax,[1 2],[-fn(:) fp(:)],.65,'stacked','EdgeColor','none');
bb=findobj(ax,'Type','Bar');bb(1).FaceColor=orange;bb(2).FaceColor=blue;
xline(ax,0,'Color',ink,'HandleVisibility','off');
ax.YTick=1:2;ax.YTickLabel={'7F RF','22F RF'};ax.YDir='reverse';ax.XLim=[-17 17];ax.XTick=[-15 0 15];
xlabel(ax,'Area contribution (km²)');panel(ax,'b  Omission and commission');style(ax,'x');
legend(ax,{'FN (-)','FP (+)'},'Box','off','Location','southoutside','Orientation','horizontal','FontSize',11);
ax=nexttile(t,3,[1 2]);hold(ax,'on');classes=["optical_dark","optical_green_dominant","optical_other","optical_bright"];
names={'Dark','Green-dominant','Other','Bright'};vals=zeros(4,2);cnt=zeros(4,1);
for j=1:4
 z=G(G.model=="cooc"&G.appearance==classes(j),:);assert(height(z)==1);
 vals(j,:)=[100*z.FP/max(1,z.FP+z.TN),100*z.FN/max(1,z.FN+z.TP)];cnt(j)=z.valid_pixels;
 names{j}=sprintf('%s (n=%s)',names{j},char(string(cnt(j))));
end
bars=barh(ax,1:4,vals,.7,'grouped','EdgeColor','none');bars(1).FaceColor=blue;bars(2).FaceColor=orange;
ax.YTick=1:4;ax.YTickLabel=names;ax.YDir='reverse';ax.XLim=[0 70];
xlabel(ax,'Conditional error rate (%)');panel(ax,'c  RGB appearance proxies: sample-size-normalized errors');style(ax,'x');
legend(ax,{'FPR','FNR'},'Box','off','Location','eastoutside','FontSize',11);
T=table(classes',cnt,vals(:,1),vals(:,2),'VariableNames',{'appearance','pixels','FPR_pct','FNR_pct'});
writetable(T,fullfile(out,'Q1_appearance_rates.csv'));savefigures(f,out,'Q1_Fig03_error_analysis');
% Fig 4. All CV folds, all supplied seeds, all specified SAR shifts.
C=readtable(fullfile(d,'spatial_cv_summary.csv'),'TextType','string');
E=readtable(fullfile(d,'sensitivity_summary.csv'),'TextType','string');
Q=readtable(fullfile(d,'three_seed_dev_summary.csv'),'TextType','string');
fold=str2double(string(C.fold));f=canvas(17,9.3);t=tiledlayout(f,2,2,'Padding','compact','TileSpacing','loose');
ax=nexttile(t);hold(ax,'on');
for j=1:2
 v=zeros(3,1);for k=1:3,z=C(C.model==mod2(j)&fold==k-1,:);assert(height(z)==1);v(k)=z.iou_pct;end
 if j==1,c=slate;mk='s';else,c=blue;mk='o';end
 plot(ax,1:3,v,['-' mk],'Color',c,'LineWidth',1.4,'DisplayName',sprintf('%dF RF',7+15*(j-1)));
end
ax.XTick=1:3;ax.XLim=[.7 3.3];ax.YLim=[35 100];xlabel(ax,'Spatial fold');ylabel(ax,'IoU (%)');panel(ax,'a  Buffered spatial CV');style(ax,'y');
legend(ax,'Box','off','Location','southoutside','Orientation','horizontal','FontSize',11);
ax=nexttile(t);hold(ax,'on');z=Q(Q.region=="overall",:);assert(height(z)==3);
plot(ax,1:3,z.iou,'-o','Color',blue,'LineWidth',1.4);yline(ax,mean(z.iou),'--','Color',orange);
ax.XTick=1:3;ax.XLim=[.7 3.3];ax.YLim=[48 50];xlabel(ax,'Sampling/training seed');ylabel(ax,'IoU (%)');panel(ax,'b  Seed stability (zoom)');style(ax,'y');
ax=nexttile(t,3,[1 2]);hold(ax,'on');tag=["unchanged","SAR shift 1px","SAR shift 2px"];v=zeros(1,3);
for j=1:3,z=E(E.perturb==tag(j),:);assert(height(z)==1);v(j)=z.IoU;end
plot(ax,0:2,v,'-o','Color',blue,'LineWidth',1.6,'MarkerSize',5);
for j=1:3,text(ax,j-1+.04,v(j)+1.0,sprintf('%.2f%%',v(j)),'FontSize',11,'Color',ink,'VerticalAlignment','bottom');end
ax.XTick=0:2;ax.XLim=[-.1 2.35];ax.YLim=[38 53];xlabel(ax,'Simulated SAR displacement (pixels)');ylabel(ax,'IoU (%)');panel(ax,'c  Registration sensitivity');style(ax,'y');
savefigures(f,out,'Q1_Fig04_robustness');
% Fig 5. Raster source imagery with vector titles and clear error colors.
M=load(fullfile(d,'q1_examples_for_matlab.mat'));f=canvas(17,15.5);t=tiledlayout(f,4,4,'Padding','compact','TileSpacing','compact');
heads={'Pre-event RGB','Post-event SAR','Supplied label','TP / FP / FN'};
for row=1:4
 rgb=M.(sprintf('RGB_%d',row));s=M.(sprintf('SAR_%d',row));y=M.(sprintf('LABEL_%d',row));e=M.(sprintf('ERROR_%d',row));id=M.(sprintf('TILE_ID_%d',row));
 assert(ismember(double(id),P.id(P.model=="cooc")));assert(all(ismember(e(:),0:3)));
 for col=1:4
  ax=nexttile(t);
  switch col
   case 1,image(ax,rgb);
   case 2,imagesc(ax,s,[0 255]);colormap(ax,gray(256));
   case 3,imagesc(ax,y,[0 1]);colormap(ax,gray(2));
   case 4,imagesc(ax,e,[0 3]);colormap(ax,[.94 .94 .94;blue;orange;.67 .27 .37]);
  end
  axis(ax,'image');axis(ax,'off');
  if row==1,title(ax,heads{col},'FontSize',11,'FontWeight','normal','Color',ink);end
  if col==1,text(ax,7,18,sprintf('Tile %d',id),'Color','w','BackgroundColor',ink,'FontSize',11,'Margin',2);end
 end
end
sgtitle(t,'Errors: blue = TP; orange = FP; red = FN; light gray = TN','FontSize',11,'FontWeight','normal','Color',ink,'FontName','Times New Roman');
savefigures(f,out,'Q1_Fig05_real_cases');
% Fig 6. Descriptive impurity importance, with readable feature labels.
I=readtable(fullfile(d,'feature_importance.csv'),'TextType','string');I=sortrows(I(I.model=="cooc",:),'importance','descend');I=I(1:12,:);
f=canvas(17,6.9);ax=axes(f,'Position',[.36 .20 .60 .75]);
barh(ax,1:12,I.importance,.68,'FaceColor',blue,'EdgeColor','none');ax.YTick=1:12;ax.YTickLabel=cellstr(I.feature);ax.YDir='reverse';ax.YLim=[.25 12.75];
xlabel(ax,'RF impurity importance');style(ax,'x');savefigures(f,out,'Q1_Fig06_feature_importance');
fid=fopen(fullfile(root,'MATLAB_RUN_LOG.txt'),'w','n','UTF-8');cl=onCleanup(@()fclose(fid));
fprintf(fid,'MATLAB %s\nRun: %s\n6 main figures: PDF + PNG + FIG. Python source metrics unchanged.\n',version,char(datetime('now')));
fprintf(fid,'Fig2 base/legacy mismatch corrected. Appearance FPR/FNR computed from supplied counts.\n');
fprintf('SUCCESS: all six figures saved in %s\n',out);
end
function f=canvas(w,h)
f=figure('Units','centimeters','Position',[2 2 w h],'Color','w','Visible','off');
end
function style(ax,dir)
ax.FontSize=11;ax.FontName='Times New Roman';ax.Box='off';ax.TickDir='out';ax.LineWidth=.7;
ax.XColor=[.15 .22 .30];ax.YColor=ax.XColor;ax.GridColor=[.84 .87 .90];ax.GridAlpha=.45;
ax.XGrid=strcmp(dir,'x');ax.YGrid=strcmp(dir,'y');
end
function panel(ax,s)
title(ax,s,'FontSize',11,'FontWeight','normal','Color',[.15 .22 .30]);
end
function savefigures(f,out,n)
drawnow;savefig(f,fullfile(out,[n '.fig']));
exportgraphics(f,fullfile(out,[n '.pdf']),'ContentType','vector','BackgroundColor','white');
exportgraphics(f,fullfile(out,[n '.png']),'Resolution',400,'BackgroundColor','white');
close(f);
end
