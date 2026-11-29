function PLOT_REFERENCE_LANDCOVER()
% Frozen110development errors by reference-year map class; no causal claims.
root=fileparts(mfilename('fullpath'));out=fullfile(root,'results');
assert(isfile(fullfile(out,'COMPLETE.json')),'Reference stratification must finish first.');
T=readtable(fullfile(out,'reference_class_summary.csv'),'TextType','string');
A=T(T.region=="all"&T.scope=="all_valid"&T.valid_pixels>0&T.class_code~=0,:);
A=sortrows(A,'class_code');B=T(T.region=="all"&T.scope=="class_interior_3x3",:);
[found,loc]=ismember(A.class_code,B.class_code);assert(all(found));B=B(loc,:);
labels=replace(string(A.class_name),["Bare / sparse vegetation","Herbaceous wetland"],["Bare / sparse","Herb. wetland"]);
set(groot,'defaultAxesFontName','Times New Roman','defaultTextFontName','Times New Roman',...
    'defaultAxesFontSize',10.5,'defaultTextFontSize',10.5,'defaultLegendFontSize',10.5,...
    'defaultTextInterpreter','none','defaultLegendInterpreter','none');
f=figure('Visible','off','Color','w','Units','centimeters','Position',[2 2 17 14.4]);
tl=tiledlayout(f,2,2,'TileSpacing','loose','Padding','compact');
gray=[.57 .64 .70];teal=[.10 .48 .45];orange=[.78 .40 .24];blue=[.24 .37 .57];n=height(A);
ax=nexttile(tl);b=barh(ax,1:n,[A.support_km2 B.support_km2],.8,'EdgeColor','none');b(1).FaceColor=gray;b(2).FaceColor=teal;
style(ax,n,labels);xlabel(ax,'Valid support (km²)');title(ax,'a  Reference-class support','FontWeight','normal');
legend(ax,{'All valid','3x3 interior'},'Location','northoutside','Orientation','horizontal','Box','off');
ax=nexttile(tl);b=barh(ax,1:n,[A.fp_km2 -A.fn_km2],.8,'EdgeColor','none');b(1).FaceColor=orange;b(2).FaceColor=blue;hold(ax,'on');xline(ax,0,'-','Color',[.3 .3 .3]);
style(ax,n,[]);xlabel(ax,'Signed error area (km²)');title(ax,'b  FP / FN contributions','FontWeight','normal');
legend(ax,{'FP (+)','FN (-)'},'Location','northoutside','Orientation','horizontal','Box','off');
for pane=1:2
    ax=nexttile(tl);hold(ax,'on');
    if pane==1,full=100*A.fpr;inner=100*B.fpr;else,full=100*A.fnr;inner=100*B.fnr;end
    for k=1:n,plot(ax,[full(k) inner(k)],[k k],'-','Color',[.78 .81 .83],'HandleVisibility','off');end
    plot(ax,full,1:n,'o','Color',gray,'MarkerFaceColor',gray,'MarkerSize',4.5,'LineStyle','none');
    plot(ax,inner,1:n,'d','Color',teal,'MarkerFaceColor',teal,'MarkerSize',4.5,'LineStyle','none');
    if pane==1,style(ax,n,labels);xlabel(ax,'False-positive rate (%)');title(ax,'c  Error rate on reference negatives','FontWeight','normal');
    else,style(ax,n,[]);xlabel(ax,'False-negative rate (%)');title(ax,'d  Error rate on reference positives','FontWeight','normal');end
    if pane==1,xlim(ax,[0 10]);ax.XTick=0:2:10;else,xlim(ax,[0 100]);end
end
fontHandles=findall(f,'-property','FontSize');
for k=numel(fontHandles):-1:1,if fontHandles(k).FontSize<10.5,fontHandles(k).FontSize=10.5;end,end
sizes=arrayfun(@(h)double(h.FontSize),fontHandles);
for k=1:numel(fontHandles),if sizes(k)<10.5-1e-6,fprintf('Small font object: %s %.6f\n',class(fontHandles(k)),sizes(k));end,end
assert(min(sizes)>=10.5-1e-6);
guard=annotation(f,'rectangle',[0 0 1 1],'Color','white','FaceColor','none','LineWidth',.01);
exportgraphics(f,fullfile(out,'Reference_Landcover_20261128.pdf'),'ContentType','vector','BackgroundColor','white');
delete(guard);exportgraphics(f,fullfile(out,'Reference_Landcover_20261128.png'),'Resolution',300,'BackgroundColor','white');
savefig(f,fullfile(out,'Reference_Landcover_20261128.fig'));close(f);
fprintf('Reference land-cover figure completed: %d nonempty classes, minimum source FontSize %.2f pt\n',n,min(sizes));
end
function style(ax,n,labels)
ax.YDir='reverse';ax.YTick=1:n;ax.YLim=[.4 n+.6];
if isempty(labels),ax.YTickLabel={};else,ax.YTickLabel=labels;end
ax.Box='off';ax.TickDir='out';ax.XGrid='on';ax.GridAlpha=.14;ax.Layer='top';
end
