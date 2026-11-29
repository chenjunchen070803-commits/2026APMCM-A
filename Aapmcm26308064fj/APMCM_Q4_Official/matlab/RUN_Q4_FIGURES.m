function RUN_Q4_FIGURES(selection)
if nargin<1,selection=1:2;end
root=fileparts(fileparts(mfilename('fullpath')));out=fullfile(root,'figures','matlab_output');if ~isfolder(out),mkdir(out);end
set(groot,'defaultAxesFontName','Arial','defaultTextFontName','Arial','defaultAxesFontSize',10,'defaultTextFontSize',10,'defaultLineLineWidth',1.2);A=load(fullfile(root,'results','assessment_maps.mat'));B=load(fullfile(root,'results','static_maps.mat'));T=readtable(fullfile(root,'results','assessment_units.csv'));S=readtable(fullfile(root,'results','boundary_sensitivity.csv'));W=readtable(fullfile(root,'results','weight_sensitivity.csv'));E=readtable(fullfile(root,'results','entropy_weights.csv'));C=[.08 .33 .48;.02 .58 .60;.91 .49 .18;.65 .20 .27];
seqBlue=[linspace(.97,.05,256)' linspace(.99,.25,256)' linspace(1,.48,256)'];seqTeal=[linspace(.93,.03,256)' linspace(.94,.55,256)' linspace(.94,.55,256)'];
if ismember(1,selection)
f=newfig(170,158);tl=tiledlayout(2,2,'TileSpacing','compact','Padding','compact');
ax=nexttile;map(ax,log1p(B.population),A,'log(1 + people / 20 m cell)');colormap(ax,parula);title('(a) Modeled population');hold on;contour(A.x/1000,A.y/1000,A.primary_core,[.5 .5],'Color',C(3,:),'LineWidth',.6);
ax=nexttile;map(ax,B.population_support,A,'Provided population support fraction');caxis([0 1]);colormap(ax,seqTeal);title('(b) Population support');
ax=nexttile;map(ax,A.new_fraction_observed*100,A,'New-water candidate / observed area (%)');colormap(ax,seqBlue);clim(ax,[0 max(A.new_fraction_observed(:),[],'omitnan')*100]);title('(c) Relative extent, 1 km units');
ax=nexttile;map(ax,A.disaster_priority_grade,A,'Assessment priority grade');colormap(ax,[.83 .89 .92;.45 .72 .73;.94 .68 .32;.74 .25 .30]);clim(ax,[.5 4.5]);cb=colorbar(ax);cb.Ticks=1:4;cb.TickLabels={'I','II','III','IV'};title('(d) Priority grade');hold on;plot(A.road_x(A.road_water)/1000,A.road_y(A.road_water)/1000,'.','Color',C(3,:),'MarkerSize',2);saveall(f,out,'Q4_Fig01_spatial_assessment');
end
if ismember(2,selection)
f=newfig(170,125);tiledlayout(2,2,'TileSpacing','compact','Padding','compact');
nexttile;bar(S.population_exposed,'FaceColor',C(2,:));xticks(1:height(S));xticklabels({'Low','Main','Local','Upper','Erode','Dilate'});xtickangle(45);ylabel('Exposed modeled people');title('(a) Population sensitivity');grid on;
nexttile;bar([S.new_candidate_km2 S.built_exposed_km2]);xticks(1:height(S));xticklabels({'Low','Main','Local','Upper','Erode','Dilate'});ylabel('Area (km²)');legend('Candidate','Built area','Location','northwest','Box','off');title('(b) Extent and built exposure');grid on;
nexttile;[~,ix]=sort(T.priority,'descend');ix=ix(1:12);errorbar(1:12,T.('rank')(ix),T.('rank')(ix)-T.rank_q05(ix),T.rank_q95(ix)-T.('rank')(ix),'o','Color',C(1,:),'MarkerFaceColor',C(1,:));xticks(1:12);xticklabels(compose('%d',T.unit(ix)));ylabel('Rank across weight draws');xlabel('1 km assessment unit ID');set(gca,'YDir','reverse');title('(c) Rank stability');grid on;
nexttile;barh(E.weight,'FaceColor',C(3,:));yticks(1:6);yticklabels({'New area','New fraction','log exposed people','Built exposure','Road / water','Terrain / access'});xlabel('Entropy reference weight');title('(d) Entropy reference');xlim([0 .25]);grid on;saveall(f,out,'Q4_Fig02_exposure_robustness');
end
fprintf('Q4 final figures exported.\n');
end
function f=newfig(w,h),f=figure('Visible','off','Color','w','Units','centimeters','Position',[2 2 w/10 h/10]);end
function map(ax,a,A,label),a(~logical(A.roi))=nan;imagesc(ax,A.x/1000,A.y/1000,a,'AlphaData',isfinite(a));set(ax,'YDir','normal','Color',[.95 .95 .95]);axis(ax,'image');xlabel(ax,'UTM 49N easting (km)');ylabel(ax,'Northing (km)');cb=colorbar(ax);drawnow;cb.Label.String=label;cb.FontSize=10;end
function saveall(f,o,n),set(findall(f,'-property','FontSize'),'FontSize',10.5);drawnow;p=f.Position;set(f,'PaperUnits','centimeters','PaperSize',p(3:4),'PaperPosition',[0 0 p(3:4)]);guard=annotation(f,'rectangle',[0 0 1 1],'Color','white','FaceColor','none','LineWidth',.01);exportgraphics(f,fullfile(o,[n '.pdf']),'ContentType','vector','BackgroundColor','white');delete(guard);print(f,fullfile(o,[n '.png']),'-dpng','-r240');savefig(f,fullfile(o,[n '.fig']));close(f);end


