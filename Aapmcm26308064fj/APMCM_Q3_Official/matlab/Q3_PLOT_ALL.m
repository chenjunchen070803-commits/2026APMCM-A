function Q3_PLOT_ALL(root)
% All final scientific figures are drawn and exported in MATLAB.
if nargin<1,root=fileparts(fileparts(mfilename('fullpath')));end
addpath(fullfile(root,'matlab'));maxNumCompThreads(2);C=sample_theme();
O=fullfile(root,'figures');if ~isfolder(O),mkdir(O);end
D=load(fullfile(root,'results/change/q3_figure_data.mat'));F=load(fullfile(root,'results/final/q3_final_figure_data.mat'));Q=load(fullfile(root,'results/q2_transfer/q2_transfer_figure_data.mat'));V=load(fullfile(root,'results/geometry_audit/context_vectors.mat'));
S=readtable(fullfile(root,'results/change/area_scenarios.csv'),'TextType','string','Delimiter',',');central=S(S.scenario=="central",:);
M=readtable(fullfile(root,'results/change/model_sensitivity.csv'),'TextType','string','Delimiter',',');T=readtable(fullfile(root,'results/q2_transfer/transfer_comparison.csv'),'TextType','string','Delimiter',',');G=readtable(fullfile(root,'results/change/geometric_shift_sensitivity.csv'),'TextType','string','Delimiter',',');
mainArea=sum(F.main,'all')*.0004;coreArea=sum(D.newcentral,'all')*.0004;

% Figure1: all observations use the same map coordinates and display rule.
f=sample_canvas(170,130);head(f,'Observation dates define the interpretation',C);
dates={'08 Jan 2026','07 Jul 2026','13 Jul 2026'};sources={'MUX | storage 3-2-1','GF3B HH | log-DN power','MUX | storage 3-2-1'};
rgb1=permute(D.before([3 2 1],:,:),[2 3 1]);rgb2=permute(D.followup([3 2 1],:,:),[2 3 1]);
for c=1:3
 z=[reshape(rgb1(:,:,c),[],1);reshape(rgb2(:,:,c),[],1)];q=quantile(z(isfinite(z)),[.01 .99]);rgb1(:,:,c)=max(0,min(1,(rgb1(:,:,c)-q(1))/(q(2)-q(1)))).^.6;rgb2(:,:,c)=max(0,min(1,(rgb2(:,:,c)-q(1))/(q(2)-q(1)))).^.6;
end
for k=1:3
 ax=axes(f,'Position',[.10+(k-1)*.31 .22 .245 .63]);
 if k==1,image(ax,D.x(1,:)/1000,D.y(:,1)/1000,rgb1);elseif k==3,image(ax,D.x(1,:)/1000,D.y(:,1)/1000,rgb2);else,imagesc(ax,D.x(1,:)/1000,D.y(:,1)/1000,D.hh,quantile(D.hh(D.roi),[.01 .99]));colormap(ax,gray(256));end
 mapstyle(ax,k==1);hold(ax,'on');plot(ax,V.lake_outline(:,1)/1000,V.lake_outline(:,2)/1000,'w--','LineWidth',.6);
 title(ax,{sprintf('%c  %s','a'+k-1,dates{k}),sources{k}},'FontSize',9.5,'FontWeight','normal');
end
foot(f,{'20 m UTM49 grid; dashed outline = supplied historical reservoir polygon.',...
 'Optical: shared pooled 1–99% stretch + gamma 0.6; standard band order is assumed.',...
 'Main input: Jan8 pre-optical + Jul7 post-SAR. Jul13 is separate follow-up context.'},C,.025,.125);
sample_export(f,O,'Q3_Fig01_observation_chain');

% Figure2: core map, set identity, then explicit screening chain.
f=sample_canvas(170,160);head(f,'Spatial difference contains both new water and retreat',C);
ax=axes(f,'Position',[.09 .19 .36 .65]);imagesc(ax,D.x(1,:)/1000,D.y(:,1)/1000,F.class_main,[0 4]);colormap(ax,[C.gray;1 1 1;C.blue;C.orange;C.purple]);mapstyle(ax,true);title(ax,'a  Retrospective consensus map','FontSize',9.5,'FontWeight','normal');
ax=axes(f,'Position',[.66 .58 .30 .25]);vals=[central.prewater_km2 central.postwater_km2 central.new_total_before_buffer_km2 central.retreat_km2 central.net_change_km2];
barh(ax,1:5,vals,.60,'FaceColor',C.blue,'EdgeColor','none');set(ax,'YTick',1:5,'YTickLabel',{'Pre (Jan)','Post (Jul7)','Raw new','Retreat','Net'},'YDir','reverse','FontSize',10);xlim(ax,[-1 4.8]);xline(ax,0,'Color',C.ink,'LineWidth',.6);xlabel(ax,'Observed set area (km²)','FontSize',9.5);title(ax,'b  Local area accounting','FontSize',9.5,'FontWeight','normal');
for j=1:5,if vals(j)<0,al='left';tx=.12;else,al='left';tx=vals(j)+.07;end,text(ax,tx,j,sprintf('%.3f',vals(j)),'HorizontalAlignment',al,'FontSize',9.5);end
ax=axes(f,'Position',[.66 .22 .30 .23]);vals=[central.new_total_before_buffer_km2 coreArea mainArea];b=barh(ax,1:3,vals,.58,'FaceColor','flat','EdgeColor','none');b.CData=[C.gray;C.orange;C.teal];set(ax,'YTick',1:3,'YTickLabel',{'Raw new','Local core','Consensus'},'YDir','reverse','FontSize',10);xlim(ax,[0 2.05]);xlabel(ax,'Candidate area (km²)','FontSize',9.5);title(ax,'c  Support constraints','FontSize',9.5,'FontWeight','normal');for j=1:3,text(ax,vals(j)+.035,j,sprintf('%.4f',vals(j)),'FontSize',9.5);end
names={'Uncertain','Dry','Persistent','New core','Retreat'};pal=[C.gray;1 1 1;C.blue;C.orange;C.purple];for j=1:5,x=.035+(j-1)*.195;annotation(f,'rectangle',[x .11 .018 .014],'FaceColor',pal(j,:),'EdgeColor',C.gray,'LineWidth',.4);annotation(f,'textbox',[x+.023 .101 .17 .035],'String',names{j},'EdgeColor','none','Margin',0,'FontSize',9.5);end
foot(f,{'Post − pre = raw new − retreat; screened consensus is a subset of raw new.',...
 'Jan8 pre-optical + Jul7 post-SAR in the main chain; uncertainty reasons are layered.'},C,.025,.06);
sample_export(f,O,'Q3_Fig02_spatial_change');

% Figure3: uncertainty and source-model domain shift, no selected winners.
f=sample_canvas(170,155);head(f,'Assumption sensitivity limits quantitative transfer',C);
ax=axes(f,'Position',[.105 .60 .35 .25]);hold(ax,'on');kk=[2 3 4];cc=[C.gray;C.orange;C.teal];mk={'s','o','^'};
for j=1:3,z=M(M.gmm_components==kk(j)&isnan(M.precontrast_threshold),:);plot(ax,z.membership_threshold,z.new_candidate_km2,['-' mk{j}],'Color',cc(j,:),'LineWidth',1,'MarkerSize',4);end
set(ax,'FontSize',10);ylim(ax,[0 7]);xlim(ax,[.45 .95]);xlabel(ax,'SAR membership threshold','FontSize',9.5);ylabel(ax,'Local core area (km²)','FontSize',9.5);title(ax,'a  Structural / threshold sensitivity','FontSize',9.5,'FontWeight','normal');for j=1:3,lx=.49+(j-1)*.15;plot(ax,[lx lx+.035],[.45 .45],'-','Color',cc(j,:),'LineWidth',1);text(ax,lx+.045,.45,sprintf('K=%d',kk(j)),'FontSize',9.5,'VerticalAlignment','middle');end
ax=axes(f,'Position',[.61 .60 .35 .25]);variants=["pre_cdf_hh","pre_linear_hh","pre_cdf_hv"];branches=["p_rf","p_nn","p_fused"];vals=zeros(3,3);for j=1:3,for m=1:3,z=T(T.variant==variants(j)&T.branch==branches(m),:);vals(j,m)=z.model_positive_km2;end,end
b=bar(ax,vals,.72,'EdgeColor','none');b(1).FaceColor=C.blue;b(2).FaceColor=C.teal;b(3).FaceColor=C.orange;set(ax,'XTick',1:3,'XTickLabel',{'CDF HH','Linear HH','CDF HV'},'XTickLabelRotation',0,'FontSize',10);ylim(ax,[0 33]);ylabel(ax,'Model-positive area (km²)','FontSize',9.5);title(ax,'b  Frozen Q2 / encoding effect','FontSize',9.5,'FontWeight','normal');hold(ax,'on');keys={'RF','Area NN','Fusion'};keycolors=[C.blue;C.teal;C.orange];kx=[.60 1.35 2.35];for j=1:3,plot(ax,[kx(j) kx(j)+.12],[30 30],'-','Color',keycolors(j,:),'LineWidth',3);text(ax,kx(j)+.15,30,keys{j},'FontSize',9.5,'VerticalAlignment','middle');end;for j=1:3,text(ax,j+.22,vals(j,3)+1.0,sprintf('%.3f',vals(j,3)),'HorizontalAlignment','center','FontSize',9.5);end
ax=axes(f,'Position',[.105 .22 .35 .25]);hold(ax,'on');xx=[0 40 80 120];lo=zeros(1,4);hi=lo;for j=1:4,z=G.new_core_km2(G.displacement_component_m==xx(j));lo(j)=min(z);hi(j)=max(z);end
for j=1:4,plot(ax,[xx(j) xx(j)],[lo(j) hi(j)],'-','Color',C.purple,'LineWidth',1.5);plot(ax,xx(j),lo(j),'v','Color',C.purple,'MarkerSize',4);plot(ax,xx(j),hi(j),'^','Color',C.purple,'MarkerSize',4);end
yline(ax,coreArea,'--','Color',C.gray,'LineWidth',.8);set(ax,'FontSize',10,'XTick',xx);xlim(ax,[-10 130]);ylim(ax,[0 2]);xlabel(ax,'Imposed x/y shift component (m)','FontSize',9.5);ylabel(ax,'Local core area (km²)','FontSize',9.5);title(ax,'c  Eight-direction shift stress test','FontSize',9.5,'FontWeight','normal');
ax=axes(f,'Position',[.61 .22 .35 .25]);areas=[sum(F.consensus_lower,'all')*.0004 mainArea coreArea sum(D.newupper,'all')*.0004];b=bar(ax,areas,.58,'FaceColor','flat','EdgeColor','none');b.CData=[C.teal;C.orange;C.gray;C.purple];set(ax,'XTick',1:4,'XTickLabel',{'Strict','Main','Local','Upper'},'FontSize',10);ylim(ax,[0 3.5]);ylabel(ax,'Scenario area (km²)','FontSize',9.5);title(ax,'d  Retained downstream scenarios','FontSize',9.5,'FontWeight','normal');for j=1:4,text(ax,j,areas(j)+.12,sprintf('%.3f',areas(j)),'HorizontalAlignment','center','FontSize',9.5);end
foot(f,{'Target scores are uncalibrated; scenarios span explicit model and processing assumptions.',...
 'Whiskers span all imposed shift directions. The three-component scenario envelope is conditional.'},C,.025,.075);
sample_export(f,O,'Q3_Fig03_sensitivity_transfer');

% Figure4 maps encoding instability without calling model positives water.
f=sample_canvas(170,130);head(f,'Frozen model positives need local physical support',C);
linear=readgeoraster(fullfile(root,'results/q2_transfer/pre_linear_hh_p_fused.tif'));
for k=1:3
 ax=axes(f,'Position',[.10+(k-1)*.31 .22 .245 .63]);
 if k==1,z=double(Q.p_fused_water);ttl={'a  CDF-HH encoding',sprintf('Model positive: %.3f km²',sum(Q.p_fused_water,'all')*.0004)};elseif k==2,z=double(linear>.516666666666667&D.common);ttl={'b  Linear-HH encoding',sprintf('Model positive: %.3f km²',sum(z,'all')*.0004)};else,z=double(F.main);ttl={'c  CDF-HH + local core',sprintf('Consensus: %.4f km²',mainArea)};end
 z(~D.roi|~Q.valid)=2;imagesc(ax,D.x(1,:)/1000,D.y(:,1)/1000,z,[0 2]);colormap(ax,[1 1 1;C.orange;C.gray]);mapstyle(ax,k==1);title(ax,ttl,'FontSize',9.5,'FontWeight','normal');
end
foot(f,{'Identical frozen RF / area U-Net / fusion weights and thresholds; no target-label fitting.',...
 'Model-positive = source recognition class. Main temporal roles: Jan8 pre-optical / Jul7 post-SAR.',...
 'White = unselected; orange = selected; gray = unavailable / outside AOI. Encoding is varied.'},C,.025,.125);
sample_export(f,O,'Q3_Fig04_domain_transfer_maps');
Q3_PLOT_NEAR_EVENT(root);
end
function head(f,s,C)
annotation(f,'textbox',[.03 .947 .94 .04],'String',s,'EdgeColor','none','FontSize',11,'FontWeight','bold','Margin',0,'Color',C.ink);
end
function foot(f,s,C,y,h)
annotation(f,'textbox',[.03 y .94 h],'String',s,'EdgeColor','none','Margin',0,'FontSize',9.5,'Color',C.ink,'VerticalAlignment','bottom');
end
function mapstyle(ax,showy)
set(ax,'YDir','normal','FontSize',10,'XTick',[318 322 326],'YTick',[2532 2536 2540 2544]);axis(ax,'image');xlabel(ax,'Easting (km)','FontSize',9.5);if showy,ylabel(ax,'UTM49 northing (km)','FontSize',9.5);else,set(ax,'YTickLabel',[]);end
end



