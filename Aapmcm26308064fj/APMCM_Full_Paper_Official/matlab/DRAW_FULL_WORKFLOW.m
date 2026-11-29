function DRAW_FULL_WORKFLOW()
root=fileparts(fileparts(mfilename('fullpath')));out=fullfile(root,'figures');if ~isfolder(out),mkdir(out);end
f=figure('Visible','off','Color','w','Units','centimeters','Position',[2 2 17 5.4]);
labels={{'Q1','Identify','probability maps'},{'Q2','Fuse','area and grade'},{'Q3','Transfer','water changes'},{'Q4','Assess','exposure and risk'},{'Q5','Allocate','rolling relief'}};
colors=[.83 .88 .92;.73 .81 .88;.65 .76 .84;.75 .82 .79;.85 .77 .68];
for k=1:5
 x=.018+(k-1)*.199;annotation(f,'textbox',[x .39 .17 .46],'String',labels{k},'FontName','Times New Roman','FontSize',11,'HorizontalAlignment','center','VerticalAlignment','middle','BackgroundColor',colors(k,:),'EdgeColor',[.30 .40 .48],'LineWidth',.8,'FitBoxToText','off');
 if k<5,annotation(f,'arrow',[x+.172 x+.195],[.62 .62],'Color',[.3 .4 .48],'LineWidth',1.0);end
end
annotation(f,'textbox',[.02 .03 .96 .23],'String','Area / grade scenarios  ->  exposure uncertainty  ->  demand and shortage sensitivity','FontName','Times New Roman','FontSize',11,'HorizontalAlignment','center','VerticalAlignment','middle','LineStyle','none','Color',[.22 .3 .4]);
exportgraphics(f,fullfile(out,'Full_Fig01_workflow.pdf'),'ContentType','vector');exportgraphics(f,fullfile(out,'Full_Fig01_workflow.png'),'Resolution',400);savefig(f,fullfile(out,'Full_Fig01_workflow.fig'));close(f);
end
