function Q3_INDEPENDENT_REVIEW()
% Read-only evidence atlas: true dated inputs, no predictions in blind pages.
root=fileparts(fileparts(mfilename('fullpath')));
set(groot,'defaultAxesFontName','Arial','defaultAxesFontSize',9,'defaultTextFontName','Arial','defaultTextFontSize',9);
out=fullfile(root,'human_review');D=load(fullfile(out,'blind_review_images.mat'));
titles={'Jul 01 | L8 RGB','Jul 03 | S2 NRG','Jul 07 | GF3B HH','Jul 12 | S2 RGB','Jul 13 | S2 NRG'};
arrays={D.l8rgb,D.s2jul03,D.hh,D.s2jul12,D.s2jul13};
valids={D.valid_l8,D.valid_jul03,D.valid_hh,D.valid_jul12,D.valid_jul13};
pdf=fullfile(out,'blind_review_atlas.pdf');
for page=1:6
    f=figure('Visible','off','Color','w','Units','centimeters','Position',[2 2 21 20]);
    annotation(f,'textbox',[.03 .948 .94 .045],'String',sprintf('Dated image review | page %d/6 | water/visibility at crosshair',page),'EdgeColor','none','FontSize',10,'FontWeight','bold');
    for row=1:4
        idx=(page-1)*4+row;y=D.site_row(idx);x=D.site_col(idx);ys=y-32:y+32;xs=x-32:x+32;
        for col=1:5
            ax=axes(f,'Position',[.065+(col-1)*.182 .746-(row-1)*.213 .168 .175]);
            a=arrays{col};if ndims(a)==2,imagesc(ax,a(ys,xs));colormap(ax,gray(256));clim(ax,[0 1]);else,image(ax,a(ys,xs,:));end
            axis(ax,'image');axis(ax,'off');hold(ax,'on');
            plot(ax,[29 32],[33 33],'y-','LineWidth',.7);plot(ax,[34 37],[33 33],'y-','LineWidth',.7);plot(ax,[33 33],[29 32],'y-','LineWidth',.7);plot(ax,[33 33],[34 37],'y-','LineWidth',.7);
            if ~valids{col}(y,x),text(ax,33,58,'NO DATA','Color','w','FontSize',9,'FontWeight','bold','HorizontalAlignment','center');end
            if row==1,title(ax,titles{col},'FontSize',9,'FontWeight','normal');end
            if col==1,text(ax,-3,33,sprintf('R%02d',idx),'Rotation',90,'HorizontalAlignment','center','FontSize',9,'Clipping','off');end
        end
    end
    annotation(f,'textbox',[.03 .015 .94 .06],'String',{'65 x 65 pixels per panel on 20 m accounting grid (1.3 km); native optical 10/30 m.','Shared display stretch; NRG = near-infrared/red/green; HH = scene-relative log DN. Clouds retained.'},'EdgeColor','none','FontSize',9);
    base=fullfile(out,sprintf('blind_review_page%02d',page));savefig(f,[base '.fig']);exportgraphics(f,[base '.png'],'Resolution',250);
    guard=annotation(f,'rectangle',[0 0 1 1],'Color','white','FaceColor','none','LineWidth',.01);
    if page==1,exportgraphics(f,pdf,'ContentType','vector','BackgroundColor','white');else,exportgraphics(f,pdf,'ContentType','vector','BackgroundColor','white','Append',true);end
    delete(guard);close(f);
end
P=load(fullfile(root,'results','published_panel_overlay.mat'));
frames={[63 1780 78 1372],[100 1875 92 1857],[91 2525 112 1945]};counter=0;
for names={'g003','g004','g005'}
    counter=counter+1;frame=frames{counter};name=names{1};im=imread(fullfile(root,'published',[name '.png']));
    f=figure('Visible','off','Color','w','Units','centimeters','Position',[2 2 17 17]);
    ax=axes(f,'Position',[.015 .105 .97 .84]);image(ax,im);axis(ax,'image');axis(ax,'off');hold(ax,'on');
    u=P.([name '_pixel_x']);v=P.([name '_pixel_y']);
    outside=u<frame(1)|u>frame(2)|v<frame(3)|v>frame(4);rr=double(P.roi);cc=double(P.core);rr(outside)=NaN;cc(outside)=NaN;
    contour(ax,u,v,rr,[.5 .5],'Color',[0 0 0],'LineWidth',1.8);
    contour(ax,u,v,rr,[.5 .5],'Color',[.95 .1 .85],'LineWidth',.8,'LineStyle','--');
    contour(ax,u,v,cc,[.5 .5],'Color',[0 0 0],'LineWidth',1.3);
    contour(ax,u,v,cc,[.5 .5],'Color',[1 .95 .1],'LineWidth',.65);
    xlim(ax,[.5 size(im,2)+.5]);ylim(ax,[.5 size(im,1)+.5]);
    annotation(f,'textbox',[.03 .945 .94 .045],'String',['Published panel extent only | ' name],'EdgeColor','none','FontSize',10,'FontWeight','bold');
    annotation(f,'textbox',[.025 .005 .96 .095],'String',{'Dashed magenta: frozen AOI; yellow: unchanged candidate outline.','Approximate printed ticks/scale; no independent registration residual.','Source: Shan et al., Remote Sensing 18 (2026), 4011; no screenshot accuracy.'},'EdgeColor','none','FontSize',9);
    base=fullfile(root,'published',[name '_extent_overlay']);savefig(f,[base '.fig']);exportgraphics(f,[base '.png'],'Resolution',300);
    guard=annotation(f,'rectangle',[0 0 1 1],'Color','white','FaceColor','none','LineWidth',.01);exportgraphics(f,[base '.pdf'],'ContentType','vector','BackgroundColor','white');delete(guard);close(f);
end
disp('Q3_INDEPENDENT_REVIEW_COMPLETE');
end
