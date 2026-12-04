function plot_figure1(calibrationFile,out)
%PLOT_FIGURE1 Figure 1d: peak-to-peak vertical displacement versus drive setting.
    if ~isfolder(out),mkdir(out);end
    S=load(calibrationFile,'sites'); sites=S.sites;
    freqs=[64 128 250];
    colors=[0 .447 .698;.835 .369 0;0 .57 .40];
    offset=[.8127 .9015 1 1.109 1.23];   % multiplicative x offset for P1-P5
    ink=[.16 .19 .21];
    fig=figure('Visible','off','Color','w','Units','centimeters','Position',[2 2 9 9.2]);
    try, fig.Theme='light'; catch, end
    ax=axes(fig,'Units','centimeters','Position',[1.3 1.0 7.2 7.95]); hold(ax,'on');
    set(ax,'XScale','log','YScale','log','XLim',[.74 84],'YLim',[.35 80], ...
        'XTick',[1 3 5 10 18 35 61],'YTick',[.5 1 5 10 50],'FontName','Arial','FontSize',7, ...
        'TickDir','out','Box','off','LineWidth',.6,'XColor',ink,'YColor',ink,'XMinorTick','off','YMinorTick','off','Color','w');
    for i=1:3
        s=sites(sites.FrequencyHz==freqs(i),:);
        if freqs(i)~=250, s=s(s.Pot>=5,:); end
        drives=unique(s.Pot)';
        means=arrayfun(@(d)mean(s.DisplacementUm(s.Pot==d & s.Position<=4)),drives);
        fit=polyfit(log10(drives),log10(means),1);
        x=logspace(log10(drives(1)),log10(drives(end)),160);
        plot(ax,x,10.^polyval(fit,log10(x)),'-','Color',colors(i,:),'LineWidth',.95);
        for p=1:5
            q=s(s.Position==p,:); q=sortrows(q,'Pot');
            marker='o'; if p==5, marker='diamond'; end
            plot(ax,q.Pot*offset(p),q.DisplacementUm,'LineStyle','none','Marker',marker,'MarkerSize',4, ...
                'MarkerFaceColor',colors(i,:),'MarkerEdgeColor','w','LineWidth',.30);
        end
    end
    xlabel(ax,'Drive setting'); ylabel(ax,['Displacement (' char(181) 'm)']);
    key=axes(fig,'Units','centimeters','Position',[1.5 7.3 3.6 1.4],'XLim',[0 3.6],'YLim',[0 1.4]);
    axis(key,'off'); hold(key,'on');
    for i=1:3
        y=1.25-(i-1)*.42;
        plot(key,[0 .35],[y y],'-','Color',colors(i,:),'LineWidth',1.2);
        text(key,.45,y,sprintf('%d Hz',freqs(i)),'FontName','Arial','FontSize',7,'Color',ink);
    end
    plot(key,2.1,1.25,'o','MarkerSize',4,'MarkerFaceColor',ink,'MarkerEdgeColor','w','LineWidth',.30);
    text(key,2.3,1.25,[char(80) '1' char(8211) 'P4'],'FontName','Arial','FontSize',7,'Color',ink);
    plot(key,2.1,.83,'diamond','MarkerSize',4,'MarkerFaceColor',ink,'MarkerEdgeColor','w','LineWidth',.30);
    text(key,2.3,.83,'P5','FontName','Arial','FontSize',7,'Color',ink);
    exportgraphics(fig,fullfile(out,'Figure1d.png'),'Resolution',300,'BackgroundColor','white');
    exportgraphics(fig,fullfile(out,'Figure1d.pdf'),'ContentType','vector','BackgroundColor','white');
    close(fig);
end
