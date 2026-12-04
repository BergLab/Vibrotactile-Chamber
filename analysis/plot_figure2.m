function result=plot_figure2(rawDir,calibrationFile,out)
%PLOT_FIGURE2 Spatial displacement, waveform shape and spectral content at drive setting 35.
    if ~isfolder(out),mkdir(out);end
    cycleCount=2;R=figure2_inputs(rawDir,calibrationFile);
    fig=figure('Visible','off','Color','w','Units','centimeters', ...
        'Position',[2 2 18.3 15.2],'Renderer','painters');
    set(fig,'DefaultAxesFontName','Arial','DefaultTextFontName','Arial', ...
        'DefaultAxesFontSize',7,'DefaultTextFontSize',7,'DefaultTextInterpreter','none', ...
        'DefaultLegendInterpreter','none');
    ink=[.16 .19 .21];muted=[.40 .43 .45];
    positionColors=[0 .447 .698;.835 .369 0;0 .55 .40;.60 .38 .66;.25 .27 .29];
    thdColor=[.80 .10 .10];
    thdLimits=[.3 60];
    thdTicks=[.5 2 10 50];
    cmap=original_viridis;
    positions=[2 1 1];
    [candidates,selection]=compare_bursts(R,positions);
    repeats=selection.Rep(selection.Selected).';
    candidateTHD=cellfun(@(q)q.THDPercent,candidates,'UniformOutput',false);
    values=vertcat(candidateTHD{:});
    values=values(isfinite(values) & values>0);
    thdLimits=[min(thdLimits(1),.85*min(values)) max(thdLimits(2),1.1*max(values))];
    x=[.075 .372 .669];w=.225;
    result=struct('Pot',35,'Sites',R.Sites,'DisplayedCycles',cycleCount,'Waveform',struct([]), ...
        'Spectrogram',struct([]),'THDDisplayLimits',thdLimits,'BurstSelection',selection);
    label(fig,[.014 .968 .035 .025],'a',10,true);
    label(fig,[.049 .966 .65 .025],'Spatial displacement',8,true);
    label(fig,[.014 .626 .035 .025],'b',10,true);
    label(fig,[.049 .624 .35 .025],'Waveform shape',8,true);
    label(fig,[.014 .332 .035 .025],'c',10,true);
    label(fig,[.049 .330 .30 .025],'Spectral content',8,true);
    for j=1:3
        f0=R.Frequencies(j);
        h=label(fig,[x(j) .929 w .025],sprintf('%d Hz',f0),8,true,'center');h.Color=[0 0 0];
        P=sortrows(R.Sites(R.Sites.FrequencyHz==f0,:),'Position');
        ax=axes(fig,'Position',[x(j) .674 w .224]);
        plot_surface(ax,P.DisplacementUm,cmap);
        cb=colorbar(ax,'eastoutside');cb.Units='normalized';
        cb.Position=[x(j)+w+.009 .722 .007 .118];
        cb.FontName='Arial';cb.FontSize=6;cb.Color=muted;cb.LineWidth=.5;cb.TickDirection='out';
        cb.Ticks=[min(P.DisplacementUm) max(P.DisplacementUm)];
        cb.TickLabels=cellstr(compose('%.1f',cb.Ticks));
        ax.Position=[x(j) .674 w .224];
    end
    for p=1:5
        a=.912;
        legendY=.5355-(p-1)*.027;
        if p==5
            for offset=[0 .012]
                annotation(fig,'line',a+offset+[0 .006],[legendY legendY], ...
                    'Color',positionColors(p,:),'LineWidth',1.5);
            end
        else
            annotation(fig,'line',[a a+.018],[legendY legendY], ...
                'Color',positionColors(p,:),'LineWidth',1.5);
        end
        label(fig,[a+.023 legendY-.0125 .024 .025],sprintf('P%d',p),6.8,false);
    end
    for j=1:3
        h=label(fig,[x(j) .566 w .025],sprintf('%d Hz',R.Frequencies(j)),8,true,'center');
        h.Color=[0 0 0];h.Tag=sprintf('Figure2FrequencyB%d',j);
        ax=axes(fig,'Position',[x(j) .405 w .153]);hold(ax,'on');style(ax);
        ax.SortMethod='childorder';
        yline(ax,0,'-','Color',[.9 .91 .92],'LineWidth',.4);
        bins=choose_bins(R,j);phase=((1:bins)'-.5)/bins;
        period=1000/R.Frequencies(j);
        waveformScale=period;
        if cycleCount<=2,waveformScale=1;end
        drawOrder=5:-1:1;
        for p=drawOrder
            values=nan(bins,5);counts=zeros(bins,5);
            for rep=1:5
                W=R.WaveBursts{p,j,rep};idx=min(bins,floor(W.Phase*bins)+1);
                values(:,rep)=accumarray(idx,W.Normalized,[bins 1],@mean,NaN);
                counts(:,rep)=accumarray(idx,1,[bins 1]);
            end
            y=mean(values,2,'omitnan');
            repeatedPhase=phase+(0:cycleCount-1);
            pp=[phase(end)-1;repeatedPhase(:);phase(1)+cycleCount];
            yy=[y(end);repmat(y,cycleCount,1);y(1)];
            plot(ax,pp*waveformScale,yy,'Color',positionColors(p,:), ...
                'LineWidth',.85,'LineStyle',ternary(p==5,'--','-'), ...
                'Tag',sprintf('Position%d',p));
            result.Waveform(p,j).Position=p;result.Waveform(p,j).FrequencyHz=R.Frequencies(j);
            result.Waveform(p,j).Phase=phase;result.Waveform(p,j).Mean=y;
            result.Waveform(p,j).BurstBinMeans=values;result.Waveform(p,j).BinSampleCounts=counts;
        end
        result.PhaseBins(j)=bins;
        xlim(ax,[0 cycleCount*waveformScale]);ylim(ax,[-1.5 1.5]);
        ticks=[0 .5 1]*cycleCount*waveformScale;
        xticks(ax,ticks);xticklabels(ax,cellstr(compose('%.3g',ticks)));
        yticks(ax,[-1 0 1]);
        if cycleCount<=2
            xlabel(ax,'Phase (cycles)','FontSize',7);
        else
            xlabel(ax,'ms','FontSize',7);
        end
        if j==1
            ylabel(ax,'Norm. Acc._{z}','Interpreter','tex','FontName','Arial','FontSize',7);
        else
            yticklabels(ax,{});
        end
    end
    spectralAxes=gobjects(1,3);
    spectralBottom=.115;
    spectralHeight=.164;
    for j=1:3
        h=label(fig,[x(j) .303 w .025],sprintf('%d Hz',R.Frequencies(j)),8,true,'center');
        h.Color=[0 0 0];h.Tag=sprintf('Figure2FrequencyC%d',j);
        E=R.PositionExamples{positions(j),j,repeats(j)};
        Q=candidates{j,repeats(j)};
        if j==1,result.Spectrogram=Q;else,result.Spectrogram(j)=Q;end
        ax=axes(fig,'Position',[x(j) spectralBottom w spectralHeight]);spectralAxes(j)=ax;style(ax);
        yyaxis(ax,'left');
        im=imagesc(ax,Q.TimeMs,Q.FrequencyHz,Q.RelativePowerDb);
        im.AlphaData=double(isfinite(Q.RelativePowerDb));
        set(ax,'YDir','normal','Color',[.94 .94 .94]);
        colormap(ax,cmap);clim(ax,[-60 0]);
        xlim(ax,[-100 1100]);ylim(ax,[0 4.5*Q.CarrierHz]);
        xticks(ax,[0 500 1000]);yticks(ax,(1:4)*Q.CarrierHz);
        yticklabels(ax,cellstr(compose('%.0f',(1:4)*R.Frequencies(j))));
        ax.YColor=ink;if j==1,ylabel(ax,'Hz','FontSize',7);end
        xlabel(ax,'ms','FontSize',7);
        yyaxis(ax,'right');hold(ax,'on');
        plot(ax,Q.TimeMs,Q.THDPercent,'-','Color',thdColor,'LineWidth',.85);
        ax.YAxis(2).Scale='log';
        ylim(ax,thdLimits);
        yticks(ax,thdTicks);
        ax.YAxis(2).MinorTick='off';
        ax.YColor=thdColor;
        if j==3
            ylabel(ax,'THD (%)','FontName','Arial','FontSize',7,'Color',thdColor);
        end
        yyaxis(ax,'left');
        ttl=axes(fig,'Position',[x(j) spectralBottom+spectralHeight+.011 w .010]);hold(ttl,'on');axis(ttl,'off');
        off=E.OffsetSeconds*1000;
        plot(ttl,[-100 0 0 off off 1100],[0 0 1 1 0 0],'-','LineWidth',.65,'Color',muted);
        xlim(ttl,[-100 1100]);ylim(ttl,[-.2 1.4]);
        text(ttl,1100,1.1,'TTL','HorizontalAlignment','right','VerticalAlignment','bottom', ...
            'FontName','Arial','FontSize',6,'Color',muted);
    end
    cb=colorbar(spectralAxes(3),'southoutside');cb.Units='normalized';
    spectralCentre=(x(1)+x(3)+w)/2;
    cb.Position=[spectralCentre-.150 .050 .300 .008];cb.FontName='Arial';cb.FontSize=6;cb.Color=muted;
    cb.Ticks=[-60 -30 0];cb.TickDirection='out';cb.LineWidth=.5;
    cb.Label.String='';
    label(fig,[spectralCentre-.200 .006 .400 .019],'dB re fundamental',6.5,false,'center');
    spectralAxes(3).Position=[x(3) spectralBottom w spectralHeight];
    result.Layout=figure2_compact_layout(fig);
    drawnow;
    exportgraphics(fig,fullfile(out,'Figure2.png'),'Resolution',300);
    close(fig);
end
function plot_surface(ax,z,cmap)
    hold(ax,'on');style(ax);
    halfY=39/29;
    wallX=1+4/14.5;
    wallY=halfY+4/14.5;
    xy=[1 0;0 -halfY;-1 0;0 halfY;0 0];
    step=linspace(0,1,61);
    x=[-fliplr(step(2:end)) step];
    y=halfY*x;
    surfaceFaces=[1 4 5;4 3 5;3 2 5;2 1 5];

    ax.SortMethod='childorder';
    floorX=[1 -1 -1 1 1];
    floorY=[1 1 -1 -1 1]*halfY;
    plot3(ax,floorX,floorY,zeros(size(floorX)),'-','Color',[.55 .55 .55],'LineWidth',.60);
    patch(ax,'XData',xy(1:4,1),'YData',xy(1:4,2), ...
        'ZData',zeros(4,1),'FaceColor',[.92 .92 .92],'EdgeColor',[.48 .48 .48],'LineWidth',.50);

    xProfiles=projection_profiles(x,z(3),z(1),z([2 4 5]));
    yProfiles=projection_profiles(y/halfY,z(2),z(4),z([1 3 5]));
    loX=min(xProfiles,[],1);hiX=max(xProfiles,[],1);
    loY=min(yProfiles,[],1);hiY=max(yProfiles,[],1);
    surf(ax,[x;x],wallY*ones(2,numel(x)),[hiX;loX], ...
        'EdgeColor','none','FaceColor','interp','FaceLighting','none');
    surf(ax,wallX*ones(2,numel(y)),[y;y],[hiY;loY], ...
        'EdgeColor','none','FaceColor','interp','FaceLighting','none');
    trisurf(surfaceFaces,xy(:,1),xy(:,2),z,z,'Parent',ax, ...
        'EdgeColor','none','FaceColor','interp','FaceLighting','none');

    floorMarkerZ=0;
    plot3(ax,xy(1:4,1),xy(1:4,2),repmat(floorMarkerZ,4,1),'o', ...
        'MarkerSize',2.5,'MarkerFaceColor','w','MarkerEdgeColor',[.30 .32 .34],'LineWidth',.55);
    plot3(ax,0,0,floorMarkerZ,'d','MarkerSize',3.5,'MarkerFaceColor','w', ...
        'MarkerEdgeColor',[.23 .24 .25],'LineWidth',.65);

    top=1.15*max(z);
    xlim(ax,[-wallX wallX]);ylim(ax,[-wallY wallY]);zlim(ax,[0 top]);
    set(ax,'XTick',[],'YTick',[],'ZTick',[0 top/2 top], ...
        'ZTickLabel',cellstr(compose('%.1f',[0 top/2 top])),'FontSize',6.2);
    zlabel(ax,[char(181) 'm'],'FontName','Arial','FontSize',7,'Rotation',90);
    figure2_set_surface_view(ax);
    colormap(ax,cmap);clim(ax,[min(z) max(z)]);
    ax.Box='on';ax.BoxStyle='back';ax.Color='w';
    ax.XColor=[.64 .65 .66];ax.YColor=[.64 .65 .66];
    ax.ZColor=[.28 .30 .32];ax.LineWidth=.5;
end
function profiles=projection_profiles(u,negativeEnd,positiveEnd,midValues)
    % Each slice reaches its extrema on the outer edges or the central ridge.
    tips=negativeEnd*max(-u,0)+positiveEnd*max(u,0);
    profiles=midValues(:)*(1-abs(u))+tips;
end
function cmap=original_viridis
    anchors=[.267004 .004874 .329415;
        .282623 .140926 .457517;
        .253935 .265254 .529983;
        .206756 .371758 .553117;
        .163625 .471133 .558148;
        .127568 .566949 .550556;
        .134692 .658636 .517649;
        .477504 .821444 .318195;
        .993248 .906157 .143936];
    cmap=interp1(linspace(0,1,size(anchors,1)),anchors,linspace(0,1,256));
end
function [examples,summary]=compare_bursts(R,positions)
    examples=cell(3,5);
    rows=cell(3,5);
    for j=1:3
        hz=R.Frequencies(j);
        position=positions(j);
        for rep=1:5
            E=R.PositionExamples{position,j,rep};
            row=R.Bursts(R.Bursts.Position==position & R.Bursts.FrequencyHz==hz & R.Bursts.Rep==rep,:);
            Q=figure2_time_frequency(E,row.CarrierHz);
            examples{j,rep}=Q;

            % Exclude drive transitions and harmonic bands from the streak score.
            body=Q.TimeMs>=100 & Q.TimeMs<=850;
            ratio=Q.FrequencyHz/Q.CarrierHz;
            offTone=ratio>=.6 & abs(ratio-round(ratio))*Q.CarrierHz>=18;
            bandMedian=median(Q.RelativePowerDb(offTone,body),1,'omitnan');
            excursion=prctile(bandMedian,98)-median(bandMedian,'omitnan');
            during=E.RecordedTime>=0 & E.RecordedTime<E.OffsetSeconds;
            missing=sum(max(round(diff(E.RecordedTime(during))*E.Fs)-1,0));
            rows{j,rep}=struct('FrequencyHz',hz,'Position',position,'Rep',rep, ...
                'LateTHD',Q.LateTHDPercent,'FundamentalG',Q.SteadyFundamentalG, ...
                'ValidFraction',mean(Q.Valid),'MissingDuringBurst',missing, ...
                'TTLDurationMs',1000*E.OffsetSeconds, ...
                'BroadbandExcursionDb',excursion, ...
                'Representative',false,'Selected',false);
        end
        group=struct2table([rows{j,:}]);
        medianTHD=median(group.LateTHD);
        medianFundamental=median(group.FundamentalG);
        representative=abs(group.LateTHD-medianTHD)<=max(.25,.2*medianTHD) & ...
            abs(group.FundamentalG-medianFundamental)<=.10*medianFundamental;
        for rep=1:5
            rows{j,rep}.Representative=representative(rep);
        end
        eligible=find(representative & group.ValidFraction==1 & ...
            abs(group.TTLDurationMs-1000)<=2);
        [~,order]=sortrows([group.MissingDuringBurst(eligible), ...
            group.BroadbandExcursionDb(eligible),group.Rep(eligible)]);
        selected=eligible(order(1));
        rows{j,selected}.Selected=true;
    end
    orderedRows=rows.';
    summary=struct2table([orderedRows{:}]);
end
function bins=choose_bins(R,j)
    for bins=[32 16]
        supported=true;
        for p=1:5
            presence=false(bins,5);
            for rep=1:5
                W=R.WaveBursts{p,j,rep};idx=min(bins,floor(W.Phase*bins)+1);
                presence(:,rep)=accumarray(idx,1,[bins 1])>0;
            end
            supported=supported && all(sum(presence,2)>=3);
        end
        if supported,return;end
    end
    error('Insufficient phase-bin support.');
end
function style(ax)
    set(ax,'FontName','Arial','FontSize',7,'Box','off','TickDir','out','Color','w', ...
        'LineWidth',.6,'TickLength',[.014 .014],'XColor',[.22 .25 .27],'YColor',[.22 .25 .27]);
end
function h=label(fig,pos,str,sz,bold,align)
    if nargin<6,align='left';end
    weight='normal';if bold,weight='bold';end
    h=annotation(fig,'textbox',pos,'String',str,'FontName','Arial','FontSize',sz, ...
        'FontWeight',weight,'EdgeColor','none','Interpreter','none','Margin',0, ...
        'VerticalAlignment','middle','HorizontalAlignment',align,'Color',[.16 .19 .21]);
end
function s=ternary(q,a,b)
    if q,s=a;else,s=b;end
end
