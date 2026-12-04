function plot_figure3(rawDir,calibrationFile,trainFile,liveFile,out)
%PLOT_FIGURE3 Figure 3: temporal response, burst separation and platform motion at 250 Hz.
    if ~isfolder(out),mkdir(out);end
    C=load(calibrationFile,'bursts','settling','cfg'); F=load(trainFile,'F'); F=F.F; L=load(liveFile);
    ink=[.16 .19 .21]; muted=[.40 .43 .45]; accent=[.85 .37 .05]; shade=[.99 .86 .68];
    gray=[.5 .53 .55]; blue=[0 .447 .698]; band=[.80 .88 .95];
    drives=[3 18 35]; driveColors=[.835 .369 0;.60 .38 .66;0 .447 .698];
    fig=figure('Visible','off','Color','w','Units','centimeters','Position',[2 2 18.3 19.3]);
    try, fig.Theme='light'; catch, end
    set(fig,'DefaultAxesFontName','Arial','DefaultTextFontName','Arial','DefaultAxesFontSize',7, ...
        'DefaultTextFontSize',7,'DefaultTextColor',ink);

    % a. Single-burst calibration
    pos=3; drive=35; rep=4;
    D=read_accelerometer(fullfile(rawDir,sprintf('Pos%d_Accelerometers.bin',pos)));
    [~,pulses]=segment_protocol(D);
    k=((find(C.cfg.Pots==drive)-1)*3+2)*5+rep;
    b=C.bursts(C.bursts.Position==pos & C.bursts.Pot==drive & C.bursts.FrequencyHz==250 & C.bursts.Rep==rep,:);
    st=C.settling(C.settling.Position==pos & C.settling.Pot==drive & C.settling.Rep==rep,:);
    origin=D.t(pulses.OnIdx(k)); u=D.t>=origin-.2 & D.t<=origin+1.5;
    t=(D.t(u)-origin)*1000; z=D.z(u); ttl=D.ttl(u);
    z=(z-mean(z(t>=-80 & t<-5 & ~ttl)))/b.FundamentalCounts; off=b.OffsetMs;
    heading(fig,.35,18.95,'a','1 s calibration');
    ax=axes(fig,'Units','centimeters','Position',[1.55 16.15 16.35 2.35]); style(ax); hold(ax,'on');
    trace(ax,t,z,ink,.3);
    draw_ttl(ax,0,off,[-100 1250],1.38,1.70,muted); text(ax,1240,1.55,'TTL','HorizontalAlignment','right','VerticalAlignment','bottom');
    set(ax,'XLim',[-100 1250],'YLim',[-1.2 1.9],'YTick',[-1 0 1],'XTick',0:250:1000);
    xlabel(ax,'(ms)'); ylabel(ax,'Norm. Acc._z','Interpreter','tex');
    ax=inset(fig,[1.55 12.35 4.2 2.15],'Recorded mech. delay'); hold(ax,'on');
    set(ax,'XLim',[-4 12],'YLim',[-.5 .8]);
    d=b.DelayMs; patch(ax,[0 d d 0],[-.45 -.45 .42 .42],shade,'EdgeColor','none');
    xline(ax,0,':','Color',muted,'LineWidth',.6); plot(ax,[d d],[-.45 .42],'-','Color',accent,'LineWidth',.9);
    trace(ax,t,z,ink,.7); draw_ttl(ax,0,Inf,[-4 12],.55,.70,ink);
    bracket(ax,0,d,.48,'\Deltat',accent); text(ax,-3.8,.66,'TTL','VerticalAlignment','bottom');
    set(ax,'XLim',[-4 12],'YLim',[-.5 .8],'YTick',[-.4 0 .4],'XTick',[-4 0 4 8 12]); xlabel(ax,'(ms)'); ylabel(ax,'Norm. Acc._z','Interpreter','tex');
    t10=b.Rise10Ms; t90=t10+b.Rise10_90Ms;
    ax=inset(fig,[7.55 12.35 4.6 2.15],'Rise time'); hold(ax,'on');
    set(ax,'XLim',[-8 70],'YLim',[-1.15 2.25]);
    patch(ax,[t10 t90 t90 t10],[-1.08 -1.08 1.15 1.15],shade,'EdgeColor','none');
    xline(ax,0,':','Color',muted,'LineWidth',.6); plot(ax,[t10 t10],[-1.08 1.15],'-',[t90 t90],[-1.08 1.15],'-','Color',accent,'LineWidth',.9);
    trace(ax,t,z,ink,.6); draw_ttl(ax,0,Inf,[-8 70],1.72,1.98,ink);
    bracket(ax,t10,t90,1.30,'t_r',accent); text(ax,69,2.0,'TTL','HorizontalAlignment','right','VerticalAlignment','bottom');
    set(ax,'XLim',[-8 70],'YLim',[-1.15 2.25],'YTick',[-1 0 1],'XTick',[0 30 60]); xlabel(ax,'(ms)'); ylabel(ax,'Norm. Acc._z','Interpreter','tex');
    ts=st.SettlingRecordedMs; ta=t-off;
    ax=inset(fig,[13.45 12.35 4.45 2.15],'Settling time'); hold(ax,'on');
    set(ax,'XLim',[-20 160],'YLim',[-1.15 2.25]);
    patch(ax,[-20 160 160 -20],[-.05 -.05 .05 .05],band,'EdgeColor','none');
    patch(ax,[0 ts ts 0],[-1.08 -1.08 1.15 1.15],shade,'EdgeColor','none','FaceAlpha',.85);
    plot(ax,[ts ts],[-1.08 1.15],'--','Color',accent,'LineWidth',.9);
    trace(ax,ta,z,ink,.6); draw_ttl(ax,-Inf,0,[-20 160],1.72,1.98,ink);
    bracket(ax,0,ts,1.30,'t_s',accent); text(ax,158,.08,[char(177) '5%'],'HorizontalAlignment','right','VerticalAlignment','bottom');
    text(ax,158,2.0,'TTL','HorizontalAlignment','right','VerticalAlignment','bottom');
    set(ax,'XLim',[-20 160],'YLim',[-1.15 2.25],'YTick',[-1 0 1],'XTick',[0 50 100 150]); xlabel(ax,'(ms)'); ylabel(ax,'Norm. Acc._z','Interpreter','tex');

    % b. Example trains
    Tr=F.Traces; gaps=[27.5 33.35 66.67 167];
    heading(fig,.35,10.95,'b','Burst trains');
    rowsY=[9.40 8.05 6.70 5.35]; shownRep=[3 4 3 3];
    for gi=1:4
        T=Tr([Tr.Position]==1 & [Tr.Pot]==35 & [Tr.GapMs]==gaps(gi) & [Tr.Rep]==shownRep(gi));
        x=T.TimeMs-T.OnMs(4); y=T.SignalCounts/T.PeakCounts; keep=x>=-20 & x<=750;
        ax=axes(fig,'Units','centimeters','Position',[1.55 rowsY(gi) 5.7 1.05]); style(ax); hold(ax,'on');
        trace(ax,x(keep),y(keep),ink,.3);
        draw_ttl(ax,T.OnMs(4:6)-T.OnMs(4),T.OffMs(4:6)-T.OnMs(4),[-20 750],1.45,1.85,ink);
        set(ax,'XLim',[-20 750],'YLim',[-1.3 2.0],'YTick',[-1 0 1]);
        text(ax,-10,2.05,sprintf('%s ms gap',strip_zero(gaps(gi))),'VerticalAlignment','bottom','FontSize',7);
        if gi<4, set(ax,'XTick',[],'XColor','none'); else, set(ax,'XTick',0:250:750); xlabel(ax,'(ms)'); end
        if gi==2, ylabel(ax,'Norm. Acc._z','Interpreter','tex'); ax.YLabel.Position(2)=-1.75; end
    end

    % c. Residual motion
    heading(fig,7.7,10.95,'c','Residual ratio');
    Ti=F.Trials;
    ax=axes(fig,'Units','centimeters','Position',[8.4 5.35 9.7 4.0]); style(ax); hold(ax,'on');
    set(ax,'YScale','log','XLim',[.5 4.5],'YLim',[.5 70],'YTick',[1 5 10 50],'YTickLabel',{'1','5','10','50'}, ...
        'XTick',1:4,'XTickLabel',{'27.5','33.35','66.67','167'},'YMinorTick','off');
    plot(ax,[.5 4.5],[5 5],'--','Color',[.53 .57 .59],'LineWidth',.9);
    text(ax,4.46,5.6,'5%','HorizontalAlignment','right','VerticalAlignment','bottom','Color',[.40 .43 .45]);
    circle=4.0; diamond=4.0;
    slot=1.02*circle/72*2.54/(ax.Position(3)/diff(ax.XLim)); pitch=5*slot;
    for gi=1:4
        for di=1:3
            v=nan(5,1);
            for p=1:5
                use=Ti.Position==p & Ti.Pot==drives(di) & Ti.GapMs==gaps(gi) & Ti.Valid;
                v(p)=100*mean(Ti.R(use));
            end
            x=gi+(di-2)*pitch+((1:5)-3)*slot;
            plot(ax,x(1:4),v(1:4),'o','MarkerSize',circle,'MarkerFaceColor',driveColors(di,:),'MarkerEdgeColor','w','LineWidth',.3);
            plot(ax,x(5),v(5),'diamond','MarkerSize',diamond,'MarkerFaceColor',driveColors(di,:),'MarkerEdgeColor','w','LineWidth',.3);
        end
    end
    xlabel(ax,'Interburst gap (ms)'); ylabel(ax,'Residual ratio (%)');
    key=axes(fig,'Units','centimeters','Position',[9.9 9.65 5.8 .75],'XLim',[0 5.8],'YLim',[0 .75]); axis(key,'off'); hold(key,'on');
    text(key,0,.6,'Drive setting','VerticalAlignment','middle');
    for di=1:3
        x0=1.75+(di-1)*1.05;
        plot(key,x0,.6,'o','MarkerSize',circle,'MarkerFaceColor',driveColors(di,:),'MarkerEdgeColor','w','LineWidth',.3);
        text(key,x0+.15,.6,sprintf('%d',drives(di)),'VerticalAlignment','middle');
    end
    plot(key,1.0,.17,'o','MarkerSize',circle,'MarkerFaceColor',ink,'MarkerEdgeColor','w','LineWidth',.3);
    text(key,1.15,.17,['P1' char(8211) 'P4'],'VerticalAlignment','middle');
    plot(key,2.8,.17,'diamond','MarkerSize',diamond,'MarkerFaceColor',ink,'MarkerEdgeColor','w','LineWidth',.3);
    text(key,2.95,.17,'P5','VerticalAlignment','middle');

    % d. Awake-rat validation
    live=L.live; use=live.DriveSetting==35; blocks=unique(live.Block);
    r=nan(numel(blocks),numel(L.grid)); thd=nan(numel(blocks),1); waveByBlock=nan(16,numel(blocks));
    for bi=1:numel(blocks)
        rows=use & live.Block==blocks(bi);
        r(bi,:)=mean(L.raw(rows,:),1,'omitnan');
        thd(bi)=mean(live.THDPercent(rows & live.ValidHarmonics));
        idx=find(rows & live.ValidHarmonics);
        waveByBlock(:,bi)=mean(cell2mat(cellfun(@phase_bin_cycle,reshape(L.waves(idx),1,[]),'UniformOutput',false)),2,'omitnan');
    end
    curve=mean(r,1); sd=std(r,0,1);
    cad=L.calibration.DriveSetting==35 & L.calibration.ValidHarmonics;
    cadWave=mean(cell2mat(cellfun(@phase_bin_cycle,reshape(L.calWaves(cad),1,[]),'UniformOutput',false)),2,'omitnan');
    cadTHD=L.calibration.THDPercent(cad);
    heading(fig,.35,4.20,'d','Live-rat validation at P1');
    titleY=3.50;
    titles={1.55,4.3,'Post-burst recovery';7.35,4.25,'Waveform shape';13.45,4.45,'Harmonic distortion'};
    for k=1:3
        annotation(fig,'textbox','Units','centimeters','Position',[titles{k,1} titleY titles{k,2} .3],'String',titles{k,3}, ...
            'EdgeColor','none','HorizontalAlignment','center','VerticalAlignment','middle','FontName','Arial','FontSize',7.5,'Color',ink,'Margin',0);
    end
    key=axes(fig,'Units','centimeters','Position',[10.75 2.72 2.6 .62],'XLim',[0 2.6],'YLim',[0 .62]); axis(key,'off'); hold(key,'on');
    rowsKey={.47,gray,'Cadaver calibration';.15,blue,'Live rat'};
    for k=1:2
        yk=rowsKey{k,1}; ck=rowsKey{k,2};
        plot(key,[0 .42],[yk yk],'-','Color',ck,'LineWidth',1.3);
        text(key,.52,yk,rowsKey{k,3},'VerticalAlignment','middle');
    end
    candidates=find(use); err=sum((log10(L.raw(candidates,:))-log10(curve)).^2,2,'omitnan');
    [~,best]=min(err); ex=L.traces{candidates(best)};
    tx=axes(fig,'Units','centimeters','Position',[1.55 2.80 4.3 .55]); hold(tx,'on'); axis(tx,'off');
    xo=ex.TimeFromOffsetMs+100; sh=xo>=-10 & xo<=900;
    trace(tx,xo(sh),ex.Normalized(sh),ink,.3);
    draw_ttl(tx,0,100,[-10 900],1.4,1.8,ink); set(tx,'XLim',[-10 900],'YLim',[-1.1 1.9]);
    text(tx,895,1.85,'TTL','HorizontalAlignment','right','VerticalAlignment','bottom');
    text(tx,895,-.05,'Norm. Acc._z','Interpreter','tex','HorizontalAlignment','right','VerticalAlignment','top','Color',muted,'FontSize',6.5);
    ax=axes(fig,'Units','centimeters','Position',[1.55 .85 4.3 1.9]); style(ax); hold(ax,'on'); ax.YScale='log';
    xg=L.grid+100;
    patch(ax,[xg fliplr(xg)],[curve+sd fliplr(max(curve-sd,.1))],blue,'FaceAlpha',.17,'EdgeColor','none');
    for x=[333.5 667], xline(ax,x,':','Color',[.51 .54 .56],'LineWidth',.65); end
    yline(ax,5,'--','Color',[.93 .55 .25],'LineWidth',.8);
    plot(ax,xg,curve,'-','Color',blue,'LineWidth',.95);
    text(ax,895,5.8,'5%','HorizontalAlignment','right','VerticalAlignment','bottom','Color',[.88 .45 .15]);
    set(ax,'XLim',[-10 900],'YLim',[.1 100],'YTick',[.1 1 10 100],'YTickLabel',{'0.1','1','10','100'},'XTick',[0 100 333.5 667]);
    xlabel(ax,'From burst onset (ms)'); ylabel(ax,'Residual ratio (%)');
    phases=((1:16)'-.5)/16; xx=[phases(end)-1;phases;phases+1;phases(1)+2];
    ax=axes(fig,'Units','centimeters','Position',[7.35 .85 4.25 1.85]); style(ax); hold(ax,'on');
    plot(ax,xx,[cadWave(end);cadWave;cadWave;cadWave(1)],'-','Color',gray,'LineWidth',1.55);
    y=mean(waveByBlock,2,'omitnan'); plot(ax,xx,[y(end);y;y;y(1)],'-','Color',blue,'LineWidth',.9);
    set(ax,'XLim',[0 2],'YLim',[-1.25 1.25],'XTick',[0 1 2],'YTick',[-1 0 1]);
    xlabel(ax,'Phase (cycles)'); ylabel(ax,'Norm. Acc._z','Interpreter','tex');
    ax=axes(fig,'Units','centimeters','Position',[13.45 .85 4.45 1.85]); style(ax); hold(ax,'on');
    top=ceil(max([thd;cadTHD])*1.12/.25)*.25;
    set(ax,'XLim',[.4 2.6],'YLim',[0 top],'YTick',0:.5:top,'XTick',[1 2],'XTickLabel',{'Calibration','Live rat'});
    plot(ax,spread_points(ax,cadTHD,1,4.0),cadTHD,'o','MarkerSize',4.0,'MarkerFaceColor',gray,'MarkerEdgeColor','w','LineWidth',.3);
    plot(ax,spread_points(ax,sort(thd),2,4.0),sort(thd),'o','MarkerSize',4.0,'MarkerFaceColor',blue,'MarkerEdgeColor','w','LineWidth',.3);
    plot(ax,[.72 1.28],median(cadTHD)*[1 1],'-','Color',ink,'LineWidth',1.5);
    plot(ax,[1.65 2.35],median(thd)*[1 1],'-','Color',ink,'LineWidth',1.5);
    ylabel(ax,'THD (%)');

    exportgraphics(fig,fullfile(out,'Figure3.png'),'Resolution',300,'BackgroundColor','white');
    exportgraphics(fig,fullfile(out,'Figure3.pdf'),'ContentType','vector','BackgroundColor','white');
    close(fig);
end

function trace(ax,x,y,color,width)
    % Break the trace at timestamp gaps longer than 2 ms.
    x=x(:); y=y(:); cut=find(diff(x)>2);
    for k=flipud(cut)', x=[x(1:k);NaN;x(k+1:end)]; y=[y(1:k);NaN;y(k+1:end)]; end
    plot(ax,x,y,'-','Color',color,'LineWidth',width);
end

function style(ax)
    set(ax,'Units','centimeters','FontName','Arial','FontSize',7,'Box','off','TickDir','out','LineWidth',.6, ...
        'XColor',[.16 .19 .21],'YColor',[.16 .19 .21],'TickLength',[.012 .012],'Layer','top','Color','w');
end

function ax=inset(fig,position,titleText)
    ax=axes(fig,'Units','centimeters','Position',position); style(ax);
    title(ax,titleText,'FontWeight','normal','FontSize',7.5);
end

function heading(fig,x,y,letter,titleText)
    annotation(fig,'textbox','Units','centimeters','Position',[x y-.15 .5 .35],'String',letter,'FontWeight','bold', ...
        'FontSize',10,'EdgeColor','none','FontName','Arial','VerticalAlignment','middle','Margin',0);
    annotation(fig,'textbox','Units','centimeters','Position',[x+.85 y-.15 8 .35],'String',titleText,'FontWeight','bold', ...
        'FontSize',8,'EdgeColor','none','FontName','Arial','VerticalAlignment','middle','Margin',0,'Color',[.16 .19 .21]);
end

function draw_ttl(ax,on,off,limits,low,high,color)
    on=max(on,limits(1)-1); off=min(off,limits(2)+1);
    x=limits(1)-1; y=low;
    for k=1:numel(on)
        x=[x on(k) on(k) off(k) off(k)]; y=[y low high high low]; %#ok<AGROW>
    end
    x(end+1)=limits(2)+1; y(end+1)=low;
    plot(ax,x,y,'-','Color',color,'LineWidth',.7);
end

function bracket(ax,a,b,y,label,color)
    h=diff(ax.YLim)*.035;
    plot(ax,[a a b b],[y-h y y y-h],'-','Color',color,'LineWidth',.8);
    text(ax,(a+b)/2,y+h*.4,label,'Interpreter','tex','HorizontalAlignment','center','VerticalAlignment','bottom','Color',color);
end

function s=strip_zero(v)
    s=regexprep(sprintf('%.2f',v),'\.?0+$','');
end


function x=spread_points(ax,y,centre,markerSize)
    ax.Units='centimeters';
    sx=ax.Position(3)/diff(ax.XLim); sy=ax.Position(4)/diff(ax.YLim);
    sep=1.12*markerSize/72*2.54; placed=zeros(0,2); x=zeros(size(y));
    for k=1:numel(y)
        yy=y(k)*sy; neighbors=placed(abs(placed(:,2)-yy)<sep,:);
        dx=sqrt(sep^2-(neighbors(:,2)-yy).^2)+1e-8;
        candidates=[0;neighbors(:,1)-dx;neighbors(:,1)+dx];
        [~,order]=sortrows([abs(candidates) candidates],[1 2]);
        for j=order'
            xx=candidates(j);
            if all(hypot(placed(:,1)-xx,placed(:,2)-yy)>=sep-1e-9), break; end
        end
        placed(end+1,:)=[xx yy]; %#ok<AGROW>
        x(k)=centre+xx/sx;
    end
end

