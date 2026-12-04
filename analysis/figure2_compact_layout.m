function layout=figure2_compact_layout(fig)
%FIGURE2_COMPACT_LAYOUT Use common physical gaps around the visible graphics.
    width=18.3;
    columns=[.075 .372 .669]*width;
    plotWidth=.225*width;
    rowGap=.45;
    frequencyGap=.30; % Visible graphic top to frequency-label centre (cm).
    headingGap=.55;   % Frequency-label centre to section-heading centre (cm).
    palette=[0 .447 .698;.835 .369 0;0 .55 .40;.60 .38 .66;.25 .27 .29];
    axesList=findall(fig,'Type','axes');
    maps=gobjects(0);waves=gobjects(0);spectra=gobjects(0);ttl=gobjects(0);
    for ax=axesList(:).'
        ax.Units='centimeters';
        if abs(ax.View(2)-90)>1,maps(end+1)=ax;
        elseif string(ax.XLabel.String)=="Phase (cycles)",waves(end+1)=ax;
        elseif string(ax.XLabel.String)=="ms",spectra(end+1)=ax;
        elseif strcmp(ax.Visible,'off'),ttl(end+1)=ax;
        end
    end
    maps=left_to_right(maps);waves=left_to_right(waves);
    spectra=left_to_right(spectra);ttl=left_to_right(ttl);
    boxes=findall(fig,'-property','String');
    frequencyLabels=gobjects(3,3);headers=gobjects(3,2);keyLabels=gobjects(5,1);
    scaleLabel=gobjects(0);
    for object=boxes(:).'
        if ~isa(object,'matlab.graphics.shape.TextBox'),continue;end
        object.Units='centimeters';
        value=string(object.String);
        if ~isscalar(value),continue;end
        index=find(value==["64 Hz" "128 Hz" "250 Hz"]);
        if ~isempty(index)
            row=1;
            if startsWith(object.Tag,'Figure2FrequencyB'),row=2;
            elseif startsWith(object.Tag,'Figure2FrequencyC'),row=3;end
            frequencyLabels(row,index)=object;
        elseif value=="dB re fundamental",scaleLabel=object;
        else
            p=regexp(value,'^P([1-5])$','tokens','once');
            if ~isempty(p),keyLabels(str2double(p{1}))=object;continue;end
            index=find(value==["a" "b" "c"]);
            if ~isempty(index),headers(index,1)=object;continue;end
            index=find(value==["Spatial displacement" "Waveform shape" "Spectral content"]);
            if ~isempty(index),headers(index,2)=object;end
        end
    end
    bars=findall(fig,'Type','colorbar');
    for bar=bars(:).',bar.Units='centimeters';end
    shared=bars(arrayfun(@(bar)bar.Position(2)<2,bars));
    local=left_to_right(bars(arrayfun(@(bar)bar.Position(2)>2,bars)));
    fig.Units='centimeters';
    size=fig.Position;size(3:4)=[width 14];fig.Position=size;

    centre=(columns(1)+columns(3)+plotWidth)/2;
    shared.Position=[centre-.15*width .76 .30*width .12];
    figure2_scale_label(fig);
    for j=1:3
        spectra(j).Position=[columns(j) 1.75 plotWidth 2.20];
        ttl(j).Position=[columns(j) 4.10 plotWidth .14];
        waves(j).Position=[columns(j) 6.5 plotWidth 2.20];
        maps(j).Position=[columns(j) 10 plotWidth 3.40];
    end
    drawnow;
    cTop=4.24;
    for ax=ttl(:).'
        textObjects=findall(ax,'Type','text');
        for object=textObjects(:).'
            if ~isequal(string(object.String),"TTL"),continue;end
            units=object.Units;object.Units='centimeters';extent=object.Extent;
            cTop=max(cTop,ax.Position(2)+extent(2)+extent(4));
            object.Units=units;
        end
    end
    frequencyCentres=zeros(1,3);headingCentres=zeros(1,3);
    frequencyCentres(3)=cTop+frequencyGap;
    headingCentres(3)=frequencyCentres(3)+headingGap;

    inset=max(arrayfun(@(ax)ax.TightInset(2),waves));
    bBottom=headingCentres(3)+.17+rowGap+inset;
    for ax=waves(:).',p=ax.Position;p(2)=bBottom;ax.Position=p;end
    bTop=bBottom+2.20;
    frequencyCentres(2)=bTop+frequencyGap;
    headingCentres(2)=frequencyCentres(2)+headingGap;
    aBottom=headingCentres(2)+.17+rowGap;
    drawnow;
    mapBounds=zeros(3,4);
    for j=1:3
        bounds=projected_box_bounds(maps(j));
        p=maps(j).Position;p(2)=p(2)+aBottom-bounds(2);maps(j).Position=p;
        mapBounds(j,:)=bounds+[0 aBottom-bounds(2) 0 aBottom-bounds(2)];
        savedPosition=maps(j).Position;
        local(j).Position=[columns(j)+plotWidth+.17 mean(mapBounds(j,[2 4]))-.825 .128 1.65];
        maps(j).Position=savedPosition;
    end
    frequencyCentres(1)=max(mapBounds(:,4))+frequencyGap;
    headingCentres(1)=frequencyCentres(1)+headingGap;
    for row=1:3
        headers(row,1).Position=[.014*width headingCentres(row)-.18 .035*width .40];
        headers(row,2).Position=[.049*width headingCentres(row)-.17 .70*width .34];
        for col=1:3
            frequencyLabels(row,col).Position=[columns(col) frequencyCentres(row)-.17 plotWidth .34];
        end
    end

    keyLines=repmat({gobjects(0)},5,1);
    shapes=findall(fig);
    for object=shapes(:).'
        if ~isa(object,'matlab.graphics.shape.Line'),continue;end
        [distance,p]=min(vecnorm(palette-object.Color,2,2));
        if distance<1e-8,object.Units='centimeters';keyLines{p}(end+1)=object;end
    end
    for p=1:5
        y=bBottom+1.10+.80-(p-1)*.40;
        a=.912*width;
        for object=keyLines{p}(:).'
            object.Y=[y y];object.LineWidth=1.5;object.LineStyle='-';
        end
        if p==5
            keyLines{p}(1).X=a+[0 .006]*width;
            keyLines{p}(2).X=a+[.012 .018]*width;
        else
            keyLines{p}.X=a+[0 .018]*width;
        end
        keyLabels(p).Position=[a+.023*width y-.16 .024*width .32];
    end
    size=fig.Position;size(4)=headingCentres(1)+.35;fig.Position=size;
    drawnow;
    layout=struct('FigureSizeCm',size(3:4),'ColumnLeftCm',columns, ...
        'ColumnWidthCm',plotWidth,'RowGapCm',rowGap, ...
        'FrequencyTitleCentreGapCm',frequencyGap,'SectionHeadingCentreGapCm',headingGap, ...
        'FrequencyTitleCentresCm',frequencyCentres,'HeadingCentresCm',headingCentres, ...
        'MapFrameBoundsCm',mapBounds,'WaveformBottomCm',bBottom,'SpectralGraphicTopCm',cTop);
    for ax=axesList(:).',ax.Units='normalized';end
    for bar=bars(:).',bar.Units='normalized';end
    for object=boxes(:).'
        if isa(object,'matlab.graphics.shape.TextBox'),object.Units='normalized';end
    end
    for p=1:5
        for object=keyLines{p}(:).',object.Units='normalized';end
    end
end

function objects=left_to_right(objects)
    [~,order]=sort(arrayfun(@(object)object.Position(1),objects));objects=objects(order);
end

function bounds=projected_box_bounds(ax)
    [x,y,z]=ndgrid(ax.XLim,ax.YLim,ax.ZLim);
    aspect=ax.DataAspectRatio;
    points=[x(:) y(:) z(:)]./aspect;
    camera=ax.CameraPosition./aspect;target=ax.CameraTarget./aspect;
    forward=target-camera;distance=norm(forward);forward=forward/distance;
    right=cross(forward,ax.CameraUpVector./aspect);right=right/norm(right);
    up=cross(right,forward);
    delta=points-target;
    fieldHeight=2*distance*tand(ax.CameraViewAngle/2);
    p=ax.Position;
    px=p(1)+p(3)/2+(delta*right.')*p(3)/fieldHeight;
    py=p(2)+p(4)/2+(delta*up.')*p(3)/fieldHeight;
    bounds=[min(px) min(py) max(px) max(py)];
end
