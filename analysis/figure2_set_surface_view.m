function figure2_set_surface_view(ax,azimuth,elevation,projectionMargin)
%FIGURE2_SET_SURFACE_VIEW Separate schematic wall projections from the map.
    if nargin<2,azimuth=-42;end
    if nargin<3,elevation=23.5;end
    if nargin<4,projectionMargin=6.5;end
    halfY=39/29;
    wallX=1+projectionMargin/14.5;
    wallY=halfY+projectionMargin/14.5;
    walls=findall(ax,'Type','surface');
    for wall=walls(:).'
        if range(wall.XData(:))<1e-10
            wall.XData=repmat(wallX,size(wall.XData));
        else
            wall.YData=repmat(wallY,size(wall.YData));
        end
    end
    xlim(ax,[-wallX wallX]);
    ylim(ax,[-wallY wallY]);
    pbaspect(ax,[29+2*projectionMargin 39+2*projectionMargin 16]);
    view(ax,azimuth,elevation);
end
