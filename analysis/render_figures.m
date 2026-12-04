function render_figures(layoutDir,out)
%RENDER_FIGURES Export manuscript Figures 1 and 2 (1040 dpi PNG) from the author-held layouts.
% layoutDir contains Figure1.fig and Figure2.fig.
    if ~isfolder(out),mkdir(out);end
    for k=1:2
        fig=openfig(fullfile(layoutDir,sprintf('Figure%d.fig',k)),'invisible');
        if k==1
            for h=findall(fig,'Type','text')'
                labels=string(h.String);
                us=replace(replace(labels,"Carbon-fibre","Carbon-fiber"),"Aluminium","Aluminum");
                if isequal(strip(us),["BMR";"actuator"]),us="Actuator";end
                if ~isequal(labels,us),h.String=cellstr(us);end
            end
            for h=findall(fig,'Type','line')'
                if any(strcmp(h.Marker,{'o','diamond'})),set(h,'MarkerEdgeColor',[1 1 1],'LineWidth',.30);end
            end
        else
            figure2_scale_label(fig);
        end
        export_figure(fig,fullfile(out,sprintf('Figure%d',k)));
        close(fig);
    end
end

function export_figure(fig,stem)
    fig.Units = 'centimeters';
    canvas = fig.Position(3:4);
    exportgraphics(fig,[stem '.png'],'Resolution',1040,'BackgroundColor','white', ...
        'Padding','figure','Units','centimeters','Width',canvas(1),'Height',canvas(2), ...
        'PreserveAspectRatio','on');
end
