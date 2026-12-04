function figure2_scale_label(fig)
%FIGURE2_SCALE_LABEL Place "dB re fundamental" to the right of the Figure 2c colorbar.
    bars = findall(fig,'Type','colorbar');
    for bar = bars(:).', bar.Units = 'centimeters'; end
    [~,lowest] = min(arrayfun(@(b)b.Position(2),bars));
    bar = bars(lowest);
    boxes = findall(fig,'Type','textboxshape');
    label = boxes(arrayfun(@(h)join(string(h.String))=="dB re fundamental",boxes));
    label.Units = 'centimeters';
    label.Position = [bar.Position(1)+bar.Position(3)+.25, bar.Position(2)+bar.Position(4)/2-.145, 4, .29];
    label.HorizontalAlignment = 'left';
    label.VerticalAlignment = 'middle';
end
