function [m,tr] = measure_train(D,T,position,cfg)
%MEASURE_TRAIN Residual ratio for one burst train, measured across the gap 5->6.
% Baseline-referenced peak before burst 6, normalized to the peak of burst 5.
    on = D.t(T.OnIdx); off = D.t(T.OffIdx);
    pick = D.t>=on(1)-cfg.PreBaselineMs/1000 & D.t<off(end)+cfg.PostMs/1000;
    t = D.t(pick); z = D.z(pick);
    base = D.z(D.t>=on(1)-cfg.PreBaselineMs/1000 & D.t<on(1));
    signal = z-mean(base);
    peakMask = t>=on(5)+.025 & t<on(5)+.075;
    residualMask = t>=on(6)-cfg.ResidualMs/1000 & t<on(6);
    valid = numel(base)>=ceil(cfg.MinimumCoverage*.1*D.Fs) && ...
        sum(peakMask)>=ceil(cfg.MinimumCoverage*.05*D.Fs) && ...
        sum(residualMask)>=ceil(cfg.MinimumCoverage*cfg.ResidualMs/1000*D.Fs);
    peak = NaN; ratio = NaN;
    if valid
        peak = max(abs(signal(peakMask)));
        valid = isfinite(peak) && peak>0;
        if valid, ratio = max(abs(signal(residualMask)))/peak; end
    end
    valid = valid && T.TimingValid;
    m = struct('Position',position,'Pot',T.Pot,'GapMs',T.GapMs,'Rep',T.Rep, ...
        'Valid',valid,'R',ratio,'MeasuredGapMs',T.ActualGapMs,'MeasuredBurstMs',T.Burst5DurationMs);
    tr = struct('Position',position,'Pot',T.Pot,'GapMs',T.GapMs,'Rep',T.Rep, ...
        'TimeMs',(t-off(5))*1000,'SignalCounts',signal,'PeakCounts',peak, ...
        'OnMs',(on-off(5))*1000,'OffMs',(off-off(5))*1000,'R',ratio);
end
