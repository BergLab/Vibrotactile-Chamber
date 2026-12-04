function decay = rms_decay(sites,traces)
%RMS_DECAY Fit log RMS between 80% and 10% of steady RMS.
    decay = sites(:,{'Pot','Position'});
    fit = nan(height(sites),5);
    t = traces.PostOffsetMs;
    for k = 1:height(sites)
        if ~(sites.QuietMaxMg(k) < .10*sites.SteadyRmsMg(k)), continue; end
        y = traces.RmsMg(k,:)/sites.SteadyRmsMg(k);
        start = downward_crossing(t,y,.80,0);
        stop = downward_crossing(t,y,.10,start);
        if ~isfinite(stop), continue; end
        region = t>=start & t<=stop;
        use = region & isfinite(y) & y>0;
        if nnz(use)<=2 || nnz(use)<.90*nnz(region), continue; end
        logRms = log(y(use));
        p = polyfit(t(use),logRms,1);
        if p(1)>=0, continue; end
        r2 = 1-sum((logRms-polyval(p,t(use))).^2)/sum((logRms-mean(logRms)).^2);
        fit(k,:) = [start,stop,-1/p(1),r2,nnz(use)];
    end
    decay = [decay, array2table(fit,'VariableNames', ...
        {'RmsStartMs','RmsEndMs','RmsTauMs','RmsLogR2','RmsFitSamples'})];
end

function crossing = downward_crossing(t,y,level,after)
    crossing = NaN;
    i = find(y(1:end-1)>level & y(2:end)<=level & t(2:end)>=after,1);
    if ~isempty(i)
        crossing = t(i)+(t(i+1)-t(i))*(level-y(i))/(y(i+1)-y(i));
    end
end
