function S=coherent_thd(B,cfg)
    H=4;
    previous=rng; restore=onCleanup(@()rng(previous));
    rng(cfg.THDSeed, 'twister');
    [g, pos, f, pot] = findgroups(B.Position, B.FrequencyHz, B.Pot);
    S = table(pos, f, pot, 'VariableNames', {'Position','FrequencyHz','Pot'});
    n = height(S);
    [S.NRepeats, S.FundamentalCounts, S.HarmonicCounts, S.Null95Counts, S.THDPercent, ...
        S.LimitPercent] = deal(nan(n,1));
    S.Resolved = false(n,1);
    nullCache = containers.Map('KeyType','char','ValueType','double');
    for k = 1:n
        rows = find(g == k);
        C = B.THDCoef(rows,:);
        C = C(all(isfinite(C), 2),:);
        S.NRepeats(k) = size(C, 1);
        if size(C, 1) < cfg.MinRepeats, continue; end
        m = mean(C, 1);
        S.FundamentalCounts(k) = abs(m(1));
        S.HarmonicCounts(k) = norm(m(2:H));
        S.THDPercent(k) = 100*S.HarmonicCounts(k)/S.FundamentalCounts(k);
        key = sprintf('%d_%d_%d', S.Position(k), S.FrequencyHz(k), size(C,1));
        if ~isKey(nullCache, key)
            pool = B.THDQuietCoef(B.Position == S.Position(k) & B.FrequencyHz == S.FrequencyHz(k), :);
            pool = pool(all(isfinite(pool), 2),:);
            draws = zeros(cfg.THDNullDraws, 1);
            for d = 1:cfg.THDNullDraws
                pick = randperm(size(pool,1), size(C,1));
                draws(d) = norm(mean(pool(pick, 2:H), 1));
            end
            nullCache(key) = prctile(draws, cfg.QuietPercentile);
        end
        S.Null95Counts(k) = nullCache(key);
        S.Resolved(k) = S.HarmonicCounts(k) > S.Null95Counts(k);
        S.LimitPercent(k) = 100*S.Null95Counts(k)/S.FundamentalCounts(k);
    end
end
