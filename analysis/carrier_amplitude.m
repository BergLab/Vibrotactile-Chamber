function E = carrier_amplitude(tMs, signal, fs, carrierHz)
%CARRIER_AMPLITUDE Carrier amplitude from a sliding one-cycle sine fit.
% TimeMs marks the centre of each fit.
    tMs = tMs(:); signal = signal(:); dt = 1000/fs;
    tu = (ceil(tMs(1)/dt):floor(tMs(end)/dt)).'*dt;
    zu = interp1(tMs, signal, tu, 'linear');
    large = find(diff(tMs) > 3*dt);
    for k = reshape(large, 1, [])
        zu(tu > tMs(k) & tu < tMs(k+1)) = NaN;
    end
    n = max(2, round(fs/carrierHz)); left = floor((n-1)/2); right = n-1-left;
    w = 2*pi*carrierHz/1000*tu; C = cos(w); S = sin(w);
    valid = isfinite(zu); z0 = zu; z0(~valid) = 0;
    m = @(x) movsum(x, [left right], 'Endpoints', 'fill');
    s1 = m(ones(size(tu))); sc = m(C); ss = m(S);
    scc = m(C.^2); sss = m(S.^2); scs = m(C.*S);
    sz = m(z0); szc = m(z0.*C); szs = m(z0.*S);
    D  = s1.*(scc.*sss-scs.^2) - sc.*(sc.*sss-scs.*ss) + ss.*(sc.*scs-scc.*ss);
    Da = s1.*(szc.*sss-scs.*szs) - sz.*(sc.*sss-scs.*ss) + ss.*(sc.*szs-szc.*ss);
    Db = s1.*(scc.*szs-szc.*scs) - sc.*(sc.*szs-szc.*ss) + sz.*(sc.*scs-scc.*ss);
    amp = hypot(Da./D, Db./D);
    amp(movmin(double(valid), [left right], 'Endpoints', 'fill') < 1) = NaN;
    amp(~isfinite(s1)) = NaN;
    E = struct('TimeMs', tu, 'Amplitude', amp, 'WindowSamples', n);
end
