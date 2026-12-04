function row=measure_burst(D,pulse,nominalHz,off,cfg)
%MEASURE_BURST Displacement, harmonic coefficients, delay and rise time of one 1 s burst.
%   off is the TTL offset (ms) used for this burst.
    dt=1000/D.Fs;
    origin=D.t(pulse.OnIdx);
    mask=D.t>=origin-cfg.ExtractPreMs/1000 & D.t<=origin+(cfg.NominalDurationMs+cfg.DecaySearchMs+5)/1000;
    t=(D.t(mask)-origin)*1000; z=D.z(mask); ttl=D.ttl(mask);
    baseline=t>=cfg.OnsetQuietMs(1) & t<cfg.OnsetQuietMs(2) & ~ttl;
    z=z-mean(z(baseline)); sigma=std(z(baseline));
    row=struct('OffsetMs',off,'DelayMs',NaN,'Rise10_90Ms',NaN,'Rise10Ms',NaN, ...
        'DisplacementUm',NaN,'CarrierHz',NaN,'FundamentalCounts',NaN,'QuietFundamental1',NaN, ...
        'QuietFundamental2',NaN,'NormalizedSteadyHarmonics',complex(nan(1,cfg.Harmonics)), ...
        'THDCoef',complex(nan(1,4)),'THDQuietCoef',complex(nan(1,4)));
    steady=t>=cfg.SteadyMs(1) & t<cfg.SteadyMs(2);
    H=cfg.Harmonics;
    if nnz(steady)*dt<.90*diff(cfg.SteadyMs),return;end
    tone=carrier_frequency(t(steady),z(steady),nominalHz);
    [a,coeff]=harmonic_peaks(t(steady),z(steady),tone,H);
    row.CarrierHz=tone;row.FundamentalCounts=a(1);
    if a(1)>0
        c=(coeff(2:H+1)-1i*coeff(H+2:end)).';
        row.NormalizedSteadyHarmonics=c.*exp(-1i*(1:H)*angle(c(1)))/a(1);
    end
    row.DisplacementUm=harmonic_displacement_um(coeff,tone,cfg.StandardGravity/cfg.CountsPerG);
    for j=1:2
        q=t>=cfg.QuietToneMs(j,1) & t<cfg.QuietToneMs(j,2) & ~ttl;
        if nnz(q)*dt>=.90*diff(cfg.QuietToneMs(j,:))
            amp=harmonic_peaks(t(q),z(q),tone,H);
            row.(sprintf('QuietFundamental%d',j))=amp(1);
        end
    end
    len = diff(cfg.SteadyMs);
    quietEnd = cfg.QuietTimingMs(2);
    w = steady & ttl;
    q = t>=quietEnd-len & t<quietEnd & ~ttl;
    if nnz(w)*dt >= .90*len && nnz(q)*dt >= .90*len
        cw = complex_harmonics(t(w), z(w), tone, H);
        rotation = exp(-1i*(1:H)*angle(cw(1)));
        row.THDCoef = cw.*rotation;
        row.THDQuietCoef = complex_harmonics(t(q), z(q), tone, H).*rotation;
    end
    if nominalHz~=250,return;end
    row.DelayMs=recorded_onset(t,z,dt,sigma);
    fit=carrier_amplitude(t,z,D.Fs,tone);
    keep=fit.TimeMs>=cfg.SteadyMs(1) & fit.TimeMs<cfg.SteadyMs(2);
    ref=mean(fit.Amplitude(keep),'omitnan');
    quiet=fit.TimeMs>=cfg.QuietTimingMs(1) & fit.TimeMs<cfg.QuietTimingMs(2);
    if .1*ref<=prctile(fit.Amplitude(quiet),95),return;end
    n=fit.WindowSamples; tEnd=fit.TimeMs+(n-1-floor((n-1)/2))*dt;
    t10=crossing(tEnd,fit.Amplitude,.1*ref,0,cfg.RiseSearchMs,1);
    t90=crossing(tEnd,fit.Amplitude,.9*ref,t10,cfg.RiseSearchMs,1);
    if isfinite(t10) && isfinite(t90) && t90>=t10
        row.Rise10_90Ms=t90-t10; row.Rise10Ms=t10;
    end
end

function f = carrier_frequency(t, z, nominal)
    grid = nominal+(-2:.5:2);
    err = arrayfun(@(f0) tone_error(t, z, f0), grid);
    [~, j] = min(err);
    f = fminbnd(@(f0) tone_error(t, z, f0), grid(j)-.5, grid(j)+.5);
end

function sse = tone_error(t, z, f)
    phase = t*(2*pi*f/1000);
    X = [ones(size(t)) cos(phase) sin(phase)];
    sse = sum((z-X*(X\z)).^2);
end

function [peaks, b] = harmonic_peaks(t, z, f, H)
    phase = t*(2*pi*f/1000)*(1:H);
    X = [ones(size(t)) cos(phase) sin(phase)];
    b = X\z;
    peaks = hypot(b(2:H+1), b(H+2:end)).';
end

function c = complex_harmonics(t, z, f, H)
    % a*cos + b*sin = Re((a - i*b) * exp(i*theta)); |c| equals harmonic_peaks.
    phase = t*(2*pi*f/1000)*(1:H);
    X = [ones(size(t)) cos(phase) sin(phase)];
    b = X\z;
    c = (b(2:H+1)-1i*b(H+2:end)).';
end

function on = recorded_onset(t, z, dt, sigma)
    % Return NaN if a timestamp gap precedes the onset.
    on = NaN;
    for j = find(t>=0 & t<=15).'
        pair = z(j:j+1);
        if diff(t(j:j+1))<=1.5*dt && prod(pair)>0 && all(abs(pair)>3*sigma)
            preceding = t>=-dt & t<=t(j);
            if ~(any(diff(t(preceding))>1.5*dt) || t(find(preceding,1))>dt)
                on = t(j);
            end
            return;
        end
    end
end

function tc = crossing(t, y, level, start, stop, direction)
    tc = NaN;
    k = find(t>=start & t<=stop & direction*(y-level)>=0, 1);
    if isempty(k) || k==1 || ~isfinite(y(k-1)) || direction*(y(k-1)-level)>=0
        return;
    end
    tc = t(k-1)+(t(k)-t(k-1))*(level-y(k-1))/(y(k)-y(k-1));
    if tc < start, tc = NaN; end
end
