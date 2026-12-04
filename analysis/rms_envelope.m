function E = rms_envelope(tMs,signal,fs,carrierHz)
%RMS_ENVELOPE One-cycle RMS amplitude of baseline-centred acceleration.
% Intervals longer than three sample periods are masked.
% Amplitude is sqrt(2) times the centered RMS.
    tMs = tMs(:); signal = signal(:); dt = 1000/fs;
    tu = (ceil(tMs(1)/dt):floor(tMs(end)/dt)).'*dt;
    zu = interp1(tMs,signal,tu,'linear');
    large = find(diff(tMs)>3*dt);
    for k = reshape(large,1,[])
        zu(tu>tMs(k) & tu<tMs(k+1)) = NaN;
    end
    n = max(2,round(fs/carrierHz)); left = floor((n-1)/2); right = n-1-left;
    amp = sqrt(2*movmean(zu.^2,[left right],'Endpoints','fill'));
    E = struct('TimeMs',tu,'Amplitude',amp,'WindowSamples',n);
end
