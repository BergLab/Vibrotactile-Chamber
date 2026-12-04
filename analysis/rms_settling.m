function [sites, bursts, traces] = rms_settling(rawDir, saved)
%RMS_SETTLING Settling time of the unfiltered one-cycle RMS after 250 Hz bursts.
% Reports NaN if the 5% threshold is within the pre-burst noise floor.
    cfg = saved.cfg;
    source = saved.bursts(saved.bursts.FrequencyHz==250 & saved.bursts.Position<=4,:);
    source = sortrows(source, {'Pot','Position','Rep'});
    dtMs = cfg.TraceStepMs;
    postMs = 0:dtMs:cfg.SettlingBandWindowMs;
    quietMs = cfg.SettlingBandQuietMs(1):dtMs:cfg.SettlingBandQuietMs(2);
    steadyMs = cfg.SteadyMs(1):dtMs:cfg.SteadyMs(2)-dtMs;
    holdSamples = round(cfg.SettleHoldMs/dtMs)+1;
    mgPerCount = 1000/cfg.CountsPerG;
    sites = unique(source(:,{'Pot','Position'}),'rows','stable');
    bursts = source(:,{'Pot','Position','Rep'});
    if nargout > 2
        traces = struct('PostOffsetMs',postMs,'RmsMg',nan(height(sites),numel(postMs)));
    end
    fields = {'SteadyRmsMg','QuietRmsMg','QuietMaxMg','SettlingRecordedMs'};
    for field = fields
        sites.(field{1}) = nan(height(sites),1);
        bursts.(field{1}) = nan(height(bursts),1);
    end
    for position = 1:4
        file = fullfile(rawDir,sprintf('Pos%d_Accelerometers.bin',position));
        data = read_accelerometer(file);
        [~,pulses] = segment_protocol(data);
        for driveIdx = 1:numel(cfg.Pots)
            drive = cfg.Pots(driveIdx);
            rows = find(source.Position==position & source.Pot==drive);
            pAfter = nan(5,numel(postMs));
            pQuiet = nan(5,numel(quietMs));
            pSteady = nan(5,numel(steadyMs));
            for rep = 1:5
                row = rows(rep);
                pulse = pulses(((driveIdx-1)*3+2)*5+rep,:);
                offset = source.OffsetMs(row);
                [t,z] = extract_burst(data,pulse,offset,postMs(end),cfg);
                carrier = source.CarrierHz(row);
                envelope = rms_envelope(t,z,data.Fs,carrier);
                power = (envelope.Amplitude/sqrt(2)).^2;
                time = envelope.TimeMs;
                pAfter(rep,:) = interp1(time-offset,power,postMs);
                pQuiet(rep,:) = interp1(time,power,quietMs);
                pSteady(rep,:) = interp1(time,power,steadyMs);
                result = measure(pAfter(rep,:),pQuiet(rep,:),pSteady(rep,:), ...
                    cfg.SettleFraction,postMs,holdSamples,mgPerCount);
                bursts{row,fields} = result;
            end
            site = sites.Position==position & sites.Pot==drive;
            n = cfg.MinRepeats;
            sitePower = mean_power(pAfter,n);
            sites{site,fields} = measure(sitePower,mean_power(pQuiet,n), ...
                mean_power(pSteady,n),cfg.SettleFraction,postMs,holdSamples,mgPerCount);
            if nargout > 2
                traces.RmsMg(site,:) = mgPerCount*sqrt(sitePower);
            end
        end
    end
end

function [t,z] = extract_burst(data,pulse,offset,windowMs,cfg)
    origin = data.t(pulse.OnIdx);
    use = data.t>=origin-cfg.ExtractPreMs/1000 & data.t<=origin+(offset+windowMs+15)/1000;
    t = (data.t(use)-origin)*1000;
    z = double(data.z(use));
    base = t>=cfg.OnsetQuietMs(1) & t<cfg.OnsetQuietMs(2) & ~data.ttl(use);
    z = z-mean(z(base));
end

function m = mean_power(p,n)
    m = mean(p,1,'omitnan');
    m(sum(isfinite(p),1)<n) = NaN;
end

function values = measure(post,quiet,steady,fraction,postMs,n,mgPerCount)
    ref = mean(sqrt(steady),'omitnan');
    qmax = max(quiet,[],'omitnan');
    current = hold_start(post,qmax,(fraction*ref)^2,postMs,n);
    values = [mgPerCount*[ref, sqrt(mean(quiet,'omitnan')), sqrt(qmax)], current];
end

function t = hold_start(post,qmax,threshold,times,n)
    t = NaN;
    if ~(threshold>qmax) || mean(isfinite(post))<.90, return; end
    hit = find(conv(double(post<=threshold),ones(1,n),'valid')==n,1);
    if ~isempty(hit), t = times(hit); end
end
