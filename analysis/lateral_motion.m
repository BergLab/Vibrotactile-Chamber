function summary = lateral_motion(rawDir, outDir)
%LATERAL_MOTION Lateral (X-Y) relative to vertical (Z) displacement.
% Lateral displacement is the largest distance between points of the X-Y cycle.
    if ~isfolder(outDir), mkdir(outDir); end

    source = load(fullfile(outDir,'calibration.mat'),'bursts');
    bursts = source.bursts;
    pots = [1 3 5 10 18 35 61];
    freqs = [64 128 250];
    H = 4;
    accScale = 9.80665 / 25600;

    zSite = nan(5, numel(pots), numel(freqs));
    xySite = nan(5, numel(pots), numel(freqs));

    for pos = 1:5
        fn = fullfile(rawDir, sprintf('Pos%d_Accelerometers.bin', pos));
        D = read_accelerometer(fn);
        t = D.t; x = D.x; y = D.y; z = D.z; ttl = D.ttl;
        [~, pulses] = segment_protocol(D);
        for ip = 1:numel(pots)
            for jf = 1:numel(freqs)
                k0 = ((ip-1)*numel(freqs) + (jf-1)) * 5;
                zRep = nan(5, 1);
                xyRep = nan(5, 1);
                for rep = 1:5
                    origin = t(pulses.OnIdx(k0 + rep));
                    u = t >= origin - 0.100 & t <= origin + 0.960;
                    tMs = (t(u) - origin) * 1000;
                    ttlSeg = ttl(u);
                    base = tMs >= -80 & tMs < -5 & ~ttlSeg;
                    xs = x(u); xs = xs - mean(xs(base));
                    ys = y(u); ys = ys - mean(ys(base));
                    zs = z(u); zs = zs - mean(zs(base));
                    st = tMs >= 600 & tMs < 950 & ttlSeg;
                    row = bursts.Position==pos & bursts.Rep==rep & bursts.FrequencyHz==freqs(jf) & bursts.Pot==pots(ip);
                    f0 = bursts.CarrierHz(row);
                    [zRep(rep), xyRep(rep)] = fit_3d_cycle_um(tMs(st), xs(st), ys(st), zs(st), f0, H, accScale);
                end
                zSite(pos, ip, jf) = mean(zRep);
                xySite(pos, ip, jf) = mean(xyRep);
            end
        end
    end

    rows = {};
    for jf = 1:numel(freqs)
        for ip = 1:numel(pots)
            z4 = zSite(1:4, ip, jf);
            xy4 = xySite(1:4, ip, jf);
            r4 = 100 * xy4 ./ z4;
            rows{end+1} = struct( ...
                'FrequencyHz', freqs(jf), ...
                'DriveSetting', pots(ip), ...
                'Z_MeanUm', mean(z4), 'Z_SDUm', std(z4), ...
                'LateralXY_MeanUm', mean(xy4), 'LateralXY_SDUm', std(xy4), ...
                'LateralToVertical_MeanPct', mean(r4), 'LateralToVertical_SDPct', std(r4), ...
                'LateralToVertical_MinPct', min(r4), 'LateralToVertical_MaxPct', max(r4), ...
                'P5_Z_Um', zSite(5, ip, jf), ...
                'P5_LateralXY_Um', xySite(5, ip, jf), ...
                'P5_LateralToVertical_Pct', 100 * xySite(5, ip, jf) / zSite(5, ip, jf)); %#ok<AGROW>
        end
    end
    summary = struct2table(vertcat(rows{:}));
    writetable(summary, fullfile(outDir, 'lateral_xy_summary.csv'));
    for frequency = freqs
        used = summary.FrequencyHz == frequency & (frequency == 250 | summary.DriveSetting >= 5);
        means = summary.LateralToVertical_MeanPct(used);
        fprintf('%d Hz: mean lateral/vertical across P1-P4 %.2f to %.2f%% across settings, individual positions %.2f to %.2f%%.\n', ...
            frequency, min(means), max(means), min(summary.LateralToVertical_MinPct(used)), max(summary.LateralToVertical_MaxPct(used)));
    end
end

function [zPP, xyPP] = fit_3d_cycle_um(tMs, xs, ys, zs, fHz, H, accScale)
    orders = 1:H;
    ph = tMs * (2*pi*fHz/1000) * orders;
    X = [ones(size(tMs)) cos(ph) sin(ph)];
    bx = X \ xs; by = X \ ys; bz = X \ zs;
    grid = (0:511).' * (2*pi/512);
    omegaSq = (2*pi*fHz*orders.').^2;
    C = cos(grid * orders); S = sin(grid * orders);
    ux = -(C * (bx(2:H+1)./omegaSq) + S * (bx(H+2:2*H+1)./omegaSq)) * accScale * 1e6;
    uy = -(C * (by(2:H+1)./omegaSq) + S * (by(H+2:2*H+1)./omegaSq)) * accScale * 1e6;
    uz = -(C * (bz(2:H+1)./omegaSq) + S * (bz(H+2:2*H+1)./omegaSq)) * accScale * 1e6;
    zPP = max(uz) - min(uz);
    dx = ux - ux.'; dy = uy - uy.';
    xyPP = sqrt(max(dx(:).^2 + dy(:).^2));
end
