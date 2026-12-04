function compare_platform_motion(rawDir,calibrationFile,trainFile,liveFile,out)
%COMPARE_PLATFORM_MOTION Matched P1 comparisons for the manuscript Results.
    C=load(calibrationFile,'bursts');
    F=load(trainFile,'F');
    L=load(liveFile,'live','waves','report','grid','blockMetrics');
    liveCarrier=L.report.FitCarrierHz;
    D=read_accelerometer(fullfile(rawDir,'Pos1_Accelerometers.bin'));
    [~,pulses]=segment_protocol(D);

    drives=[L.report.Summary.DriveSetting].';
    pots=unique(C.bursts.Pot);
    cadaverUm=nan(size(drives));
    waveformRms=nan(size(drives));
    for d=1:numel(drives)
        drive=drives(d);
        bursts=C.bursts(C.bursts.Position==1 & C.bursts.FrequencyHz==250 & C.bursts.Pot==drive,:);
        n=height(bursts);
        cadaverCycles=nan(16,n);
        displacement=nan(n,1);
        first=15*(find(pots==drive)-1)+10;
        for k=1:n
            origin=D.t(pulses.OnIdx(first+bursts.Rep(k)));
            use=D.t>=origin+.050 & D.t<origin+.090;
            t=D.t(use)-origin;
            z=D.z(use);
            frequency=bursts.CarrierHz(k);
            weight=sqrt(.5-.5*cos(2*pi*(t-.050)/.040));
            coefficients=fit_window(t,z,weight,liveCarrier);
            phaseOffset=atan2(-coefficients(6),coefficients(2))/(2*pi);
            fundamental=hypot(coefficients(2),coefficients(6));
            wave=struct('Phase',mod(t*liveCarrier+phaseOffset,1), ...
                'Normalized',(z-coefficients(1))/fundamental);
            cadaverCycles(:,k)=phase_bin_cycle(wave);
            fitted=fit_window(t,z,weight,frequency);
            displacement(k)=harmonic_displacement_um(fitted,frequency,9.80665/25600);
        end
        cadaverUm(d)=mean(displacement);
        use=L.live.DriveSetting==drive & L.live.ValidHarmonics;
        blocks=unique(L.live.Block(use));
        liveCycles=nan(16,numel(blocks));
        for k=1:numel(blocks)
            rows=use & L.live.Block==blocks(k);
            cycles=cellfun(@phase_bin_cycle,L.waves(rows),'UniformOutput',false);
            liveCycles(:,k)=mean([cycles{:}],2);
        end
        waveformRms(d)=100*rms(mean(liveCycles,2)-mean(cadaverCycles,2));
    end
    liveUm=[L.report.Summary.MeanBlockDisplacementUm].';
    displacementDifference=100*abs(liveUm-cadaverUm)./cadaverUm;
    comparison=table(drives,cadaverUm,liveUm,displacementDifference,waveformRms, ...
        'VariableNames',{'DriveSetting','CadaverVerticalUm','LiveVerticalUm', ...
        'VerticalDifferencePercentOfCadaver','WaveformRmsPercent'});
    writetable(comparison,fullfile(out,'matched_platform_motion.csv'));
    disp(comparison)
    byBlock=unstack(L.blockMetrics(:,["Block","DriveSetting","DisplacementUm"]), ...
        "DisplacementUm","DriveSetting","VariableNamingRule","preserve");
    ordered=all(diff(byBlock{:,2:end},1,2)>0,2);
    fprintf('Displacement increased with drive setting in %d of %d blocks.\n',nnz(ordered),height(byBlock));

    traces=F.F.Traces;
    matched=traces([traces.Position]==1 & [traces.Pot]==35 & [traces.GapMs]==167);
    grid=L.grid(L.grid<=400);
    ratios=nan(numel(matched),numel(grid));
    minSamples=ceil(.75*.004*D.Fs);
    for k=1:numel(matched)
        trace=matched(k);
        relativeTime=trace.TimeMs-trace.OffMs(end);
        peakRange=trace.TimeMs>=trace.OnMs(end)+25 & trace.TimeMs<trace.OnMs(end)+75;
        peak=max(abs(trace.SignalCounts(peakRange)));
        for i=1:numel(grid)
            win=relativeTime>=grid(i)-4 & relativeTime<grid(i);
            if nnz(win)>=minSamples && max(diff(relativeTime(win)))<=2 && peak>0
                ratios(k,i)=100*max(abs(trace.SignalCounts(win)))/peak;
            end
        end
    end
    crossing=find(mean(ratios,1,'omitnan')<5,1);
    recordedCadaver=NaN;
    if ~isempty(crossing), recordedCadaver=grid(crossing); end
    recordedLive=L.report.Summary(drives==35).FirstMeanBelow5Ms;
    comparator=table(recordedCadaver,recordedLive, ...
        'VariableNames',{'RecordedCadaverCrossingMs','RecordedLiveCrossingMs'});
    writetable(comparator,fullfile(out,'matched_recovery.csv'));
    disp(comparator)
end

function coefficients=fit_window(t,z,weight,frequency)
    theta=2*pi*frequency*t*(1:4);
    X=[ones(size(t)) cos(theta) sin(theta)];
    coefficients=(X.*weight)\(z.*weight);
end
