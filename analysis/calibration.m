function [rows,sites,bursts]=calibration(rawDir,out)
%CALIBRATION Cadaver calibration analysis for Table 1 and Figures 1-3.
    if ~isfolder(out),mkdir(out);end
    cfg=struct('CountsPerG',25600,'StandardGravity',9.80665,'SteadyMs',[600 950], ...
        'ExtractPreMs',905,'NominalDurationMs',1000,'DecaySearchMs',2000,'OnsetQuietMs',[-80 -5], ...
        'QuietToneMs',[-800 -450;-400 -50],'QuietTimingMs',[-400 -50],'Harmonics',4, ...
        'RiseSearchMs',200,'QuietPercentile',95,'THDSeed',20261112,'THDNullDraws',5000, ...
        'MinRepeats',3,'Pots',[1 3 5 10 18 35 61], ...
        'TraceStepMs',.25,'SettlingBandWindowMs',800,'SettlingBandQuietMs',[-850 -60], ...
        'SettleHoldMs',30,'SettleFraction',.05);
    frequencies=[64 128 250];
    measured=cell(525,1); trains=cell(300,1); traces=cell(300,1);
    trainCfg=struct('PreBaselineMs',100,'MinimumCoverage',.75,'ResidualMs',4,'PostMs',400);
    for pos=1:5
        data=read_accelerometer(fullfile(rawDir,sprintf('Pos%d_Accelerometers.bin',pos)));
        [sequence,pulses]=segment_protocol(data);
        for j=1:105
            driveIndex=ceil(j/15);
            frequency=frequencies(mod(floor((j-1)/5),3)+1);
            rep=mod(j-1,5)+1;
            pulse=pulses(j,:); offset=pulse.DurationMs;
            if abs(offset-1000)>2
                others=pulses.DurationMs(j-rep+(1:5));
                ordinary=others(abs(others-1000)<=2);
                % Use the regular TTL duration when the timing marker extends the pulse.
                offset=median(ordinary);
            end
            m=measure_burst(data,pulse,frequency,offset,cfg);
            m.Position=pos;m.FrequencyHz=frequency;m.Pot=cfg.Pots(driveIndex);m.Rep=rep;
            measured{(pos-1)*105+j}=m;
        end
        for j=1:numel(sequence)
            [trains{(pos-1)*60+j},traces{(pos-1)*60+j}]=measure_train(data,sequence(j),pos,trainCfg);
        end
    end
    bursts=struct2table(vertcat(measured{:}));
    groups=findgroups(bursts.Position,bursts.FrequencyHz);
    quiet=splitapply(@(a,b)prctile([a;b],95),bursts.QuietFundamental1,bursts.QuietFundamental2,groups);
    bursts.DisplacementUm(bursts.FundamentalCounts<=quiet(groups))=NaN;
    sites=coherent_thd(bursts,cfg);
    metrics=["DisplacementUm","DelayMs","Rise10_90Ms"];
    for name=metrics
        [grp,pos,f,pot]=findgroups(bursts.Position,bursts.FrequencyHz,bursts.Pot);
        counts=splitapply(@(x)nnz(isfinite(x)),bursts.(name),grp);
        sites.(name)=splitapply(@(x)mean(x,'omitnan'),bursts.(name),grp);
        sites.(name)(counts<cfg.MinRepeats)=NaN;
    end
    F=struct('Traces',vertcat(traces{:}),'Trials',struct2table(vertcat(trains{:})));
    save(fullfile(out,'trains.mat'),'F');
    [settle,settling,env]=rms_settling(rawDir,struct('bursts',bursts,'cfg',cfg));
    save(fullfile(out,'calibration.mat'),'bursts','sites','settling','cfg');
    decay=rms_decay(settle,env);
    rows=table(cfg.Pots','VariableNames',{'DriveSetting'});
    for j=1:height(rows)
        s=sites(sites.Pot==rows.DriveSetting(j) & sites.Position<=4 & sites.FrequencyHz==250,:);
        q=settle.Pot==rows.DriveSetting(j);
        values=[s.DisplacementUm s.THDPercent s.DelayMs-.63 s.Rise10_90Ms decay.RmsTauMs(decay.Pot==rows.DriveSetting(j)) settle.SettlingRecordedMs(q)-.63];
        names=["DisplacementUm","THDPercent","MechanicalDelayMs","RiseMs","TauMs","SettlingMs"];
        values(~s.Resolved,2)=NaN;
        for k=1:numel(names)
            rows.(names(k))(j,1)=mean(values(:,k));
            rows.(names(k)+"SD")(j,1)=std(values(:,k));
        end
        rows.SpatialCV(j,1)=100*std(s.DisplacementUm)/mean(s.DisplacementUm);
        limits=s.THDPercent;limits(~s.Resolved)=s.LimitPercent(~s.Resolved);
        rows.THDBound(j,1)=NaN;
        if any(~s.Resolved),rows.THDBound(j)=max(limits);end
    end
    writetable(rows,fullfile(out,'table1.csv'));disp(rows)
    writetable(sites,fullfile(out,'position_means.csv'));
    valid=F.Trials(F.Trials.Valid,:);
    for gap=unique(valid.GapMs)'
        residual=100*valid.R(valid.GapMs==gap);
        fprintf('Gap %.2f ms: %d trains, %.2f to %.2f percent, %d below 5 percent.\n',gap,numel(residual),min(residual),max(residual),nnz(residual<5));
    end
    gaps=unique(valid.GapMs)'; trainPots=unique(valid.Pot)';
    consistency=table();
    for gap=gaps
        M=nan(5,numel(trainPots));
        for p=1:5
            for d=1:numel(trainPots)
                M(p,d)=100*mean(valid.R(valid.Position==p & valid.Pot==trainPots(d) & valid.GapMs==gap));
            end
        end
        cvDrive=100*std(M,0,2)./mean(M,2); cvPosition=100*std(M,0,1)./mean(M,1);
        consistency=[consistency; table(gap,max(range(M,2)),min(cvDrive),max(cvDrive),min(cvPosition),max(cvPosition), ...
            'VariableNames',{'GapMs','MaxRangeAcrossDrivesPP','MinCVAcrossDrives','MaxCVAcrossDrives', ...
            'MinCVAcrossPositions','MaxCVAcrossPositions'})]; %#ok<AGROW>
    end
    writetable(consistency,fullfile(out,'residual_consistency.csv')); disp(consistency)
    phase=2*pi*(0:511)'/512;
    harmonicGrid=exp(1i*phase*(1:cfg.Harmonics));
    pairs=nchoosek(1:5,2);
    summary=cell(numel(frequencies),1);
    for i=1:numel(frequencies)
        f=frequencies(i);
        s=sites(sites.FrequencyHz==f & sites.Position<=4,:);
        if f~=250,s=s(s.Pot>=5,:);end
        [g,drive]=findgroups(s.Pot);
        groupD=splitapply(@mean,s.DisplacementUm,g);
        cv=100*splitapply(@std,s.DisplacementUm,g)./groupD;
        s.THDPercent(~s.Resolved)=NaN;
        thd=splitapply(@mean,s.THDPercent,g);
        fit=polyfit(log10(drive),log10(groupD),1);
        fprintf('Frequency %.0f Hz: displacement = %.5g * setting^%.5g (micrometres).\n',f,10^fit(2),fit(1));
        spatialRms=nan(size(drive));
        for d=find(drive>=5).'
            selected=bursts(bursts.FrequencyHz==f & bursts.Pot==drive(d),:);
            coefficients=nan(5,cfg.Harmonics);
            for position=1:5
                coefficients(position,:)=mean(selected.NormalizedSteadyHarmonics(selected.Position==position,:),1);
            end
            cycles=real(harmonicGrid*coefficients.');
            differences=cycles(:,pairs(:,1))-cycles(:,pairs(:,2));
            spatialRms(d)=100*max(rms(differences,1),[],'includemissing');
        end
        summary{i}=table(repmat(f,size(drive)),drive,groupD,cv,thd,spatialRms, ...
            'VariableNames',{'Hz','DriveSetting','DisplacementUm','SpatialCV','THDPercent','MaxPositionWaveformRmsPercent'});
        disp(summary{i})
    end
    writetable(vertcat(summary{:}),fullfile(out,'frequency_summary.csv'));
end
