function report=live_motion(data,trainFile,calibrationFile,out)
%LIVE_MOTION Platform motion at P1 during isolated 100 ms bursts in the awake rat.
% Outputs block summaries for Table 2 and recorded-time traces for Figure 3d.
    if ~isfolder(out),mkdir(out);end
    S=load(fullfile(data,'ProcessedData.mat'),'Data');E=S.Data.Events;R=S.Data.Meta.RecInfo;
    at=read_double(fullfile(data,'CombinedVibroAcc_Time.bin'));
    ax=read_double(fullfile(data,'CombinedVibroAcc_X.bin'));
    ay=read_double(fullfile(data,'CombinedVibroAcc_Y.bin'));
    acc=read_double(fullfile(data,'CombinedVibroAcc.bin'));
    ttl=read_double(fullfile(data,'CombinedVibroAcc_Stim.bin'));
    hi=ttl>(min(ttl)+max(ttl))/2;
    up=find(diff([false;hi])==1);dn=find(diff([hi;false])==-1)+1;dn=min(dn,numel(at));
    fs=1/median(diff(at));allOn=[];
    for k=1:height(E),allOn=[allOn;E.global_on_time_s(k)+E.BurstOnsets_s{k}(:)];end %#ok<AGROW>
    allOn=sort(allOn);
    groupDelayMs=0.63;  % Nominal ADXL357 digital-filter group delay at 4 kHz.
    checkpointMs=[233.5 567];  % After offset for a nominal 100 ms burst.
    grid=unique([4:4:800 checkpointMs]);
    sampleMs=[grid checkpointMs+groupDelayMs];
    carrierHz=249.967;
    rows={};raw={};checkpointRatios={};waves={};traces={};
    for drive=[5 18 35 61]
        ids=find(string(E.ConditionLabel)==sprintf('Amp_%02d',drive));
        for id=ids(:).'
            on=E.global_on_time_s(id)+E.BurstOnsets_s{id}(1);
            j=interp1(at(up),1:numel(up),on,'nearest');
            off=at(dn(j));duration=1000*(off-on);
            next=allOn(find(allOn>on+.001,1));if isempty(next),next=Inf;end
            recEnd=R(E.RecOrder(id)).offset_time_s+R(E.RecOrder(id)).duration_s;
            available=1000*(min(next,recEnd)-off);
            u=at>=on-.100 & at<min(off+.805,recEnd);
            t=at(u);x=ax(u);y=ay(u);z=acc(u);base=t>=on-.100 & t<on;
            x=x-mean(x(base));y=y-mean(y(base));z=z-mean(z(base));
            pk=t>=on+.025 & t<on+.075;peak=max(abs(z(pk)));
            curve=nan(size(sampleMs));
            for g=1:numel(sampleMs)
                if sampleMs(g)+2>available,continue;end
                ending=off+sampleMs(g)/1000;v=t>=ending-.004 & t<ending;
                if sum(v)>=ceil(.75*.004*fs) && max(diff(t(v)))<=.002
                    curve(g)=100*max(abs(z(v)))/peak;
                end
            end
            fit=harmonic_fit_3d(t-on,x,y,z,50,90,carrierHz,fs);
            rows{end+1}=struct('Source',"Live isolated",'DriveSetting',drive,'Trial',id, ...
                'Block',E.BlockIndex(id),'Recording',E.RecOrder(id),'Burst',1, ...
                'DurationMs',duration,'AvailableQuietMs',available,'PeakG',peak, ...
                'ValidHarmonics',fit.Valid,'FundamentalG',fit.Amplitude, ...
                'THDPercent',fit.THD,'DisplacementUm',fit.DisplacementUm, ...
                'XDisplacementUm',fit.XDisplacementUm,'YDisplacementUm',fit.YDisplacementUm, ...
                'LateralXYUm',fit.LateralXYUm,'LateralToVerticalPercent',100*fit.LateralXYUm/fit.DisplacementUm); %#ok<AGROW>
            raw{end+1}=curve(1:numel(grid)); %#ok<AGROW>
            checkpointRatios{end+1}=curve(numel(grid)+1:end); %#ok<AGROW>
            waves{end+1}=fit.Wave; %#ok<AGROW>
            traces{end+1}=struct('TimeFromOffsetMs',1000*(t-off),'BaselineCentredG',z, ...
                'Normalized',z/peak,'OnsetFromOffsetMs',-duration); %#ok<AGROW>
        end
    end
    live=struct2table(vertcat(rows{:}));raw=vertcat(raw{:});
    checkpointRatios=vertcat(checkpointRatios{:});
    F=load(trainFile,'F');F=F.F;
    B=load(calibrationFile,'bursts');
    rows={};calWaves={};
    for drive=[18 35]
        q=B.bursts.Position==1 & B.bursts.Pot==drive & B.bursts.FrequencyHz==250;
        hz=median(B.bursts.CarrierHz(q),'omitnan');
        cal=F.Traces([F.Traces.Position]==1 & [F.Traces.Pot]==drive & [F.Traces.GapMs]==167);
        for k=1:5
            tr=cal(k);t=tr.TimeMs(:)/1000;z=tr.SignalCounts(:)/25600;
            on=tr.OnMs(1)/1000;off=tr.OffMs(1)/1000;
            fit=harmonic_fit_3d(t-on,zeros(size(z)),zeros(size(z)),z,50,90,hz,1/median(diff(t)));
            rows{end+1}=struct('Source',"Cadaver train start",'DriveSetting',drive, ...
                'Rep',tr.Rep,'Burst',1,'DurationMs',1000*(off-on), ...
                'CarrierHz',hz,'ValidHarmonics',fit.Valid, ...
                'FundamentalG',fit.Amplitude,'THDPercent',fit.THD); %#ok<AGROW>
            calWaves{end+1}=fit.Wave; %#ok<AGROW>
        end
    end
    calibration=struct2table(vertcat(rows{:}));
    blocks={};
    for drive=[5 18 35 61]
        ids=unique(live.Block(live.DriveSetting==drive));
        for block=ids(:).'
            u=live.DriveSetting==drive & live.Block==block;
            v=u & live.ValidHarmonics;
            blocks{end+1}=struct('DriveSetting',drive,'Block',block, ...
                'RecordedBursts',sum(u),'ValidHarmonicBursts',sum(v), ...
                'THDPercent',mean(live.THDPercent(v),'omitnan'), ...
                'DisplacementUm',mean(live.DisplacementUm(v),'omitnan'), ...
                'XDisplacementUm',mean(live.XDisplacementUm(v),'omitnan'), ...
                'YDisplacementUm',mean(live.YDisplacementUm(v),'omitnan'), ...
                'LateralXYUm',mean(live.LateralXYUm(v),'omitnan'), ...
                'LateralToVerticalPercent',mean(live.LateralToVerticalPercent(v),'omitnan')); %#ok<AGROW>
        end
    end
    blockMetrics=struct2table(vertcat(blocks{:}));
    blockMetrics.TimeToBelow5PostOffsetMs=nan(height(blockMetrics),1);
    summaries={};t2Rows={};
    for drive=[5 18 35 61]
        u=live.DriveSetting==drive;
        positions=blockMetrics.DriveSetting==drive;
        s=struct('DriveSetting',drive,'IsolatedBursts',sum(u),'Blocks',15, ...
            'ValidHarmonicBursts',sum(u & live.ValidHarmonics), ...
            'MedianDurationMs',median(live.DurationMs(u)), ...
            'MinimumQuietMs',min(live.AvailableQuietMs(u)), ...
            'MeanBlockTHDPercent',mean(blockMetrics.THDPercent(positions),'omitnan'), ...
            'SDBlockTHDPercent',std(blockMetrics.THDPercent(positions),'omitnan'), ...
            'MeanBlockDisplacementUm',mean(blockMetrics.DisplacementUm(positions)), ...
            'SDBlockDisplacementUm',std(blockMetrics.DisplacementUm(positions)), ...
            'MeanBlockLateralXYUm',mean(blockMetrics.LateralXYUm(positions)), ...
            'SDBlockLateralXYUm',std(blockMetrics.LateralXYUm(positions)), ...
            'MeanBlockLateralToVerticalPercent',mean(blockMetrics.LateralToVerticalPercent(positions)), ...
            'SDBlockLateralToVerticalPercent',std(blockMetrics.LateralToVerticalPercent(positions)), ...
            'MeanBlockXUm',mean(blockMetrics.XDisplacementUm(positions)), ...
            'SDBlockXUm',std(blockMetrics.XDisplacementUm(positions)), ...
            'MeanBlockYUm',mean(blockMetrics.YDisplacementUm(positions)), ...
            'SDBlockYUm',std(blockMetrics.YDisplacementUm(positions)));
        recCurve=nan(15,numel(grid));
        blockCheckpoints=nan(15,numel(checkpointMs));
        for b=1:15
            inBlock=u & live.Block==b;
            recCurve(b,:)=mean(raw(inBlock,:),1,'omitnan');
            blockCheckpoints(b,:)=mean(checkpointRatios(inBlock,:),1,'omitnan');
        end
        s.FirstMeanBelow5Ms=grid(find(mean(recCurve,1)<5,1));
        blockTimes=nan(15,1);
        for b=1:15
            crossing=find(recCurve(b,:)<5,1);
            if ~isempty(crossing)
                blockTimes(b)=grid(crossing)-groupDelayMs;
            end
        end
        blockMetrics.TimeToBelow5PostOffsetMs(positions)=blockTimes(blockMetrics.Block(positions));
        s.ValidRecoveryBlocks=nnz(isfinite(blockTimes));
        s.MeanBlockTimeToBelow5Ms=mean(blockTimes,'omitnan');
        s.SDBlockTimeToBelow5Ms=std(blockTimes,0,'omitnan');
        for j=1:numel(checkpointMs)
            gap=checkpointMs(j);
            a=checkpointRatios(u,j);a=a(isfinite(a));
            name=sprintf('Onset%s',replace(string(gap+100),'.','p'));
            s.(name)=struct('PostOffsetMs',gap,'FromOnsetMs',gap+100, ...
                'RecordedWindowEndMs',gap+groupDelayMs,'ValidBursts',numel(a), ...
                'MeanAcrossBlocksPercent',mean(blockCheckpoints(:,j),'omitnan'), ...
                'SDAcrossBlocksPercent',std(blockCheckpoints(:,j),0,'omitnan'), ...
                'MedianResidualPercent',median(a),'MaximumResidualPercent',max(a),'CountBelow5Percent',sum(a<5));
        end
        t2Rows{end+1}=struct('DriveSetting',drive, ...
            'VerticalDisplacementUm',s.MeanBlockDisplacementUm,'VerticalDisplacementUmSD',s.SDBlockDisplacementUm, ...
            'LateralXYUm',s.MeanBlockLateralXYUm,'LateralXYUmSD',s.SDBlockLateralXYUm, ...
            'LateralToVerticalPercent',s.MeanBlockLateralToVerticalPercent,'LateralToVerticalPercentSD',s.SDBlockLateralToVerticalPercent, ...
            'THDPercent',s.MeanBlockTHDPercent,'THDPercentSD',s.SDBlockTHDPercent, ...
            'TimeToBelow5PostOffsetMs',s.MeanBlockTimeToBelow5Ms, ...
            'TimeToBelow5PostOffsetMsSD',s.SDBlockTimeToBelow5Ms, ...
            'ResidualAt333p5MsFromOnsetPercent',s.Onset333p5.MeanAcrossBlocksPercent,'ResidualAt333p5MsFromOnsetSD',s.Onset333p5.SDAcrossBlocksPercent, ...
            'ResidualAt667MsFromOnsetPercent',s.Onset667.MeanAcrossBlocksPercent,'ResidualAt667MsFromOnsetSD',s.Onset667.SDAcrossBlocksPercent); %#ok<AGROW>
        summaries{end+1}=s; %#ok<AGROW>
    end
    table2=struct2table(vertcat(t2Rows{:}));
    writetable(table2,fullfile(out,'table2.csv'));disp(table2)
    report=struct('Position',1,'CarrierHz',250,'FitCarrierHz',carrierHz, ...
        'DisplayedDriveSetting',35,'MatchesMainFigureDrive',true, ...
        'Table2GroupDelayMs',groupDelayMs, ...
        'LiveConditions','Isolated 100 ms amplitude-series bursts', ...
        'CalibrationComparator','First 100 ms burst of each P1 167 ms-gap train at the same drive', ...
        'CadaverMatchedShortBurstDriveSettings',[18 35], ...
        'CadaverLongBurstSettings',[1 3 5 10 18 35 61], ...
        'Summary',vertcat(summaries{:}));
    writetable(live,fullfile(out,'isolated_live_bursts.csv'));
    writetable(calibration,fullfile(out,'matched_cadaver_first_bursts.csv'));
    writetable(blockMetrics,fullfile(out,'isolated_live_block_metrics.csv'));
    save(fullfile(out,'isolated_panel_d_analysis.mat'),'live','raw','grid','waves','traces', ...
        'calibration','calWaves','blockMetrics','checkpointMs','checkpointRatios','report','-v7');
    fid=fopen(fullfile(out,'isolated_analysis_summary.json'),'w','n','UTF-8');
    fprintf(fid,'%s',jsonencode(report,'PrettyPrint',true));fclose(fid);
    fprintf('%s\n',jsonencode(report,'PrettyPrint',true));
end
function fit=harmonic_fit_3d(t,x,y,z,startMs,endMs,f,fs)
    u=t>=startMs/1000 & t<endMs/1000;t=t(u);x=x(u);y=y(u);z=z(u);
    fit=struct('Valid',false,'Amplitude',NaN,'THD',NaN,'DisplacementUm',NaN, ...
        'XDisplacementUm',NaN,'YDisplacementUm',NaN,'LateralXYUm',NaN,'Wave',struct('Phase',[],'Normalized',[]));
    if numel(t)<ceil(.75*(endMs-startMs)/1000*fs) || max(diff(t))>.002,return;end
    X=[ones(size(t)) cos(2*pi*f*t*(1:4)) sin(2*pi*f*t*(1:4))];
    w=.5-.5*cos(2*pi*(t-startMs/1000)/((endMs-startMs)/1000));
    cx=(X.*sqrt(w))\(x.*sqrt(w));cy=(X.*sqrt(w))\(y.*sqrt(w));c=(X.*sqrt(w))\(z.*sqrt(w));
    a=hypot(c(2:5),c(6:9));
    fit.Valid=isfinite(a(1)) && a(1)>0;fit.Amplitude=a(1);fit.THD=100*norm(a(2:4))/a(1);
    fit.DisplacementUm=harmonic_displacement_um(c,f,9.80665);
    fit.XDisplacementUm=harmonic_displacement_um(cx,f,9.80665);
    fit.YDisplacementUm=harmonic_displacement_um(cy,f,9.80665);
    ph=(0:511)'*2*pi/512;ord=1:4;w2=(2*pi*f*ord').^2;
    ux=-(cos(ph*ord)*(cx(2:5)./w2)+sin(ph*ord)*(cx(6:9)./w2))*9.80665*1e6;
    uy=-(cos(ph*ord)*(cy(2:5)./w2)+sin(ph*ord)*(cy(6:9)./w2))*9.80665*1e6;
    dx=ux-ux';dy=uy-uy';fit.LateralXYUm=sqrt(max(dx(:).^2+dy(:).^2));
    fit.Wave.Phase=mod(t*f+atan2(-c(6),c(2))/(2*pi),1);
    fit.Wave.Normalized=(z-c(1))/a(1);
end
function x=read_double(file)
    fid=fopen(file,'r');c=onCleanup(@()fclose(fid));x=fread(fid,Inf,'double');
end
