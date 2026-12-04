function R=figure2_inputs(rawDir,source)
%FIGURE2_INPUTS Drive-setting-35 bursts at every position for Figure 2.
    S=load(source,'sites','bursts');
    R=struct('Pot',35,'Frequencies',[64 128 250],'CountsPerG',25600, ...
        'Sites',S.sites(S.sites.Pot==35,:),'Bursts',S.bursts(S.bursts.Pot==35,:), ...
        'WaveBursts',{cell(5,3,5)},'PositionExamples',{cell(5,3,5)});
    pots=unique(S.bursts.Pot).'; ip=find(pots==35);
    for pos=1:5
        D=read_accelerometer(fullfile(rawDir,sprintf('Pos%d_Accelerometers.bin',pos)));
        [~,pulses]=segment_protocol(D);
        for jf=1:3
            f=R.Frequencies(jf);
            for rep=1:5
                k=((ip-1)*3+jf-1)*5+rep; origin=D.t(pulses.OnIdx(k));
                ix=D.t>=origin+.600 & D.t<origin+.950;
                t=D.t(ix)-origin; z=D.z(ix);
                row=R.Bursts(R.Bursts.Position==pos & R.Bursts.FrequencyHz==f & R.Bursts.Rep==rep,:);
                tone=row.CarrierHz;
                M=[ones(size(t)) cos(2*pi*t*tone*(1:4)) sin(2*pi*t*tone*(1:4))];
                b=M\z; amp=hypot(b(2),b(6)); phi=atan2(-b(6),b(2));
                R.WaveBursts{pos,jf,rep}=struct('Phase',mod(t*tone+phi/(2*pi),1),'Normalized',(z-b(1))/amp);
                take=D.t>=origin-.200 & D.t<=origin+1.250;
                tx=D.t(take)-origin; zx=D.z(take);
                baseline=tx>=-.180 & tx<-.020;
                zx=(zx-mean(zx(baseline)))/R.CountsPerG;
                R.PositionExamples{pos,jf,rep}=struct('RecordedTime',tx,'RecordedG',zx, ...
                    'OffsetSeconds',D.t(pulses.OffIdx(k))-origin,'Fs',D.Fs,'Rep',rep, ...
                    'Position',pos,'FrequencyHz',f);
            end
        end
    end
end
