function Q=figure2_time_frequency(E,tone,timeLimitsMs)
%FIGURE2_TIME_FREQUENCY Observed-timestamp spectrum and windowed THD.
% 100 ms Hann windows every 5 ms; THD from harmonics 1-4 in each window.
    if nargin<3,timeLimitsMs=[-100 1100];end
    tc=(timeLimitsMs(1):5:timeLimitsMs(2))'/1000;f=(0:2:4.5*E.FrequencyHz).';
    t=E.RecordedTime;z=E.RecordedG;
    P=nan(numel(f),numel(tc));thd=nan(size(tc));coverage=zeros(size(tc));gaps=zeros(size(tc));
    valid=false(size(tc));window=.100;
    late=t>=.600 & t<.950;[steady,~]=harmonic_amplitudes(t(late),z(late),tone,[]);
    quiet=t>=-.180 & t<-.020;[noise,~]=harmonic_amplitudes(t(quiet),z(quiet),tone,[]);
    for k=1:numel(tc)
        use=t>=tc(k)-window/2 & t<tc(k)+window/2;
        ts=t(use)-tc(k);y=z(use);coverage(k)=numel(ts)/(E.Fs*window);
        if numel(ts)<2,continue;end
        gaps(k)=1000*max(diff(ts));
        if coverage(k)<.98 || gaps(k)>2,continue;end
        weight=.5*(1+cos(2*pi*ts/window));
        mu=sum(weight.*y)/sum(weight);
        amp=nufft(weight.*(y-mu),ts,f)/sum(weight);
        P(:,k)=abs(amp).^2;valid(k)=true;
        if tc(k)>=.050 && tc(k)<=E.OffsetSeconds-.050
            [a,~]=harmonic_amplitudes(ts,y,tone,weight);
            if a(1)>max(5*noise(1),.1*steady(1))
                thd(k)=100*norm(a(2:4))/a(1);
            end
        end
    end
    refT=tc>=.600 & tc<.950 & valid;
    refF=abs(f-E.FrequencyHz)<=5;
    reference=median(max(P(refF,refT),[],1),'omitnan');
    Q=struct('Position',E.Position,'Rep',E.Rep,'CarrierHz',tone,'NominalHz',E.FrequencyHz, ...
        'TimeMs',1000*tc,'FrequencyHz',f,'RelativePowerDb',10*log10(P/reference), ...
        'THDPercent',thd,'Coverage',coverage,'MaxGapMs',gaps,'Valid',valid, ...
        'LateTHDPercent',100*norm(steady(2:4))/steady(1), ...
        'SteadyFundamentalG',steady(1));
end
function [a,b]=harmonic_amplitudes(t,y,f,w)
    M=[ones(size(t)) cos(2*pi*t*f*(1:4)) sin(2*pi*t*f*(1:4))];
    if isempty(w),b=M\y;else,root=sqrt(w);b=(M.*root)\(y.*root);end
    a=hypot(b(2:5),b(6:9));
end
