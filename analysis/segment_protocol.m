function [trains, pulses] = segment_protocol(D)
%SEGMENT_PROTOCOL Find the 105 calibration bursts and 60 burst trains in one file.
    toleranceMs = 2;
    edge = diff([false;D.ttl(:);false]); on = find(edge==1); off = find(edge==-1);
    complete = off<=numel(D.t); on = on(complete); off = off(complete);
    duration = (D.t(off)-D.t(on))*1000;
    gap = D.t(on(2:end))-D.t(off(1:end-1)); first = find(gap>1.5,1)+1;
    real = (first:numel(on)).'; bits = duration(real)>=10 & duration(real)<50;
    real = real(~bits); calibration = duration(real)>500;
    assert(sum(calibration)==105,'Expected 105 calibration bursts; found %d.',sum(calibration));
    idx = real(calibration);
    pulses = table(on(idx),off(idx),duration(idx),'VariableNames',{'OnIdx','OffIdx','DurationMs'});
    short = real(~calibration); new = [true;diff(D.t(on(short)))>.8];
    starts = find(new); ends = [starts(2:end)-1;numel(short)]; sizes = ends-starts+1;
    keep = sizes>=2; starts = starts(keep); ends = ends(keep); sizes = sizes(keep);
    assert(numel(starts)==60 && all(sizes==6),'Expected 60 trains of six bursts.');
    pots = [3 18 35]; gaps = [27.5 33.35 66.67 167]; trains = struct([]);
    for k = 1:60
        idx = short(starts(k):ends(k)); p = floor((k-1)/20)+1;
        j = floor(mod(k-1,20)/5)+1; rep = mod(k-1,5)+1;
        assert(abs(median(diff(D.t(on(idx)))*1000-100)-gaps(j))<2,'Train %d does not match its protocol gap.',k);
        fifthDuration = duration(idx(5)); actualGap = (D.t(on(idx(6)))-D.t(off(idx(5))))*1000;
        trains(k).Pot = pots(p); trains(k).GapMs = gaps(j); trains(k).Rep = rep;
        trains(k).OnIdx = on(idx); trains(k).OffIdx = off(idx);
        trains(k).TimingValid = abs(fifthDuration-100)<=toleranceMs && abs(actualGap-gaps(j))<=toleranceMs;
        trains(k).Burst5DurationMs = fifthDuration; trains(k).ActualGapMs = actualGap;
    end
end
