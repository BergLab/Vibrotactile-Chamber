function cycle=phase_bin_cycle(wave)
%PHASE_BIN_CYCLE Mean normalized acceleration in 16 bins of carrier phase.
    indices=min(16,floor(wave.Phase*16)+1);
    cycle=accumarray(indices(:),wave.Normalized(:),[16 1],@mean,NaN);
end
