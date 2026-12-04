function displacementUm = harmonic_displacement_um(coefficients, carrierHz, accelerationScale)
%HARMONIC_DISPLACEMENT_UM Peak-to-peak displacement over one carrier cycle.
% Coefficients are ordered as constant, cosines, and sines.
% accelerationScale converts input acceleration to m/s^2.
    harmonics = (numel(coefficients)-1)/2;
    order = 1:harmonics;
    phase = (0:4095)'*2*pi/4096;
    omegaSquared = (2*pi*carrierHz*order').^2;
    cosine = coefficients(2:1+harmonics)./omegaSquared;
    sine = coefficients(2+harmonics:end)./omegaSquared;
    displacement = -(cos(phase*order)*cosine + sin(phase*order)*sine)*accelerationScale*1e6;
    displacementUm = max(displacement)-min(displacement);
end
