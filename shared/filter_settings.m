
function cfg = filter_settings()
% Shared DSP preprocessing configuration
% DSP team - CirCor Project

cfg.name = 'Butterworth';
cfg.lowHz = 25;
cfg.highHz = 400;
cfg.order = 6;

cfg.rippleDb = 0.5;
cfg.zeroPhase = true;
cfg.normalization = 'none';
cfg.expectedFs = 4000;
cfg.version = 'Working_Shared_v2';
end
