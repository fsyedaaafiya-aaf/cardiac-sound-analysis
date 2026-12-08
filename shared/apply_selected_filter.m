function y = apply_selected_filter(x, Fs, cfg)
% Apply common CirCor preprocessing. Requires Signal Processing Toolbox.
% Preserve signal scale; no per-recording normalization.
% Usage: cfg=filter_settings(); y=apply_selected_filter(x,Fs,cfg);
if nargin < 3 || isempty(cfg)
    cfg = filter_settings();
end
if Fs ~= cfg.expectedFs
    error('Unexpected sampling frequency: %d Hz (expected %d).', Fs, cfg.expectedFs);
end
if isempty(x) || any(~isfinite(x(:)))
    error('Input must contain finite signal samples.');
end
if size(x,2) > 1
    x = mean(x,2);
end
x = double(x(:));
Wn = [cfg.lowHz cfg.highHz]/(Fs/2);
if ~(Wn(1)>0 && Wn(2)<1 && Wn(1)<Wn(2))
    error('Invalid cutoff frequencies.');
end
switch lower(cfg.name)
    case 'butterworth'
        [z,p,k] = butter(cfg.order,Wn,'bandpass');
        [sos,g] = zp2sos(z,p,k);
    case 'chebyshev'
        [z,p,k] = cheby1(cfg.order,cfg.rippleDb,Wn,'bandpass');
        [sos,g] = zp2sos(z,p,k);
    case 'fir'
        b = fir1(cfg.order,Wn,'bandpass',hamming(cfg.order+1));
        a = 1;
    otherwise
        error('Unknown filter type: %s',cfg.name);
end
if strcmpi(cfg.name,'fir')
    if cfg.zeroPhase
        y = filtfilt(b,a,x);
    else
        y = filter(b,a,x);
    end
else
    % SOS form for numerically stable IIR filtering.
    if cfg.zeroPhase
        y = filtfilt(sos,g,x);
    else
        y = sosfilt(sos,x)*g;
    end
end
y = y(:);
end
