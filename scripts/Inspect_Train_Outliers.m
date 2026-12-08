%% CEN/BME464 - DSP project: targeted train-only PCG quality audit
% Place beside updated apply_selected_filter.m and filter_settings.m.
% Requires Signal Processing Toolbox. No recording is removed automatically.
clc; close all;
[mf,mp] = uigetfile('*.csv','Choose recording_manifest_with_splits.csv');
if isequal(mf,0), error('Manifest not selected.'); end
T = readtable(fullfile(mp,mf),'TextType','string');
dataDir = uigetdir(pwd,'Select CirCor training_data folder');
if isequal(dataDir,0), error('Data folder not selected.'); end
cfg = filter_settings();
assert(strcmpi(cfg.name,'Butterworth') && cfg.lowHz==25 && ...
       cfg.highHz==400 && cfg.order==6 && cfg.zeroPhase && ...
       strcmpi(cfg.normalization,'none') && cfg.expectedFs==4000, ...
       'Check that the updated order-6 filter_settings.m is on the MATLAB path.');

ids = ["85087_TV","85226_TV","68711_PV"];
recording_id = strings(0,1); split = strings(0,1);
raw_peak = []; filtered_peak = []; raw_rms = []; filtered_rms = [];
raw_near_limit_pct = []; filtered_above_one_pct = [];
raw_99pct_abs = []; filtered_99pct_abs = [];

for ii = 1:numel(ids)
    k = find(T.recording_id==ids(ii),1);
    if isempty(k)
        fprintf('Not in manifest: %s\n',ids(ii)); continue;
    end
    if T.split(k) ~= "Train"
        fprintf('NOT TRAIN, skipped to protect held-out data: %s (%s)\n',ids(ii),T.split(k));
        continue;
    end
    wav = fullfile(dataDir,T.wav_file(k));
    if ~isfile(wav)
        fprintf('WAV missing: %s\n',wav); continue;
    end
    [x,Fs] = audioread(wav);
    if size(x,2)>1, x=mean(x,2); end
    if Fs~=4000, fprintf('Unexpected Fs for %s; skipped\n',ids(ii)); continue; end
    x=double(x(:));
    y=apply_selected_filter(x,Fs,cfg);
    recording_id(end+1,1)=ids(ii);
    split(end+1,1)=T.split(k);
    raw_peak(end+1,1)=max(abs(x));
    filtered_peak(end+1,1)=max(abs(y));
    raw_rms(end+1,1)=sqrt(mean(x.^2));
    filtered_rms(end+1,1)=sqrt(mean(y.^2));
    raw_near_limit_pct(end+1,1)=100*mean(abs(x)>=0.999);
    filtered_above_one_pct(end+1,1)=100*mean(abs(y)>1);
    raw_99pct_abs(end+1,1)=prctile(abs(x),99);
    filtered_99pct_abs(end+1,1)=prctile(abs(y),99);

    t=(0:numel(x)-1)'/Fs;
    fig=figure('Name',char(ids(ii)),'Color','w');
    subplot(2,1,1);
    plot(t,x,'Color',[0.17 0.4 0.8]); hold on;
    plot(t,y,'Color',[0.9 0.3 0.15]);
    ylabel('Amplitude'); xlabel('Time (s)'); grid on;
    title(sprintf('%s: full recording',ids(ii)));
    legend('Raw','Filtered');
    [~,maxIdx]=max(abs(y));
    tcenter=t(maxIdx); a=max(0,tcenter-0.3); b=min(t(end),tcenter+0.3);
    subplot(2,1,2);
    plot(t,x,'Color',[0.17 0.4 0.8]); hold on;
    plot(t,y,'Color',[0.9 0.3 0.15]);
    xlim([a,b]); ylabel('Amplitude'); xlabel('Time (s)'); grid on;
    title('Zoom around largest filtered peak');
    saveas(fig,fullfile(fileparts(mfilename('fullpath')), ...
        char(ids(ii)+"_quality_check.png")));
end

results=table(recording_id,split,raw_peak,filtered_peak,raw_rms, ...
    filtered_rms,raw_near_limit_pct,filtered_above_one_pct, ...
    raw_99pct_abs,filtered_99pct_abs);
out=fullfile(fileparts(mfilename('fullpath')),'Train_Outlier_Quality_Check.csv');
writetable(results,out);
disp(results);
fprintf('Saved %s\n',out);
fprintf(['IMPORTANT: Near-limit samples suggest possible clipping, but do not prove it.\n' ...
 'Filtered peaks above one can be due to filter overshoot. Do not remove records automatically.\n']);
