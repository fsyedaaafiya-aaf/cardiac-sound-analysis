%% CEN/BME464 DSP Project - DSP project
% Phase 2/3: Extract time-domain features with shared Butterworth filtering
% Files needed in the same folder: filter_settings.m, apply_selected_filter.m
% Requires Signal Processing Toolbox (filtfilt, hilbert).
clc; clear; close all;

[manifestName, manifestDir] = uigetfile('*.csv', ...
    'Select recording_manifest_with_splits.csv');
if isequal(manifestName,0), error('Manifest not selected.'); end
T = readtable(fullfile(manifestDir,manifestName), 'TextType','string');

dataDir = uigetdir(pwd, 'Select the CirCor training_data folder');
if isequal(dataDir,0), error('Dataset folder not selected.'); end

% Re-use exactly the configuration shared with DSP project.
cfg = filter_settings();
fprintf('Filter: %s, %d-%d Hz, order %d, zeroPhase=%d\n', ...
    cfg.name,cfg.lowHz,cfg.highHz,cfg.order,cfg.zeroPhase);

n = height(T);
recording_id = strings(n,1);
systole_rms = nan(n,1);
diastole_rms = nan(n,1);
systole_energy = nan(n,1);
diastole_energy = nan(n,1);
mean_s1_duration_s = nan(n,1);
mean_s2_duration_s = nan(n,1);
envelope_feature = nan(n,1);
valid = false(n,1);

for i = 1:n
    recording_id(i) = T.recording_id(i);
    wavPath = fullfile(dataDir, T.wav_file(i));
    tsvPath = fullfile(dataDir, T.tsv_file(i));
    if ~isfile(wavPath) || ~isfile(tsvPath)
        fprintf('Skipping missing files: %s\n',recording_id(i));
        continue
    end
    try
        [x,Fs] = audioread(wavPath);
        if Fs ~= 4000, error('Unexpected sample rate.'); end
        y = apply_selected_filter(x,Fs,cfg);
        A = readmatrix(tsvPath, 'FileType','text', 'Delimiter','\t');
        if size(A,2)<3, error('Annotation must have 3 columns.'); end
        A=A(:,1:3); % start time, end time, state code
        A=A(all(isfinite(A),2),:);
        % Per-segment features; use the mean across annotated intervals.
        sr=[]; dr=[]; se=[]; de=[]; s1d=[]; s2d=[]; sae=[]; dae=[];
        envelope=abs(hilbert(y));
        for k=1:size(A,1)
            t0=A(k,1); t1=A(k,2); state=A(k,3);
            if t1<=t0, continue; end
            first=max(1,ceil(t0*Fs)+1);
            last=min(length(y),floor(t1*Fs));
            if last<first, continue; end
            segment=y(first:last);
            duration=(last-first+1)/Fs;
            switch state
                case 1 % S1
                    s1d(end+1,1)=duration;
                case 2 % Systole
                    sr(end+1,1)=sqrt(mean(segment.^2));
                    se(end+1,1)=sum(segment.^2)/Fs;
                    sae(end+1,1)=mean(envelope(first:last));
                case 3 % S2
                    s2d(end+1,1)=duration;
                case 4 % Diastole
                    dr(end+1,1)=sqrt(mean(segment.^2));
                    de(end+1,1)=sum(segment.^2)/Fs;
                    dae(end+1,1)=mean(envelope(first:last));
            end
        end
        % Require each type for a complete comparable feature row.
        if isempty(sr) || isempty(dr) || isempty(s1d) || isempty(s2d)
            fprintf('Skipping incomplete annotations: %s\n',recording_id(i));
            continue
        end
        systole_rms(i)=mean(sr);
        diastole_rms(i)=mean(dr);
        systole_energy(i)=mean(se);
        diastole_energy(i)=mean(de);
        mean_s1_duration_s(i)=mean(s1d);
        mean_s2_duration_s(i)=mean(s2d);
        % Systolic vs diastolic mean Hilbert envelope (dimensionless).
        envelope_feature(i)=mean(sae)/(mean(dae)+eps);
        valid(i)=true;
        if ~any(valid(1:i-1))
            % First successful recording: report figures.
            if size(x,2)>1, x=mean(x,2); end
            time=(0:length(y)-1)'/Fs;
            figure('Name','Raw vs filtered PCG');
            plot(time,x,'Color',[0.25 0.45 0.8]); hold on
            plot(time,y,'Color',[0.9 0.35 0.2]);
            xlabel('Time (s)'); ylabel('Amplitude'); grid on
            legend('Raw','Filtered'); title('PCG before and after filtering');
            figure('Name','Annotated filtered PCG');
            plot(time,y,'k'); hold on
            yr=ylim;
            colors=[0.9 0.2 0.2; 0.95 0.65 0.1; 0.2 0.7 0.3; 0.45 0.35 0.8];
            for k=1:size(A,1)
                s=A(k,3);
                if ismember(s,1:4)
                    patch([A(k,1) A(k,2) A(k,2) A(k,1)], ...
                        [yr(1) yr(1) yr(2) yr(2)], colors(s,:), ...
                        'FaceAlpha',0.1,'EdgeColor','none','HandleVisibility','off');
                end
            end
            xlabel('Time (s)'); ylabel('Filtered amplitude'); grid on
            title('Annotated PCG: 1=S1, 2=Systole, 3=S2, 4=Diastole');
        end
    catch ME
        fprintf('Skipping %s: %s\n',recording_id(i),ME.message);
    end
    if mod(i,200)==0, fprintf('Processed %d/%d rows\n',i,n); end
end

features=table(recording_id(valid),systole_rms(valid), ...
    diastole_rms(valid),systole_energy(valid),diastole_energy(valid), ...
    mean_s1_duration_s(valid),mean_s2_duration_s(valid), ...
    envelope_feature(valid), ...
    'VariableNames',{'recording_id','systole_rms','diastole_rms', ...
    'systole_energy','diastole_energy','mean_s1_duration_s', ...
    'mean_s2_duration_s','envelope_feature'});

outPath=fullfile(fileparts(mfilename('fullpath')),'time_features.csv');
writetable(features,outPath);
fprintf('\nSUCCESS: %d/%d recordings exported to:\n%s\n', ...
    height(features),n,outPath);
if height(features)>0, disp(features(1:min(5,height(features)),:)); end
