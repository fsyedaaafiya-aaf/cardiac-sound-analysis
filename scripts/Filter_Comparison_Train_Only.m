%% DSP project - Phase 2 FIR/IIR Filter Comparison
% Requires Signal Processing Toolbox. Save this file together with
% apply_selected_filter.m and filter_settings.m in the same folder.
clc; clear; close all;

[fn,fp] = uigetfile('*.csv','Choose recording_manifest_with_splits.csv');
if isequal(fn,0), error('Manifest not selected'); end
T = readtable(fullfile(fp,fn),'TextType','string');
folder = uigetdir(pwd,'Choose extracted CirCor training_data folder');
if isequal(folder,0), error('Dataset folder not selected'); end

% Use TRAIN recordings only: do not tune preprocessing on the test set.
% Use a limited, reproducible sample for rapid comparison.
% Results are preliminary; expand to multiple patients and locations later.
T = T(T.annotation_available == 1 & ...
    (T.recording_murmur_label == "Present" | T.recording_murmur_label == "Absent"),:);
T = T(T.split == "Train", :);
T = sortrows(T,'recording_id');
sel = unique(round(linspace(1,height(T),min(16,height(T)))));
T = T(sel,:);

names = ["Butterworth";"Butterworth";"Butterworth";"Butterworth"; ...
         "Chebyshev";"Chebyshev";"FIR";"FIR"];
lows   = [20;25;25;25;25;25;20;25];
highs  = [400;400;400;400;400;400;400;400];
orders = [4;2;4;6;2;4;100;100];
C = table(names,lows,highs,orders,'VariableNames', ...
    {'Filter','LowHz','HighHz','Order'});

recordIDs = strings(0,1);
filterName = strings(0,1);
lowHz = []; highHz = []; filterOrder = [];
passRetention = []; stopReductionDb = []; rmsRatio = [];

for r = 1:height(T)
    wav = fullfile(folder,char(T.wav_file(r)));
    if ~isfile(wav)
        fprintf('Skipping missing WAV: %s\n',wav); continue;
    end
    [x,Fs] = audioread(wav);
    if Fs ~= 4000, fprintf('Skipping unexpected Fs for %s\n',T.recording_id(r));continue;end
    if size(x,2)>1, x=mean(x,2); end
    x=double(x(:));
    % Compare energies based on raw reference frequency bands.
    N=length(x);
    X=fft(x);
    f=(0:N-1)'*Fs/N;
    % Count bins on both sides of the spectrum.
    passMask=(f>=25 & f<=400) | (f>=Fs-400 & f<=Fs-25);
    stopMask=(f>=600 & f<=Fs-600);
    basePass=sum(abs(X(passMask)).^2)+eps;
    baseStop=sum(abs(X(stopMask)).^2)+eps;
    for j=1:height(C)
        cfg=filter_settings();
        cfg.name=char(C.Filter(j)); cfg.lowHz=C.LowHz(j);
        cfg.highHz=C.HighHz(j); cfg.order=C.Order(j);
        try
            y=apply_selected_filter(x,Fs,cfg);
            Y=fft(y);
            p=sum(abs(Y(passMask)).^2)+eps;
            s=sum(abs(Y(stopMask)).^2)+eps;
            recordIDs(end+1,1)=T.recording_id(r);
            filterName(end+1,1)=C.Filter(j);
            lowHz(end+1,1)=C.LowHz(j);
            highHz(end+1,1)=C.HighHz(j);
            filterOrder(end+1,1)=C.Order(j);
            passRetention(end+1,1)=p/basePass;
            stopReductionDb(end+1,1)=10*log10(baseStop/s);
            rmsRatio(end+1,1)=rms(y)/(rms(x)+eps);
        catch ME
            fprintf('Failed %s order %d: %s\n',C.Filter(j),C.Order(j),ME.message);
        end
    end
end
R=table(recordIDs,filterName,lowHz,highHz,filterOrder, ...
        passRetention,stopReductionDb,rmsRatio);
if isempty(R), error('No usable results. Check paths and toolbox.'); end
writetable(R,'Filter_Results_Train_Only.csv');

S=table('Size',[height(C) 7], ...
 'VariableTypes',{'string','double','double','double','double','double','double'}, ...
 'VariableNames',{'Filter','LowHz','HighHz','Order', ...
 'MedianPassRetention','MedianStopReductionDb','MedianRmsRatio'});
for j=1:height(C)
    ix=(R.filterName == C.Filter(j) & R.lowHz == C.LowHz(j) & ...
        R.highHz == C.HighHz(j) & R.filterOrder == C.Order(j));
    S.Filter(j)=C.Filter(j); S.LowHz(j)=C.LowHz(j);
    S.HighHz(j)=C.HighHz(j); S.Order(j)=C.Order(j);
    if any(ix)
       S.MedianPassRetention(j)=median(R.passRetention(ix));
       S.MedianStopReductionDb(j)=median(R.stopReductionDb(ix));
       S.MedianRmsRatio(j)=median(R.rmsRatio(ix));
    else
       S.MedianPassRetention(j)=NaN;
       S.MedianStopReductionDb(j)=NaN;
       S.MedianRmsRatio(j)=NaN;
    end
end
writetable(S,'Filter_Summary_Train_Only.csv');
disp(S);

% Show one example of the common preliminary processing.
[x,Fs] = audioread(fullfile(folder,char(T.wav_file(1))));
cfg=filter_settings(); y=apply_selected_filter(x,Fs,cfg);
t=(0:length(y)-1)/Fs;
figure('Name','Preliminary PCG Filtering');
plot(t,x(1:length(y))); hold on; plot(t,y);
legend('Raw','Provisional filtered'); xlabel('Time (s)');
ylabel('Amplitude'); title('Before/after PCG filtering'); grid on;

fprintf('\nSaved Filter_Results_Train_Only.csv and Filter_Summary_Train_Only.csv\n');
fprintf('PROVISIONAL shared configuration: %s %d-%d Hz order %d, zero-phase, no normalization.\n', ...
    cfg.name,cfg.lowHz,cfg.highHz,cfg.order);
