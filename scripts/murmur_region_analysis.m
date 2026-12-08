
clc;
clear;
close all;

%% STEP 1: Set folders

scriptFolder = fileparts(mfilename('fullpath'));
projectFolder = fileparts(scriptFolder);

dataFolder = fullfile(projectFolder, 'data', 'training_data');
sharedFolder = fullfile(projectFolder,'shared');
resultsFolder = fullfile(projectFolder,'results');

addpath(sharedFolder);

%% STEP 2: Select recording

recordingID = '13918_TV';

wavFile = fullfile(dataFolder, ...
    [recordingID '.wav']);

tsvFile = fullfile(dataFolder, ...
    [recordingID '.tsv']);

[x,fs] = audioread(wavFile);
x = mean(x,2);

cfg = filter_settings();
y = apply_selected_filter(x,fs,cfg);

A = readmatrix(tsvFile, ...
    'FileType','text','Delimiter','\t');

A = A(all(isfinite(A(:,1:3)),2),1:3);

t = (0:length(y)-1)/fs;

%% STEP 3: Find systolic intervals

systole = A(A(:,3)==2,1:2);

n = size(systole,1);

bandPower = NaN(n,1);

%% STEP 4: Calculate power for each interval

for i = 1:n

    startSample = max(1, ...
        floor(systole(i,1)*fs)+1);

    endSample = min(length(y), ...
        ceil(systole(i,2)*fs));

    if endSample < startSample
        continue;
    end

    segment = y(startSample:endSample);

    if length(segment) < 0.06*fs
        continue;
    end

    segment = segment-mean(segment);

    if sum(segment.^2) < 1e-12
        continue;
    end

    L = length(segment);
    nfft = max(2048,2^nextpow2(L));

    [Pxx,f] = periodogram(segment, ...
        hamming(L),nfft,fs,'psd');

    % Total energy within 25-400 Hz
    fTotal = [25; f(f>25 & f<400); 400];

    pTotal = interp1(f,Pxx,fTotal);
    totalPower = trapz(fTotal,pTotal);

    % Energy within 100-200 Hz
    fBand = [100; f(f>100 & f<200); 200];

    pBand = interp1(f,Pxx,fBand);
    selectedPower = trapz(fBand,pBand);

    if totalPower > 0
        bandPower(i) = ...
            100*selectedPower/totalPower;
    end

end

%% STEP 5: Find unusually high-power intervals

valid = isfinite(bandPower);

values = bandPower(valid);

assert(~isempty(values), ...
    'No valid systolic intervals found');

baseline = median(values);

% Median absolute deviation
MADvalue = median(abs(values-baseline));

% Relative threshold within this recording
threshold = baseline+1.5*MADvalue;

candidate = valid & bandPower > threshold;

fprintf('Recording: %s\n',recordingID);
fprintf('Valid systolic intervals: %d\n',sum(valid));

fprintf('Median systolic band power: %.2f %%\n', ...
    baseline);

fprintf('Candidate threshold: %.2f %%\n',threshold);

fprintf('Highlighted intervals: %d\n',sum(candidate));

%% STEP 6: Calculate spectrogram

win = round(0.05*fs);
overlap = round(0.75*win);

[~,fSTFT,tSTFT,P] = spectrogram( ...
    y,hamming(win),overlap,2048,fs,'psd');

%% STEP 7: Plot filtered waveform

figure('Position',[100 100 1100 750]);

subplot(2,1,1);

plot(t,y,'k');
hold on;

yl = ylim;

for i = 1:n

    if candidate(i)

        a = systole(i,1);
        b = systole(i,2);

        patch([a b b a], ...
            [yl(1) yl(1) yl(2) yl(2)], ...
            [1 0.7 0.2], ...
            'FaceAlpha',0.3, ...
            'EdgeColor','none');

    end

end

xlabel('Time (s)');
ylabel('Amplitude');

title('Filtered Heart Sound - Candidate Systolic Regions');
grid on;

%% STEP 8: Plot spectrogram

subplot(2,1,2);

imagesc(tSTFT,fSTFT, ...
    10*log10(P+eps));

axis xy;
ylim([25 400]);

hold on;

for i = 1:n

    if candidate(i)

        xline(systole(i,1),'r--');
        xline(systole(i,2),'r--');

    end

end

xlabel('Time (s)');
ylabel('Frequency (Hz)');

title('STFT Spectrogram - Candidate Region Boundaries');

colorbar;

%% STEP 9: Save figure

exportgraphics(gcf,fullfile(resultsFolder, ...
    'murmur_candidate_regions.png'), ...
    'Resolution',300);

%% STEP 10: Save interval measurements

intervalNumber = (1:n)';

results = table(intervalNumber, ...
    systole(:,1),systole(:,2), ...
    bandPower,candidate, ...
    'VariableNames', ...
    {'Interval','StartTime','EndTime', ...
     'BandPowerPct','CandidateRegion'});

disp(' ');
disp('SYSTOLIC INTERVAL ANALYSIS');
disp(results);

writetable(results,fullfile(resultsFolder, ...
    'murmur_region_features.csv'));

disp('Murmur-region characterization completed.');
