
clc;
clear;
close all;

%% STEP 1: Set folders

scriptFolder = fileparts(mfilename('fullpath'));
projectFolder = fileparts(scriptFolder);

dataFolder = fullfile(projectFolder, 'data', 'training_data');
sharedFolder = fullfile(projectFolder, 'shared');
resultsFolder = fullfile(projectFolder, 'results');

addpath(sharedFolder);

if ~exist(resultsFolder, 'dir')
    mkdir(resultsFolder);
end

%% STEP 2: Load manifest and filter

M = readtable(fullfile(sharedFolder, ...
    'recording_manifest_with_splits.csv'), ...
    'TextType','string');

cfg = filter_settings();

% Use training data with clear recording labels
validLabel = M.recording_murmur_label == "Present" | ...
             M.recording_murmur_label == "Absent";

validLocation = ismember(M.location, ...
    ["AV","PV","TV","MV"]);

M = M(M.split == "Train" & ...
      validLabel & validLocation, :);

% Use 10 to test the script first, then Inf for all rows
maxRecordings = Inf;
M = M(1:min(height(M), maxRecordings), :);

N = height(M);

fprintf('Recordings selected: %d\n', N);

%% STEP 3: Prepare feature arrays

% 5 FFT features for systole
% 5 FFT features for diastole
% 4 STFT features

F = NaN(N,14);

nSystole = zeros(N,1);
nDiastole = zeros(N,1);

bands = [25 100;
         100 200;
         200 400];

%% STEP 4: Process recordings

for i = 1:N

    wavFile = fullfile(dataFolder, M.wav_file(i));
    tsvFile = fullfile(dataFolder, M.tsv_file(i));

    if ~isfile(wavFile) || ~isfile(tsvFile)
        warning('Missing files: %s', M.recording_id(i));
        continue;
    end

    [x, fs] = audioread(wavFile);
    x = mean(x,2);

    % Apply selected filter to complete recording
    y = apply_selected_filter(x, fs, cfg);

    % Read annotations
    A = readmatrix(tsvFile, ...
        'FileType','text','Delimiter','\t');

    if size(A,2) < 3
        continue;
    end

    A = A(all(isfinite(A(:,1:3)),2),1:3);

    %% STEP 5: Calculate STFT

    winSamples = round(0.05*fs);
    overlapSamples = round(0.75*winSamples);

    [~, fSTFT, tSTFT, P] = spectrogram( ...
        y, hamming(winSamples), ...
        overlapSamples, 2048, fs, 'psd');

    totalBand = fSTFT >= 25 & fSTFT <= 400;
    targetBand = fSTFT >= 100 & fSTFT <= 200;

    totalPower = sum(P(totalBand,:),1);
    targetPower = sum(P(targetBand,:),1);

    stftPower = 100*targetPower ./ ...
        max(totalPower,eps);

    %% STEP 6: Analyze systole and diastole

    for region = 1:2

        if region == 1
            state = 2;
        else
            state = 4;
        end

        intervals = A(A(:,3) == state,1:2);

        fftResults = [];
        stftMeans = [];
        stftVariations = [];

        for j = 1:size(intervals,1)

            startTime = intervals(j,1);
            endTime = intervals(j,2);

            startSample = max(1, ...
                floor(startTime*fs)+1);

            endSample = min(length(y), ...
                ceil(endTime*fs));

            if endSample < startSample
                continue;
            end

            segment = y(startSample:endSample);

            if length(segment) < 0.06*fs
                continue;
            end

            segment = segment - mean(segment);

            if sum(segment.^2) < 1e-12
                continue;
            end

            %% STEP 7: Calculate FFT features

            L = length(segment);
            nfft = max(2048,2^nextpow2(L));

            [Pxx,f] = periodogram(segment, ...
                hamming(L), nfft, fs, 'psd');

            powers = zeros(1,3);

            for b = 1:3

                low = bands(b,1);
                high = bands(b,2);

                freqBand = [low; ...
                    f(f > low & f < high); high];

                psdBand = interp1(f,Pxx, ...
                    freqBand,'linear');

                powers(b) = trapz(freqBand,psdBand);

            end

            if sum(powers) <= 0
                continue;
            end

            percentages = 100*powers/sum(powers);

            idx = f >= 25 & f <= 400;

            freq = f(idx);
            psd = Pxx(idx);

            if sum(psd) <= 0
                continue;
            end

            centroid = sum(freq.*psd)/sum(psd);

            bandwidth = sqrt( ...
                sum((freq-centroid).^2.*psd)/sum(psd));

            fftResults(end+1,:) = ...
                [percentages centroid bandwidth];

            %% STEP 8: Calculate STFT features

            % Select windows fully inside this interval
            idxSTFT = tSTFT >= startTime+0.025 & ...
                      tSTFT <= endTime-0.025;

            values = stftPower(idxSTFT);
            values = values(isfinite(values));

            if ~isempty(values)

                stftMeans(end+1,1) = mean(values);

                if length(values) >= 2
                    stftVariations(end+1,1) = std(values);
                else
                    stftVariations(end+1,1) = NaN;
                end

            end

        end

        %% STEP 9: Store recording-level medians

        if region == 1

            if ~isempty(fftResults)
                F(i,1:5) = median(fftResults,1);
                nSystole(i) = size(fftResults,1);
            end

            if ~isempty(stftMeans)
                F(i,11) = median(stftMeans);
                F(i,12) = median( ...
                    stftVariations,'omitnan');
            end

        else

            if ~isempty(fftResults)
                F(i,6:10) = median(fftResults,1);
                nDiastole(i) = size(fftResults,1);
            end

            if ~isempty(stftMeans)
                F(i,13) = median(stftMeans);
                F(i,14) = median( ...
                    stftVariations,'omitnan');
            end

        end

    end

    if mod(i,25) == 0 || i == N
        fprintf('Processed %d of %d recordings\n',i,N);
    end

end

%% STEP 10: Create final table

featureNames = { ...
    'systole_band_25_100_pct', ...
    'systole_band_100_200_pct', ...
    'systole_band_200_400_pct', ...
    'systole_centroid_hz', ...
    'systole_bandwidth_hz', ...
    'diastole_band_25_100_pct', ...
    'diastole_band_100_200_pct', ...
    'diastole_band_200_400_pct', ...
    'diastole_centroid_hz', ...
    'diastole_bandwidth_hz', ...
    'systole_stft_power_pct', ...
    'systole_stft_variation', ...
    'diastole_stft_power_pct', ...
    'diastole_stft_variation'};

featuresTable = array2table(F, ...
    'VariableNames',featureNames);

info = table( ...
    M.patient_id, ...
    M.recording_id, ...
    M.location, ...
    M.recording_murmur_label, ...
    nSystole, nDiastole, ...
    'VariableNames', ...
    {'patient_id','recording_id','location', ...
     'murmur_label','n_systole','n_diastole'});

results = [info featuresTable];

%% STEP 11: Check missing features

missingRows = sum(any(isnan(F),2));

fprintf('\nTotal recordings: %d\n',N);
fprintf('Rows containing missing features: %d\n', ...
    missingRows);

%% STEP 12: Save CSV

outputFile = fullfile(resultsFolder, ...
    'frequency_features_train_filtered.csv');

writetable(results,outputFile);

fprintf('\nSaved: %s\n',outputFile);
