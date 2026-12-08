%% DSP project - Train-only sensitivity check for flagged recordings
% Requires time_features.csv and recording_manifest_with_splits.csv.
% Does not modify the source files or use held-out validation/test data.
clc; clear;
[f1,p1] = uigetfile('*.csv','Select time_features.csv');
if isequal(f1,0), error('No feature file selected'); end
[f2,p2] = uigetfile('*.csv','Select recording_manifest_with_splits.csv');
if isequal(f2,0), error('No manifest selected'); end
F = readtable(fullfile(p1,f1),'TextType','string');
M = readtable(fullfile(p2,f2),'TextType','string');
D = innerjoin(F,M(:,{'recording_id','split','recording_murmur_label'}),'Keys','recording_id');
D = D(D.split == "Train" & (D.recording_murmur_label == "Present" | D.recording_murmur_label == "Absent"),:);
flagged = ["85087_TV";"85226_TV";"68711_PV"];
featureNames = ["systole_rms";"diastole_rms";"systole_energy";"diastole_energy";"mean_s1_duration_s";"mean_s2_duration_s";"envelope_feature"];
labels = ["Absent";"Present"];
feature = strings(0,1); label = strings(0,1);
n_before = zeros(0,1); n_after = zeros(0,1);
median_before = zeros(0,1); median_after = zeros(0,1); percent_change = zeros(0,1);
for i=1:numel(featureNames)
    featureName = featureNames(i);
    for k=1:numel(labels)
        x = D(D.recording_murmur_label == labels(k),:);
        z = x(~ismember(x.recording_id,flagged),:);
        old = median(x.(char(featureName)),'omitnan');
        new = median(z.(char(featureName)),'omitnan');
        feature(end+1,1) = featureName;
        label(end+1,1) = labels(k);
        n_before(end+1,1) = height(x);
        n_after(end+1,1) = height(z);
        median_before(end+1,1) = old;
        median_after(end+1,1) = new;
        percent_change(end+1,1) = 100*(new-old)/max(abs(old),eps);
    end
end
R = table(feature,label,n_before,n_after,median_before,median_after,percent_change);
out = fullfile(p1,'Train_Sensitivity_Comparison.csv');
writetable(R,out);
disp(R);
fprintf('\nSaved %s\n',out);
fprintf('This is an exploratory sensitivity check; original feature rows remain unchanged.\n');
