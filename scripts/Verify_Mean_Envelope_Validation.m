%% CEN/BME464 - Verify frozen exploratory patient-level rule on Validation
% This script DOES NOT load Test and DOES NOT tune the threshold.
clc; clear; close all;
[filename, folder] = uigetfile('*.csv','Select combined_dsp_val.csv');
if isequal(filename,0), error('Validation CSV was not selected.'); end
assert(strcmp(filename,'combined_dsp_val.csv'), ...
    'Choose combined_dsp_val.csv only; do not select Test.');
D = readtable(fullfile(folder,filename),'TextType','string');
cfg = mean_envelope_rule_settings();
R = predict_patient_mean_envelope(D,cfg);
assert(ismember('actual_murmur',R.Properties.VariableNames), ...
    'Validation file needs murmur_label for metrics.');
y = R.actual_murmur;
p = R.predicted_murmur;
TP=sum(p & y); TN=sum(~p & ~y); FP=sum(p & ~y); FN=sum(~p & y);
accuracy=100*(TP+TN)/height(R);
sensitivity=100*TP/max(TP+FN,1);
specificity=100*TN/max(TN+FP,1);
precision=100*TP/max(TP+FP,1);
F1=100*2*TP/max(2*TP+FP+FN,1);
balanced=(sensitivity+specificity)/2;
fprintf('\nExploratory Validation only (NOT Test)\n');
fprintf('Patients: %d, TP=%d TN=%d FP=%d FN=%d\n', ...
    height(R),TP,TN,FP,FN);
fprintf('Threshold: %.14f; aggregation: %s\n', ...
    cfg.threshold,cfg.aggregation);
fprintf('Accuracy: %.2f%% | Sensitivity: %.2f%% | Specificity: %.2f%%\n', ...
    accuracy,sensitivity,specificity);
fprintf('Precision: %.2f%% | F1: %.2f%% | Balanced accuracy: %.2f%%\n', ...
    precision,F1,balanced);
outFolder=fileparts(mfilename('fullpath'));
if isempty(outFolder),outFolder=pwd;end
writetable(R,fullfile(outFolder,'Mean_Envelope_Validation_Predictions.csv'));
summary=table(height(R),TP,TN,FP,FN,accuracy,sensitivity,specificity, ...
    precision,F1,balanced,'VariableNames',{'Patients','TP','TN','FP','FN', ...
    'Accuracy','Sensitivity','Specificity','Precision','F1','BalancedAccuracy'});
writetable(summary,fullfile(outFolder,'Mean_Envelope_Validation_Summary.csv'));
% Regression check against previously reported exploratory results.
if height(R)==131
    assert(TP==20 && TN==101 && FP==3 && FN==7, ...
        'Results differ from prior experiment: check data, filters and IDs.');
end
fprintf('Saved patient predictions and summary CSVs.\n');
