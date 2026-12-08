%% Verifies data contracts and frozen rule; does NOT tune any thresholds.
clear;clc;
root=fileparts(fileparts(mfilename('fullpath')));
addpath(fullfile(root,'shared'));
M=readtable(fullfile(root,'shared','recording_manifest_with_splits.csv'),'TextType','string');
F=readtable(fullfile(root,'results','time_features.csv'),'TextType','string');
assert(height(M)==3163 && height(F)==3162,'Unexpected manifest/time feature size');
assert(numel(unique(string(M.recording_id)))==height(M),'Duplicate manifest IDs');
assert(numel(unique(string(F.recording_id)))==height(F),'Duplicate time feature IDs');
missing=setdiff(string(M.recording_id),string(F.recording_id));
assert(isequal(missing,"50782_MV_1"),'Unexpected missing time features');
assert(all(isfinite(F{:,2:end}),'all'),'Invalid time-domain numeric values');
splits={'train','val','test'}; names={'Train','Validation','Test'};
patientSets=cell(3,1);
for k=1:3
 D=readtable(fullfile(root,'results',['combined_dsp_' splits{k} '.csv']),'TextType','string');
 assert(numel(unique(string(D.recording_id)))==height(D),'Duplicate combined recording IDs');
 assert(all(ismember(string(D.recording_id),string(F.recording_id))), 'Combined features contain missing time IDs');
 assert(all(isfinite(D{:,7:end}),'all'),'Non-finite combined features');
 patientSets{k}=unique(string(D.patient_id));
 fprintf('%s: %d recordings, %d patients\n',names{k},height(D),numel(patientSets{k}));
end
for i=1:3
 for j=i+1:3
  assert(isempty(intersect(patientSets{i},patientSets{j})),'Patient leakage between splits');
 end
end
D=readtable(fullfile(root,'results','combined_dsp_val.csv'),'TextType','string');
R=predict_patient_mean_envelope(D,mean_envelope_rule_settings());
% Verify patient-label consistency against participant metadata.
for k=1:height(R)
 im=find(string(M.patient_id)==string(R.patient_id(k)));
 labels=unique(string(M.patient_murmur_label(im)));
 assert(numel(labels)==1 && ismember(labels, ["Present","Absent"]), 'Invalid reference patient labels');
 assert(R.actual_murmur(k)==(labels=="Present"),'Patient reference label disagreement');
end
TP=sum(R.predicted_murmur & R.actual_murmur);
TN=sum(~R.predicted_murmur & ~R.actual_murmur);
FP=sum(R.predicted_murmur & ~R.actual_murmur);
FN=sum(~R.predicted_murmur & R.actual_murmur);
assert(height(R)==131 && TP==20 && TN==101 && FP==3 && FN==7, ...
    'Validation patient predictions differ from archived experiment.');
fprintf('PASS: 131 Validation patients, TP=%d TN=%d FP=%d FN=%d\n',TP,TN,FP,FN);
fprintf('PASS: No patient overlap; manifest labels verified; no Test tuning.\n');
