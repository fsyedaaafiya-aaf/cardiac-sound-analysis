function results = predict_patient_mean_envelope(recordings, cfg)
% PREDICT_PATIENT_MEAN_ENVELOPE  DSP-based patient decision rule.
% INPUT: table with patient_id, recording_id, envelope_feature; optional
%        murmur_label for evaluation. Supply all available valid recordings
%        belonging to each patient. Each recording contributes equally.
% OUTPUT: table of patient scores and predicted Murmur/Normal labels.
% EXAMPLE:
%   cfg = mean_envelope_rule_settings();
%   R = predict_patient_mean_envelope(readtable('combined_dsp_val.csv', ...
%       'TextType','string'), cfg);
if nargin < 2 || isempty(cfg)
    cfg = mean_envelope_rule_settings();
end
req = {'patient_id','recording_id','envelope_feature'};
assert(istable(recordings), 'Input must be a MATLAB table.');
assert(all(ismember(req, recordings.Properties.VariableNames)), ...
    'Missing required patient_id, recording_id or envelope_feature column.');
assert(height(recordings)>0, 'No recordings were provided.');
ids = string(recordings.patient_id);
rids = string(recordings.recording_id);
value = double(recordings.envelope_feature);
assert(~any(ismissing(ids)) && ~any(ismissing(rids)), ...
    'Patient or recording ID is missing.');
assert(numel(unique(rids)) == numel(rids), 'Duplicate recording IDs.');
assert(all(isfinite(value)) && all(value>=0), ...
    'All envelope feature values must be finite and nonnegative.');
[patients,~,g] = unique(ids);
N = numel(patients);
nRecordings = zeros(N,1);
score = zeros(N,1);
predicted = false(N,1);
for i=1:N
    v = value(g==i);
    nRecordings(i) = numel(v);
    score(i) = mean(v); % arithmetic mean, NOT max or mean of log values
    predicted(i) = score(i) > cfg.threshold; % strict >
end
predictedLabel = repmat("Normal",N,1);
predictedLabel(predicted) = "Murmur";
results = table(patients,nRecordings,score,predicted,predictedLabel, ...
    'VariableNames', {'patient_id','n_recordings','mean_envelope', ...
    'predicted_murmur','predicted_label'});
if ismember('murmur_label',recordings.Properties.VariableNames)
    label = string(recordings.murmur_label);
    assert(all(label=="Present" | label=="Absent"), ...
        'For scored evaluation, use only Present/Absent recordings.');
    actual = false(N,1);
    for i=1:N
        actual(i) = any(label(g==i)=="Present");
    end
    results.actual_murmur = actual;
end
end
