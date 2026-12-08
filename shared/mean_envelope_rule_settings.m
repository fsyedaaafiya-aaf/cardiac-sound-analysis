function cfg = mean_envelope_rule_settings()
% CEN/BME464 exploratory patient-level DSP decision rule.
% Threshold selected on Train; aggregation chosen after comparing Validation.
% Do not describe Validation accuracy as independent Test performance.
cfg.name = 'Mean envelope ratio across a patient''s recordings';
cfg.threshold = 1.24702079799359;
cfg.aggregation = 'mean';
cfg.feature = 'envelope_feature';
cfg.positiveLabel = 'Present';
cfg.negativeLabel = 'Absent';
cfg.version = 'exploratory_validation_candidate_v1';
end
