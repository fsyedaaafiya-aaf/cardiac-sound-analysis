%% CEN/BME464 - Alternative DSP murmur rules (TRAIN + VALIDATION ONLY)
% DSP project / DSP project: exploratory rule-based DSP comparison.
% NO TEST DATA ARE LOADED. Keep the final held-out results separate.
% Requires MATLAB with readtable, writetable, and standard plotting.
clc; clear; close all;

%% 1) Select DSP project's combined feature CSVs
[fTrain,pTrain] = uigetfile('*.csv','Select combined_dsp_train.csv');
if isequal(fTrain,0), error('Train CSV not selected.'); end
[fVal,pVal] = uigetfile('*.csv','Select combined_dsp_val.csv');
if isequal(fVal,0), error('Validation CSV not selected.'); end
train = readtable(fullfile(pTrain,fTrain),'TextType','string');
val   = readtable(fullfile(pVal,fVal),'TextType','string');

required = {'patient_id','recording_id','murmur_label','envelope_feature', ...
    'systole_rms','systole_band_100_200_pct','systole_stft_power_pct'};
assert(all(ismember(required, train.Properties.VariableNames)), 'Train missing required columns.');
assert(all(ismember(required, val.Properties.VariableNames)), 'Validation missing required columns.');
assert(numel(unique(string(train.recording_id))) == height(train), 'Duplicate Train recording IDs.');
assert(numel(unique(string(val.recording_id))) == height(val), 'Duplicate Validation recording IDs.');
assert(isempty(intersect(string(train.recording_id),string(val.recording_id))), 'Recording overlap.');
assert(isempty(intersect(string(train.patient_id),string(val.patient_id))), 'Patient overlap!');

train = train(train.murmur_label=="Present" | train.murmur_label=="Absent",:);
val   = val(val.murmur_label=="Present" | val.murmur_label=="Absent",:);

%% 2) Pre-defined, interpretable DSP feature scores
% Train-only median/IQR scaling, then positive (high = more murmur-like)
% weights. These rules are exploratory; they are not ML classifiers.
features = {'envelope_feature','systole_rms', ...
    'systole_band_100_200_pct','systole_stft_power_pct'};
A = train{:,features}; B = val{:,features};
assert(all(isfinite(A(:))) && all(isfinite(B(:))), 'Non-finite features.');
% Log scaling for highly skewed positive amplitude features
A(:,1:2) = log(max(A(:,1:2),eps));
B(:,1:2) = log(max(B(:,1:2),eps));
centers = median(A,1);
scales = prctile(A,75,1)-prctile(A,25,1);
scales(scales < 1e-10) = 1;
ZA = (A-centers)./scales;
ZB = (B-centers)./scales;

rules = [ ...
    1    0    0    0;  % envelope only (re-tuned on Train)
    .5   .5   0    0;  % envelope + systolic RMS
    .5   0    .5   0;  % envelope + band power
    .5   0    0    .5; % envelope + STFT power
    .4   .2   .2   .2  % all four features
    ];
ruleNames = ["Envelope re-tuned";"Envelope + RMS"; ...
    "Envelope + 100-200 Hz";"Envelope + STFT";"Four-feature DSP score"];

actualTrain = train.murmur_label == "Present";
actualVal   = val.murmur_label == "Present";
result = table('Size',[size(rules,1)+1 13], ...
    'VariableTypes',{'string','double','double','double','double','double','double', ...
    'double','double','double','double','double','double'}, ...
    'VariableNames',{'Rule','Threshold','TrainBalanced','ValAccuracy','ValSensitivity', ...
    'ValSpecificity','ValPrecision','ValF1','ValBalanced', ...
    'ValTP','ValTN','ValFP','ValFN'});

%% 3) Original DSP project baseline: report its VALIDATION performance unchanged
% IMPORTANT: 1.3293 is from the previously reported selected rule; do not retune it here.
baseThreshold = 1.3293;
basePred = val.envelope_feature > baseThreshold;
m = classificationMetrics(basePred,actualVal);
result(1,:) = {"Original envelope rule",baseThreshold,NaN, ...
    m.accuracy,m.sensitivity,m.specificity,m.precision,m.f1,m.balanced, ...
    m.tp,m.tn,m.fp,m.fn};

%% 4) Tune rule threshold on TRAIN only; evaluate each on VALIDATION
% For each rule select Train threshold maximizing Train balanced accuracy.
% The rule family is deliberately small to reduce selection overfitting.
thresholds = zeros(size(rules,1),1);
valScores = zeros(height(val),size(rules,1));
for j=1:size(rules,1)
    sTrain = ZA*rules(j,:)';
    sVal = ZB*rules(j,:)';
    % Quantile grid from TRAIN values only; no Test leakage.
    candidate = unique(prctile(sTrain,5:1:95));
    bestObj=-Inf; selected=candidate(1);
    for c=1:numel(candidate)
        mt=classificationMetrics(sTrain>candidate(c),actualTrain);
        % Prefer balanced performance; no requirement that it beats baseline.
        obj=mt.balanced;
        if obj>bestObj
            bestObj=obj;
            selected=candidate(c);
        end
    end
    thresholds(j)=selected;
    valScores(:,j)=sVal;
    mv=classificationMetrics(sVal>selected,actualVal);
    result(j+1,:)={ruleNames(j),selected,bestObj,mv.accuracy, ...
        mv.sensitivity,mv.specificity,mv.precision,mv.f1,mv.balanced, ...
        mv.tp,mv.tn,mv.fp,mv.fn};
end

%% 5) Patient-level validation for each rule
% Patient ground truth: Present if patient has a Present recording in this
% labeled subset. For the original study, confirm against patient metadata.
allPatientRuleNames = ["Original envelope rule";ruleNames];
patientResult = table('Size',[numel(allPatientRuleNames) 10], ...
    'VariableTypes',{'string','double','double','double','double','double', ...
    'double','double','double','double'}, ...
    'VariableNames',{'Rule','Patients','Accuracy','Sensitivity','Specificity', ...
    'F1','Balanced','TP','FP','FN'});
for j=1:numel(allPatientRuleNames)
    if j==1
        s = double(val.envelope_feature);
        thr=baseThreshold;
    else
        s=valScores(:,j-1);
        thr=thresholds(j-1);
    end
    [pScore,pTruth]=aggregatePatientMax(val.patient_id,s,actualVal);
    mp=classificationMetrics(pScore>thr,pTruth);
    patientResult(j,:)={allPatientRuleNames(j),numel(pTruth),mp.accuracy, ...
        mp.sensitivity,mp.specificity,mp.f1,mp.balanced,mp.tp,mp.fp,mp.fn};
end

%% 6) Save outputs near this script
outDir=fileparts(mfilename('fullpath'));
if isempty(outDir), outDir=pwd; end
writetable(result,fullfile(outDir,'DSP_Validation_Recording_Comparison.csv'));
writetable(patientResult,fullfile(outDir,'DSP_Validation_Patient_Comparison.csv'));

% Pick one experimental rule from Validation BALANCED ACCURACY;
% comparison is exploratory. The Test set has already been examined elsewhere.
[~,bestRow] = max(result.ValBalanced);
selectedName=result.Rule(bestRow);

fprintf('\nTRAIN: %d recordings, VAL: %d recordings. Test data NOT used.\n',height(train),height(val));
disp(result(:,{'Rule','ValSensitivity','ValSpecificity','ValF1','ValBalanced','ValTP','ValFP','ValFN'}));
disp(patientResult(:,{'Rule','Sensitivity','Specificity','F1','Balanced'}));
fprintf('Highest validation balanced accuracy: %s\n',selectedName);
fprintf('This is EXPLORATORY; do not claim independent Test improvement.\n');

figure('Name','Validation DSP rule comparison');
bar(categorical(cellstr(result.Rule)),[result.ValSensitivity result.ValSpecificity result.ValBalanced]);
ylabel('Percent'); ylim([0 100]);
title('DSP murmur rules - Validation only');
legend('Sensitivity','Specificity','Balanced accuracy','Location','best');
grid on; xtickangle(25);
exportgraphics(gcf,fullfile(outDir,'DSP_Validation_Rule_Comparison.png'),'Resolution',200);

%% Local functions
function m=classificationMetrics(pred,truth)
    pred=logical(pred(:)); truth=logical(truth(:));
    tp=sum(pred & truth); tn=sum(~pred & ~truth);
    fp=sum(pred & ~truth); fn=sum(~pred & truth);
    se=100*tp/max(tp+fn,1);
    sp=100*tn/max(tn+fp,1);
    pr=100*tp/max(tp+fp,1);
    f1=100*(2*tp)/max(2*tp+fp+fn,1);
    m=struct('tp',tp,'tn',tn,'fp',fp,'fn',fn, ...
        'accuracy',100*(tp+tn)/max(numel(truth),1), ...
        'sensitivity',se,'specificity',sp,'precision',pr,'f1',f1, ...
        'balanced',(se+sp)/2);
end
function [maxScores,patientTruth]=aggregatePatientMax(ids,scores,truth)
    ids=string(ids); [u,~,g]=unique(ids);
    maxScores=accumarray(g,scores,[],@max);
    patientTruth=logical(accumarray(g,double(truth),[],@max));
    assert(numel(maxScores)==numel(u));
end
