%% CEN/BME464 | Patient-level DSP error analysis (TRAIN/VALIDATION only)
% DSP project & DSP project | diagnostic experiment, NOT threshold optimization.
% Compares two already selected rules on the same Validation patients:
% (1) Original max envelope, threshold 1.3293
% (2) Exploratory mean envelope, TRAIN-selected threshold 1.24702079799359
% No test files are requested, loaded, or used.
clc; clear; close all;

[fn,fp] = uigetfile('*.csv','Select combined_dsp_val.csv (Validation only)');
if isequal(fn,0), error('Validation CSV not selected.'); end
V = readtable(fullfile(fp,fn),'TextType','string');
required = {'patient_id','recording_id','location','murmur_label', ...
    'envelope_feature','systole_rms','systole_band_100_200_pct', ...
    'systole_stft_power_pct'};
assert(all(ismember(required,V.Properties.VariableNames)), ...
    'Validation CSV does not have all expected columns.');
V = V(V.murmur_label=="Present" | V.murmur_label=="Absent",:);
assert(numel(unique(V.recording_id))==height(V), 'Duplicate recording IDs.');
assert(all(isfinite(V.envelope_feature)), 'Nonfinite envelope values.');

% Frozen thresholds: DO NOT adjust after examining Validation mistakes.
thresholdOriginal = 1.3293;
thresholdMean = 1.24702079799359;

ids = unique(string(V.patient_id));
n = numel(ids);
PatientID = ids;
TrueMurmur = false(n,1); NumRecordings=zeros(n,1);
MeanEnvelope=zeros(n,1);MaxEnvelope=zeros(n,1);
MinEnvelope=zeros(n,1); MeanRMS=zeros(n,1);
MeanBand100_200=zeros(n,1);MeanSTFT=zeros(n,1);
HasAV=false(n,1);HasPV=false(n,1);HasTV=false(n,1);HasMV=false(n,1);
Recordings= strings(n,1); Locations=strings(n,1);
for k=1:n
    ix=string(V.patient_id)==ids(k);
    z=double(V.envelope_feature(ix));
    TrueMurmur(k)=any(V.murmur_label(ix)=="Present");
    NumRecordings(k)=sum(ix);
    MeanEnvelope(k)=mean(z);MaxEnvelope(k)=max(z);MinEnvelope(k)=min(z);
    MeanRMS(k)=mean(double(V.systole_rms(ix)));
    MeanBand100_200(k)=mean(double(V.systole_band_100_200_pct(ix)));
    MeanSTFT(k)=mean(double(V.systole_stft_power_pct(ix)));
    locs=string(V.location(ix));
    HasAV(k)=any(locs=="AV");HasPV(k)=any(locs=="PV");
    HasTV(k)=any(locs=="TV");HasMV(k)=any(locs=="MV");
    Recordings(k)=strjoin(string(V.recording_id(ix)),"; ");
    Locations(k)=strjoin(unique(locs),"; ");
end

OriginalPredicted = MaxEnvelope > thresholdOriginal;
MeanPredicted = MeanEnvelope > thresholdMean;
OriginalError = strings(n,1); MeanError = strings(n,1);
for k=1:n
    OriginalError(k)=classifyError(TrueMurmur(k),OriginalPredicted(k));
    MeanError(k)=classifyError(TrueMurmur(k),MeanPredicted(k));
end
MeanThresholdMargin=MeanEnvelope-thresholdMean;

P=table(PatientID,TrueMurmur,NumRecordings,Locations,Recordings, ...
    MeanEnvelope,MaxEnvelope,MinEnvelope,MeanRMS,MeanBand100_200,MeanSTFT, ...
    HasAV,HasPV,HasTV,HasMV,OriginalPredicted,MeanPredicted, ...
    OriginalError,MeanError,MeanThresholdMargin);

outDir=fileparts(mfilename('fullpath'));
if isempty(outDir),outDir=pwd;end
writetable(P,fullfile(outDir,'Validation_Patient_Error_Details.csv'));
miss=P(P.TrueMurmur & ~P.MeanPredicted,:);
writetable(miss,fullfile(outDir,'Validation_Missed_Murmur_Patients.csv'));
fpPatients=P(~P.TrueMurmur & P.MeanPredicted,:);
writetable(fpPatients,fullfile(outDir,'Validation_False_Positive_Patients.csv'));

% Report metrics for the already-selected rules; no further tuning.
m0=measure(TrueMurmur,OriginalPredicted);
m1=measure(TrueMurmur,MeanPredicted);
Rule=["Original max envelope";"Exploratory mean envelope"];
Accuracy=[m0.Accuracy;m1.Accuracy];
Sensitivity=[m0.Sensitivity;m1.Sensitivity];
Specificity=[m0.Specificity;m1.Specificity];
BalancedAccuracy=[m0.BalancedAccuracy;m1.BalancedAccuracy];
F1=[m0.F1;m1.F1];
TP=[m0.TP;m1.TP];TN=[m0.TN;m1.TN];
FP=[m0.FP;m1.FP];FN=[m0.FN;m1.FN];
summary=table(Rule,Accuracy,Sensitivity,Specificity,BalancedAccuracy,F1,TP,TN,FP,FN);
writetable(summary,fullfile(outDir,'Validation_Frozen_Rule_Comparison.csv'));

disp('--- Frozen decision rules: Validation patients ---');disp(summary);
fprintf('\nMissed murmur patients under mean-envelope rule: %d\n',height(miss));
disp(miss(:,{'PatientID','NumRecordings','Locations','MeanEnvelope', ...
    'MaxEnvelope','MeanRMS','MeanBand100_200','MeanSTFT','MeanThresholdMargin'}));
fprintf('\nFalse-positive patients under mean-envelope rule: %d\n',height(fpPatients));

% Diagnostic stratification by number of available recordings per patient.
Group=["1 recording";"2 recordings";"3+ recordings"];
N=zeros(3,1); NumPresent=zeros(3,1); NumAbsent=zeros(3,1);
SensitivityPct=nan(3,1);SpecificityPct=nan(3,1);BalancedPct=nan(3,1);
for g=1:3
    if g==1, ix=NumRecordings==1;
    elseif g==2,ix=NumRecordings==2;
    else,ix=NumRecordings>=3;
    end
    N(g)=sum(ix);NumPresent(g)=sum(TrueMurmur(ix));
    NumAbsent(g)=sum(~TrueMurmur(ix));
    if N(g)>0
        mm=measure(TrueMurmur(ix),MeanPredicted(ix));
        if NumPresent(g)>0,SensitivityPct(g)=mm.Sensitivity;end
        if NumAbsent(g)>0,SpecificityPct(g)=mm.Specificity;end
        if NumPresent(g)>0 && NumAbsent(g)>0
            BalancedPct(g)=mm.BalancedAccuracy;
        end
    end
end
subgroup=table(Group,N,NumPresent,NumAbsent,SensitivityPct,SpecificityPct,BalancedPct);
writetable(subgroup,fullfile(outDir,'Validation_By_Recording_Count.csv'));

% Location coverage of missed patients (not independent location-level accuracy).
Location=["AV";"PV";"TV";"MV"];
PatientsWithLocation=[sum(HasAV);sum(HasPV);sum(HasTV);sum(HasMV)];
MissedWithLocation=[sum(HasAV & TrueMurmur & ~MeanPredicted); ...
                    sum(HasPV & TrueMurmur & ~MeanPredicted); ...
                    sum(HasTV & TrueMurmur & ~MeanPredicted); ...
                    sum(HasMV & TrueMurmur & ~MeanPredicted)];
locSummary=table(Location,PatientsWithLocation,MissedWithLocation);
writetable(locSummary,fullfile(outDir,'Validation_Missed_By_Location_Coverage.csv'));

% Visualization: true-positive vs false-negative patient mean envelopes.
figure('Name','Validation mean-envelope error analysis');
ixN=~TrueMurmur; ixP=TrueMurmur;
scatter(ones(sum(ixN),1),MeanEnvelope(ixN),20,[0.2 0.5 0.8],'filled');hold on;
scatter(2*ones(sum(ixP & MeanPredicted),1), ...
    MeanEnvelope(ixP & MeanPredicted),32,[0.1 0.6 0.3],'filled');
scatter(2*ones(sum(ixP & ~MeanPredicted),1), ...
    MeanEnvelope(ixP & ~MeanPredicted),48,[0.85 0.2 0.15],'x','LineWidth',1.5);
yline(thresholdMean,'k--','Mean-envelope threshold');
xlim([.5 2.5]);xticks([1 2]);xticklabels({'Normal patients','Murmur patients'});
ylabel('Mean envelope ratio across patient recordings');
title('Exploratory Validation patient scores (no Test data)');grid on;
exportgraphics(gcf,fullfile(outDir,'Validation_Missed_Patient_Plot.png'), ...
    'Resolution',200);

fprintf('\nSaved six CSV files and one PNG in:\n%s\n',outDir);
fprintf('NO NEW RULE was tuned. This is a diagnostic Validation analysis.\n');

function s=classifyError(y,p)
    if y && p, s="TP";
    elseif ~y && ~p,s="TN";
    elseif ~y && p,s="FP";
    else,s="FN";
    end
end
function m=measure(y,p)
    m.TP=sum(y & p);m.TN=sum(~y & ~p);
    m.FP=sum(~y & p);m.FN=sum(y & ~p);
    n=numel(y);
    m.Accuracy=100*(m.TP+m.TN)/max(n,1);
    m.Sensitivity=100*m.TP/max(m.TP+m.FN,1);
    m.Specificity=100*m.TN/max(m.TN+m.FP,1);
    m.BalancedAccuracy=(m.Sensitivity+m.Specificity)/2;
    m.F1=100*2*m.TP/max(2*m.TP+m.FP+m.FN,1);
end
