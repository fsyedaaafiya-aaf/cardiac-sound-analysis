%% CEN/BME464 - Patient-Level DSP Aggregation Study
% DSP team | exploratory TRAIN / VALIDATION ONLY
% Does not read the Test set. Does not overwrite the original DSP rules.
clc; clear; close all;
[tf,tp] = uigetfile('*.csv','Select combined_dsp_train.csv');
if isequal(tf,0), error('Train file not selected.'); end
[vf,vp] = uigetfile('*.csv','Select combined_dsp_val.csv');
if isequal(vf,0), error('Validation file not selected.'); end
T = readtable(fullfile(tp,tf),'TextType','string');
V = readtable(fullfile(vp,vf),'TextType','string');
needed = {'patient_id','recording_id','murmur_label','envelope_feature', ...
    'systole_rms','systole_band_100_200_pct','systole_stft_power_pct'};
assert(all(ismember(needed,T.Properties.VariableNames)),'Missing Train columns');
assert(all(ismember(needed,V.Properties.VariableNames)),'Missing Validation columns');
assert(isempty(intersect(string(T.patient_id),string(V.patient_id))), ...
    'Data leakage: patients overlap across splits');
assert(numel(unique(T.recording_id)) == height(T),'Duplicate Train recording IDs');
assert(numel(unique(V.recording_id)) == height(V),'Duplicate Validation recording IDs');
T=T(T.murmur_label=="Present" | T.murmur_label=="Absent",:);
V=V(V.murmur_label=="Present" | V.murmur_label=="Absent",:);
features={'envelope_feature','systole_rms', ...
    'systole_band_100_200_pct','systole_stft_power_pct'};
A=T{:,features}; B=V{:,features};
assert(all(isfinite(A(:))) && all(isfinite(B(:))),'Nonfinite features');
A(:,1:2)=log(max(A(:,1:2),eps));
B(:,1:2)=log(max(B(:,1:2),eps));
mid=median(A,1); spread=prctile(A,75,1)-prctile(A,25,1);
spread(spread<1e-10)=1;
ZA=(A-mid)./spread; ZB=(B-mid)./spread;
scoreNames=["Envelope only";"Envelope + RMS"; ...
    "Envelope + 100-200 Hz";"Four DSP features"];
scoreTrain=[double(T.envelope_feature), ZA*[.5;.5;0;0], ...
    ZA*[.5;0;.5;0], ZA*[.4;.2;.2;.2]];
scoreVal=[double(V.envelope_feature), ZB*[.5;.5;0;0], ...
    ZB*[.5;0;.5;0], ZB*[.4;.2;.2;.2]];
aggregations=["max";"top2";"mean";"top3"];
rows=cell(0,11);
for j=1:numel(scoreNames)
    for k=1:numel(aggregations)
        method=aggregations(k);
        [yTrain,sTrain]=patientAggregate(T.patient_id,T.murmur_label,scoreTrain(:,j),method);
        [yVal,sVal]=patientAggregate(V.patient_id,V.murmur_label,scoreVal(:,j),method);
        % Threshold selected on TRAIN patients only.
        candidates=unique(prctile(sTrain,1:99));
        bestObj=-Inf; bestThreshold=NaN;
        for h=1:numel(candidates)
            m=metrics(yTrain,sTrain>candidates(h));
            if m.balanced>bestObj
                bestObj=m.balanced;
                bestThreshold=candidates(h);
            end
        end
        m=metrics(yVal,sVal>bestThreshold);
        rows(end+1,:)={scoreNames(j),method,bestThreshold,bestObj, ...
            m.accuracy,m.sensitivity,m.specificity,m.balanced, ...
            m.tp,m.fp,m.fn}; %#ok<SAGROW>
    end
end
% Previously reported original envelope threshold: no tuning here.
[yVal,sVal]=patientAggregate(V.patient_id,V.murmur_label, ...
    double(V.envelope_feature),"max");
m=metrics(yVal,sVal>1.3293);
rows(end+1,:)={"Original envelope baseline","max",1.3293,NaN, ...
    m.accuracy,m.sensitivity,m.specificity,m.balanced,m.tp,m.fp,m.fn};
R=cell2table(rows,'VariableNames',{'Rule','Aggregation','Threshold', ...
    'TrainBalanced','ValAccuracy','ValSensitivity','ValSpecificity', ...
    'ValBalanced','ValTP','ValFP','ValFN'});
R=sortrows(R,'ValBalanced','descend');
outDir=fileparts(mfilename('fullpath'));
if isempty(outDir),outDir=pwd;end
writetable(R,fullfile(outDir,'Patient_Aggregation_Validation.csv'));
disp(R(:,{'Rule','Aggregation','ValAccuracy','ValSensitivity', ...
    'ValSpecificity','ValBalanced','ValFP','ValFN'}));
figure('Name','Patient-level DSP rule aggregation');
topN=min(10,height(R));
bar(1:topN,R.ValBalanced(1:topN));
xticks(1:topN);
xticklabels(cellstr(R.Rule(1:topN)+" / "+R.Aggregation(1:topN)));
xtickangle(35);
ylabel('Validation balanced accuracy (%)');
title('Patient-level aggregation comparison (Validation only)');
grid on;
exportgraphics(gcf,fullfile(outDir,'Patient_Aggregation_Validation.png'), ...
    'Resolution',200);
fprintf('\nTrain: %d recordings; Validation: %d recordings. Test NOT USED.\n',height(T),height(V));
fprintf('Exploratory analysis: many variants examined; report selection bias.\n');

function [truth,scores]=patientAggregate(ids,labels,values,method)
    [patients,~,g]=unique(string(ids));
    truth=false(numel(patients),1);scores=zeros(numel(patients),1);
    for i=1:numel(patients)
        ix=(g==i); z=sort(values(ix),'descend');
        truth(i)=any(labels(ix)=="Present");
        switch method
            case "max", scores(i)=z(1);
            case "mean", scores(i)=mean(z);
            case "top2", scores(i)=mean(z(1:min(2,numel(z))));
            case "top3", scores(i)=mean(z(1:min(3,numel(z))));
        end
    end
end
function m=metrics(truth,pred)
    truth=logical(truth);pred=logical(pred);
    m.tp=sum(pred & truth);m.tn=sum(~pred & ~truth);
    m.fp=sum(pred & ~truth);m.fn=sum(~pred & truth);
    se=100*m.tp/max(m.tp+m.fn,1);sp=100*m.tn/max(m.tn+m.fp,1);
    m.accuracy=100*(m.tp+m.tn)/numel(truth);
    m.sensitivity=se;m.specificity=sp;m.balanced=(se+sp)/2;
end
