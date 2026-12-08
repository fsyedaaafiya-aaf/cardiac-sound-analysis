%% Reproduce *previously viewed* original Test baseline. No tuning.
clear;clc;
root=fileparts(fileparts(mfilename('fullpath')));
D=readtable(fullfile(root,'results','combined_dsp_test.csv'),'TextType','string');
M=readtable(fullfile(root,'shared','recording_manifest_with_splits.csv'),'TextType','string');
threshold=1.3293; % reported frozen original envelope threshold
actual=D.murmur_label=="Present";
pred=D.envelope_feature>threshold;
TP=sum(pred&actual);TN=sum(~pred&~actual);
FP=sum(pred&~actual);FN=sum(~pred&actual);
assert(TP==49 && TN==343 && FP==29 && FN==25,'Original recording counts mismatch');
fprintf('ORIGINAL Test recording-level: TP=%d TN=%d FP=%d FN=%d\n',TP,TN,FP,FN);
[pids,~,g]=unique(string(D.patient_id));
n=numel(pids);pScore=nan(n,1);pLabel=false(n,1);
for i=1:n
 pScore(i)=max(D.envelope_feature(g==i));
 midx=string(M.patient_id)==pids(i);
 labels=unique(string(M.patient_murmur_label(midx)));
 assert(numel(labels)==1 && ismember(labels,["Present","Absent"]), ...
        'Inconsistent reference patient label');
 pLabel(i)=labels=="Present";
end
pPred=pScore>threshold;
pTP=sum(pPred&pLabel);pTN=sum(~pPred&~pLabel);
pFP=sum(pPred&~pLabel);pFN=sum(~pPred&pLabel);
assert(pTP==18 && pTN==83 && pFP==22 && pFN==9, 'Original patient counts mismatch');
fprintf('ORIGINAL Test patient-level: TP=%d TN=%d FP=%d FN=%d\n',pTP,pTN,pFP,pFN);
fprintf('PASS: Reproduced reported baseline; Test was not used to select new patient rule.\n');
