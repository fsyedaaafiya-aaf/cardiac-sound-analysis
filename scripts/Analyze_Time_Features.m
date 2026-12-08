%% CEN/BME464 - DSP project: Time-domain results audit and comparisons
% Uses existing time_features.csv; DOES NOT redo filtering.
% Requires MATLAB with readtable/writetable. No extra toolbox required.
clc; clear; close all;

[f1,p1] = uigetfile('*.csv','Select time_features.csv');
if isequal(f1,0), error('Time features not selected'); end
F = readtable(fullfile(p1,f1),'TextType','string');
[f2,p2] = uigetfile('*.csv','Select recording_manifest_with_splits.csv');
if isequal(f2,0), error('Manifest not selected'); end
M = readtable(fullfile(p2,f2),'TextType','string');

% Verify uniqueness and missing recording IDs
assert(numel(unique(F.recording_id))==height(F), 'Duplicate feature recording IDs');
assert(numel(unique(M.recording_id))==height(M), 'Duplicate manifest recording IDs');
missing = M(~ismember(M.recording_id,F.recording_id),:);
outDir = fileparts(mfilename('fullpath'));
writetable(missing,fullfile(outDir,'Missing_Recording.csv'));
fprintf('Features: %d, manifest: %d, missing: %d\n',height(F),height(M),height(missing));
disp(missing(:,{'recording_id','split','wav_file','tsv_file'}));

% Join by recording ID: preserve labels, location, patient ID, and split
J = innerjoin(F,M,'Keys','recording_id');
% Avoid looking at held-out Test when choosing interpretations/parameters.
train = J(J.split=="Train" & ...
    (J.recording_murmur_label=="Present" | J.recording_murmur_label=="Absent"),:);
assert(height(train)>0,'No labeled Train rows after joining');

features = {'systole_rms','diastole_rms','systole_energy', ...
    'diastole_energy','mean_s1_duration_s','mean_s2_duration_s','envelope_feature'};
labels = ["Absent";"Present"];

% Descriptive statistics per feature and class (medians and IQRs)
feature = strings(0,1); label = strings(0,1);
n_records=[]; n_patients=[]; median_value=[]; q1=[]; q3=[];
for j=1:numel(features)
    for l=1:numel(labels)
        g = train(train.recording_murmur_label==labels(l),:);
        vals = g.(features{j}); vals = vals(isfinite(vals));
        feature(end+1,1)=string(features{j}); label(end+1,1)=labels(l);
        n_records(end+1,1)=numel(vals);
        n_patients(end+1,1)=numel(unique(g.patient_id));
        median_value(end+1,1)=median(vals);
        q1(end+1,1)=localPercentile(vals,25); q3(end+1,1)=localPercentile(vals,75);
    end
end
S=table(feature,label,n_records,n_patients,median_value,q1,q3);
writetable(S,fullfile(outDir,'Time_Comparison_Train.csv'));

% Location comparison: descriptive ONLY, no causal claims
location = strings(0,1); feature = strings(0,1); label=strings(0,1);
n_records=[]; median_value=[];
locations = ["AV","PV","TV","MV"];
for a=1:numel(locations)
    for l=1:numel(labels)
        g=train(train.location==locations(a) & train.recording_murmur_label==labels(l),:);
        for j=1:numel(features)
            location(end+1,1)=locations(a);
            label(end+1,1)=labels(l);
            feature(end+1,1)=string(features{j});
            n_records(end+1,1)=height(g);
            if height(g)>0, median_value(end+1,1)=median(g.(features{j}));
            else, median_value(end+1,1)=NaN; end
        end
    end
end
L=table(location,label,feature,n_records,median_value);
writetable(L,fullfile(outDir,'Time_By_Location_Train.csv'));

% Outlier review: flag values above the Train-only 99th percentile.
% Flags are for manual review, NOT automatic deletion.
recording_id=strings(0,1); split=strings(0,1); murmur_label=strings(0,1);
feature=strings(0,1); value=[]; train_p99=[];
for j=1:numel(features)
    vals = train.(features{j});
    cut = localPercentile(vals,99);
    ix = find(vals>cut);
    for k=1:numel(ix)
        r=ix(k); recording_id(end+1,1)=train.recording_id(r);
        split(end+1,1)=train.split(r);
        murmur_label(end+1,1)=train.recording_murmur_label(r);
        feature(end+1,1)=string(features{j}); value(end+1,1)=vals(r);
        train_p99(end+1,1)=cut;
    end
end
O=table(recording_id,split,murmur_label,feature,value,train_p99);
writetable(O,fullfile(outDir,'Time_Outlier_Review_Train.csv'));

% Two easy-to-read figures; plotting uses Train only.
plotNames={'systole_rms','diastole_rms','envelope_feature'};
figure('Name','Train: time features by murmur label');
for j=1:3
    subplot(1,3,j);
    v=train.(plotNames{j});
    vAbsent=v(train.recording_murmur_label=="Absent");
    vPresent=v(train.recording_murmur_label=="Present");
    plot(1+0.15*(rand(numel(vAbsent),1)-0.5),vAbsent,'.','MarkerSize',3);hold on;
    plot(2+0.15*(rand(numel(vPresent),1)-0.5),vPresent,'.','MarkerSize',4);
    plot([1,2],[median(vAbsent),median(vPresent)],'ko','MarkerFaceColor','k');
    set(gca,'XTick',[1 2],'XTickLabel',{'Absent','Present'});
    set(gca,'YScale','log'); title(strrep(plotNames{j},'_',' ')); grid on;
end
saveas(gcf,fullfile(outDir,'Time_Train_Comparisons.png'));

fprintf('\nTrain-only labeled rows: %d\n',height(train));
fprintf('Saved: comparison, by-location, outlier-review, missing-recording CSVs and PNG.\n');
disp(S);

function q=localPercentile(values,p)
% Linear-interpolated percentile; no Statistics Toolbox needed.
values=sort(values(:));
n=numel(values);
if n==0, q=NaN; return; end
pos=1+(n-1)*p/100;
i=floor(pos); j=ceil(pos);
q=values(i)+(pos-i)*(values(j)-values(i));
end
