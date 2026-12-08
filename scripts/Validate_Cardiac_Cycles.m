%% DSP project CEN/BME464 - Phase 2 validation
% Keep UPDATED order-6 filter_settings.m and apply_selected_filter.m
% in the SAME MATLAB folder. Requires Signal Processing Toolbox.
clc; clear; close all;
[fn,fp] = uigetfile('*.csv','Select recording_manifest_with_splits.csv');
if isequal(fn,0), error('No manifest selected'); end
T = readtable(fullfile(fp,fn),'TextType','string');
dataDir = uigetdir(pwd,'Select CirCor training_data folder');
if isequal(dataDir,0), error('No folder selected'); end
cfg = filter_settings();
assert(strcmpi(cfg.name,'Butterworth') && cfg.lowHz==25 && ...
       cfg.highHz==400 && cfg.order==6 && cfg.zeroPhase, ...
       'WRONG SETTINGS: use the order-6 settings from Working_Shared_v2.zip');
fprintf('Using %s, %g-%g Hz, prototype order %d; no normalization.\n', ...
    cfg.name,cfg.lowHz,cfg.highHz,cfg.order);

%% A: Diagnose why this Validation recording was skipped
id = "50782_MV_1";
i = find(T.recording_id==id,1);
if isempty(i), error('Recording %s is not in manifest',id); end
wavPath = fullfile(dataDir,char(T.wav_file(i)));
tsvPath = fullfile(dataDir,char(T.tsv_file(i)));
fprintf('\n--- MISSING RECORDING DIAGNOSTIC: %s ---\n',id);
fprintf('WAV exists: %d | TSV exists: %d\n',isfile(wavPath),isfile(tsvPath));
if isfile(wavPath) && isfile(tsvPath)
    try
        [x,Fs] = audioread(wavPath);
        fprintf('Fs=%d; length=%d; channels=%d\n',Fs,size(x,1),size(x,2));
        A = readmatrix(tsvPath,'FileType','text','Delimiter','\t');
        if size(A,2)<3, error('TSV has fewer than 3 columns'); end
        A = A(:,1:3); A=A(all(isfinite(A),2),:);
        counts = zeros(4,1);
        for s=1:4
            counts(s)=sum(A(:,3)==s & A(:,2)>A(:,1) & ...
                floor(A(:,2)*Fs)>=ceil(A(:,1)*Fs)+1);
        end
        fprintf('Usable S1/Systole/S2/Diastole rows: %d %d %d %d\n',counts);
        if any(counts==0)
            fprintf('Reason: at least one required cardiac-cycle state is absent/invalid.\n');
        else
            try
                y=apply_selected_filter(x,Fs,cfg);
                fprintf('Filtering OK; finite samples=%d\n',all(isfinite(y)));
                fprintf('Original script may have failed for another reason; check its Command Window log.\n');
            catch ME
                fprintf('Filtering error: %s\n',ME.message);
            end
        end
    catch ME
        fprintf('Read/annotation error: %s\n',ME.message);
    end
else
    fprintf('Reason: referenced WAV or TSV is missing from selected folder.\n');
end

%% B: Check Train outlier and preservation of annotated S1/S2
U = T(T.split=="Train" & T.annotation_available==1 & ...
      (T.recording_murmur_label=="Present" | T.recording_murmur_label=="Absent"),:);
U = sortrows(U,'recording_id');
pick = unique(round(linspace(1,height(U),min(16,height(U)))));
U = U(pick,:);
extra = T(T.recording_id=="85087_TV",:);
if ~isempty(extra) && ~any(U.recording_id==extra.recording_id)
    U = [U; extra];
end
ids=strings(0,1); regions=strings(0,1);
rawRms=[]; filteredRms=[]; ratio=[]; rawPeak=[]; filteredPeak=[];
for r=1:height(U)
    wavefile=fullfile(dataDir,char(U.wav_file(r)));
    tabfile=fullfile(dataDir,char(U.tsv_file(r)));
    if ~isfile(wavefile) || ~isfile(tabfile), continue; end
    try
        [x,Fs]=audioread(wavefile);
        if Fs~=4000, continue; end
        if size(x,2)>1, x=mean(x,2); end
        x=double(x(:)); y=apply_selected_filter(x,Fs,cfg);
        A=readmatrix(tabfile,'FileType','text','Delimiter','\t');
        if size(A,2)<3, continue; end
        A=A(:,1:3); A=A(all(isfinite(A),2),:);
        for s=[1 3] % S1 and S2 only
            mask=false(length(x),1);
            for k=1:size(A,1)
                if A(k,3)~=s || A(k,2)<=A(k,1), continue; end
                first=max(1,ceil(A(k,1)*Fs)+1);
                last=min(length(x),floor(A(k,2)*Fs));
                if last>=first, mask(first:last)=true; end
            end
            if ~any(mask), continue; end
            rx=sqrt(mean(x(mask).^2)); ry=sqrt(mean(y(mask).^2));
            ids(end+1,1)=U.recording_id(r);
            if s==1, regions(end+1,1)="S1"; else, regions(end+1,1)="S2"; end
            rawRms(end+1,1)=rx;
            filteredRms(end+1,1)=ry;
            ratio(end+1,1)=ry/(rx+eps);
            rawPeak(end+1,1)=max(abs(x(mask)));
            filteredPeak(end+1,1)=max(abs(y(mask)));
        end
        if U.recording_id(r)=="85087_TV"
            t=(0:numel(x)-1)'/Fs;
            figure('Name','Train outlier 85087_TV');
            plot(t,x,'Color',[.2 .4 .8]); hold on;
            plot(t,y,'Color',[.9 .3 .15]);
            title('85087 TV: raw and filtered'); xlabel('Time (s)');
            ylabel('Amplitude'); legend('Raw','Filtered'); grid on;
        end
    catch ME
        fprintf('Skipped %s during validation: %s\n',U.recording_id(r),ME.message);
    end
end
R=table(ids,regions,rawRms,filteredRms,ratio,rawPeak,filteredPeak,...
    'VariableNames',{'recording_id','region','raw_rms','filtered_rms',...
    'rms_ratio','raw_peak','filtered_peak'});
out=fullfile(fileparts(mfilename('fullpath')),'S1_S2_Preservation_Train.csv');
writetable(R,out);
fprintf('\n--- S1/S2 PRESERVATION (Train only) ---\n');
for state=["S1","S2"]
    v=R.rms_ratio(R.region==state);
    if ~isempty(v), fprintf('%s: n=%d, median filtered/raw RMS ratio=%.4f (range %.4f to %.4f)\n',...
        state,numel(v),median(v),min(v),max(v)); end
end
fprintf('Saved: %s\n',out);
fprintf('Review high peaks visually; do not delete outliers without evidence.\n');
