function CirCor_Integrated_GUI()
% CEN/BME464: integrated PCG DSP viewer (DSP team).
% Run from the delivered project folder using START_PROJECT.m.
% MATLAB Signal Processing Toolbox required. No automatic clinical diagnosis.
root = fileparts(fileparts(mfilename('fullpath')));
addpath(fullfile(root,'shared'));
cfg = filter_settings();
assert(cfg.order==6 && cfg.lowHz==25 && cfg.highHz==400 && cfg.expectedFs==4000, ...
    'Shared filter settings are inconsistent.');
manifest = readtable(fullfile(root,'shared','recording_manifest_with_splits.csv'),'TextType','string');
features = struct();
parts = {'Train','Validation','Test'};
files = {'combined_dsp_train.csv','combined_dsp_val.csv','combined_dsp_test.csv'};
for k=1:3
    features.(parts{k}) = readtable(fullfile(root,'results',files{k}),'TextType','string');
end
% Browse ALL manifest entries, including rows without extracted features.
% Classification still uses only eligible rows in the combined feature tables.
assert(numel(unique(string(manifest.recording_id)))==height(manifest), ...
    'Duplicate recording IDs in the manifest');
dataDir = fullfile(root,'data','training_data');
if ~isfolder(dataDir), dataDir='';end
visible = (1:height(manifest))';

bg = [.97 .98 .99];
f = figure('Name','CirCor DSP | Integrated Project','NumberTitle','off', ...
    'Color',bg,'MenuBar','none','Position',[50 40 1440 860]);
uicontrol(f,'Style','text','Units','normalized','Position',[.025 .95 .94 .033],...
    'String','CirCor DSP | 25-400 Hz Butterworth | Prototype order 6 | Zero-phase | No normalization',...
    'FontSize',12,'FontWeight','bold','BackgroundColor',bg,'HorizontalAlignment','left');
uicontrol(f,'Style','pushbutton','Units','normalized','Position',[.025 .895 .14 .042],...
    'String','Select training_data folder','Callback',@chooseData);
uicontrol(f,'Style','text','Units','normalized','Position',[.18 .907 .06 .022],...
    'String','Dataset split','BackgroundColor',bg);
splitBox=uicontrol(f,'Style','popupmenu','Units','normalized','Position',[.245 .893 .12 .043],...
    'String',{'Validation','Train','Test','Excluded_Unknown'},'Value',1,'Callback',@filterIDs);
uicontrol(f,'Style','text','Units','normalized','Position',[.38 .907 .06 .023],...
    'String','Search ID','BackgroundColor',bg);
search=uicontrol(f,'Style','edit','Units','normalized','Position',[.445 .899 .14 .035],...
    'String','','BackgroundColor','white','Callback',@filterIDs);
recordList=uicontrol(f,'Style','popupmenu','Units','normalized','Position',[.59 .892 .19 .044],...
    'String',{'Choose recording'},'BackgroundColor','white');
uicontrol(f,'Style','pushbutton','Units','normalized','Position',[.795 .893 .09 .043],...
    'String','Analyze recording','FontWeight','bold','Callback',@analyze);
status=uicontrol(f,'Style','text','Units','normalized','Position',[.025 .852 .95 .03],...
    'String','Choose the training_data folder. All manifest recordings are browseable; unavailable features are not classified.',...
    'BackgroundColor',bg,'HorizontalAlignment','left');
axRaw=axes('Parent',f,'Units','normalized','Position',[.055 .615 .41 .205]);
axCycle=axes('Parent',f,'Units','normalized','Position',[.55 .615 .41 .205]);
axSpec=axes('Parent',f,'Units','normalized','Position',[.055 .26 .41 .255]);
axStft=axes('Parent',f,'Units','normalized','Position',[.55 .26 .41 .255]);
for a=[axRaw axCycle axSpec axStft],grid(a,'on');end
textStats=uicontrol(f,'Style','text','Units','normalized','Position',[.025 .058 .53 .147],...
    'BackgroundColor',bg,'HorizontalAlignment','left','FontSize',10,...
    'String','Time/frequency measurements appear after loading a recording.');
textDecision=uicontrol(f,'Style','text','Units','normalized','Position',[.56 .058 .42 .147],...
    'BackgroundColor',bg,'HorizontalAlignment','left','FontSize',10,...
    'String','Detection is unavailable if recording-level features/annotations are missing or labels are unsuitable.');
filterIDs();

    function chooseData(~,~)
        folder=uigetdir(pwd,'Choose the extracted CirCor training_data folder');
        if isequal(folder,0),return;end
        dataDir=folder;
        set(status,'String',['Data folder: ' folder]);
    end

    function filterIDs(~,~)
        % Match IDs from the full manifest, not from the combined feature CSV.
        % Trim whitespace and allow an exact ID to override a stale split choice.
        sp=strtrim(string(getSplit()));
        term=strtrim(string(get(search,'String')));
        ids=strtrim(string(manifest.recording_id));
        splits=strtrim(string(manifest.split));
        if strlength(term)>0
            exact=find(strcmpi(ids,term),1);
            if ~isempty(exact)
                visible=exact;
                % Automatically switch the split selector to the actual split.
                opts=string(get(splitBox,'String'));
                actualSplit=splits(exact);
                optionIndex=find(opts==actualSplit,1);
                if ~isempty(optionIndex), set(splitBox,'Value',optionIndex);end
                set(recordList,'String',{char(ids(exact))},'Value',1);
                set(status,'String',sprintf('Matched %s in manifest (%s). Click Analyze recording.', ...
                    char(ids(exact)),char(actualSplit)));
                return;
            end
        end
        selectedRows=find(splits==sp);
        if strlength(term)>0
            selectedRows=selectedRows(contains(lower(ids(selectedRows)),lower(term)));
        end
        visible=selectedRows;
        if isempty(visible)
            set(recordList,'String',{'No matches'},'Value',1);
            set(status,'String',sprintf('No manifest IDs match "%s" in %s. You can enter a complete recording ID.', ...
                char(term),char(sp)));
        else
            set(recordList,'String',cellstr(ids(visible)),'Value',1);
            set(status,'String',sprintf('%d matching manifest recording(s) in %s.',numel(visible),char(sp)));
        end
    end

    function sp=getSplit()
        options=get(splitBox,'String');
        sp=options{get(splitBox,'Value')};
    end

    function analyze(~,~)
        if isempty(dataDir) || ~isfolder(dataDir)
            errordlg('Choose the extracted training_data folder first.');return;
        end
        % An explicitly typed full ID always takes priority over the list.
        entered=strtrim(string(get(search,'String')));
        allIds=strtrim(string(manifest.recording_id));
        direct=find(strcmpi(allIds,entered),1);
        if ~isempty(direct)
            midx=direct;
        elseif isempty(visible)
            errordlg('No matching recording in the manifest.');return;
        else
            midx=visible(min(get(recordList,'Value'),numel(visible)));
        end
        id=strtrim(string(manifest.recording_id(midx)));
        sp=char(strtrim(string(manifest.split(midx))));
        hasFeatures=false;
        if isfield(features,sp)
            D=features.(sp);
            featureIdx=find(string(D.recording_id)==id,1);
            hasFeatures=~isempty(featureIdx);
        end
        wav=fullfile(dataDir,char(string(manifest.wav_file(midx))));
        tsv=fullfile(dataDir,char(string(manifest.tsv_file(midx))));
        if ~isfile(wav)
            errordlg(sprintf('WAV file unavailable for %s. Check the data folder.',char(id)));
            return;
        end
        try
            [x,fs]=audioread(wav);
            if size(x,2)>1,x=mean(x,2);end
            x=double(x(:));
            y=apply_selected_filter(x,fs,cfg);
            t=(0:numel(y)-1)'/fs;
            if isfile(tsv)
                A=readmatrix(tsv,'FileType','text','Delimiter','\t');
            else
                A=zeros(0,3);
            end
            if size(A,2)<3,A=zeros(0,3);end
            A=A(:,1:3);
            A=A(all(isfinite(A),2),:);
            valid=ismember(A(:,3),1:4)&A(:,2)>A(:,1)&A(:,1)<t(end)&A(:,2)>0;
            A=A(valid,:);
            % Waveforms
            cla(axRaw,'reset');
            plot(axRaw,t,x,'Color',[.16 .39 .74]);hold(axRaw,'on');
            plot(axRaw,t,y,'Color',[.94 .35 .12]);hold(axRaw,'off');
            legend(axRaw,{'Raw','Filtered'},'Location','northeast');
            title(axRaw,['Raw / filtered: ' char(id)]);xlabel(axRaw,'Time (s)');ylabel(axRaw,'Amplitude');grid(axRaw,'on');
            xlim(axRaw,[0 max(t(end),eps)]);
            cla(axCycle,'reset');
            lo=min(y);hi=max(y);if lo==hi,lo=lo-1;hi=hi+1;end
            colors=[.93 .25 .28; .96 .62 .16; .18 .67 .35; .58 .40 .78];
            hold(axCycle,'on');
            for j=1:size(A,1)
                s=A(j,3);aa=max(0,A(j,1));bb=min(t(end),A(j,2));
                patch(axCycle,[aa bb bb aa],[lo lo hi hi],colors(s,:),...
                      'FaceAlpha',.14,'EdgeColor','none','HandleVisibility','off');
            end
            plot(axCycle,t,y,'k','LineWidth',.55);hold(axCycle,'off');
            ylim(axCycle,[lo hi]);xlim(axCycle,[0 max(t(end),eps)]);
            title(axCycle,'Expert intervals: S1 red | Systole orange | S2 green | Diastole purple');
            xlabel(axCycle,'Time (s)');ylabel(axCycle,'Filtered amplitude');grid(axCycle,'on');
            % Spectrum: relative spectral power, view not source feature estimator.
            [pxx,freq]=periodogram(y,hamming(numel(y)),max(2048,2^nextpow2(numel(y))),fs,'psd');
            ix=freq>=0 & freq<=500;
            cla(axSpec,'reset');
            plot(axSpec,freq(ix),10*log10(pxx(ix)+eps));
            title(axSpec,'Whole-recording PSD (visualization)');
            xlabel(axSpec,'Frequency (Hz)');ylabel(axSpec,'Power/Hz (dB)');grid(axSpec,'on');
            xline(axSpec,25,'--');xline(axSpec,400,'--');
            % STFT matches the 50 ms Hamming, 75% overlap, 2048 FFT.
            win=round(.05*fs);ov=round(.75*win);
            [~,sf,st,pow]=spectrogram(y,hamming(win),ov,2048,fs,'psd');
            cla(axStft,'reset');
            imagesc(axStft,st,sf,10*log10(pow+eps));axis(axStft,'xy');
            ylim(axStft,[25 400]);
            title(axStft,'STFT: 50 ms Hamming / 75% overlap / NFFT 2048');
            xlabel(axStft,'Time (s)');ylabel(axStft,'Frequency (Hz)');
            % Characterize unusually strong 100-200 Hz systolic intervals.
            % Relative to this recording only; NOT ground-truth murmur regions.
            sys=A(A(:,3)==2,1:2);bp=nan(size(sys,1),1);
            for j=1:size(sys,1)
                first=max(1,floor(sys(j,1)*fs)+1);
                last=min(numel(y),ceil(sys(j,2)*fs));
                if last-first+1<.06*fs,continue;end
                segment=y(first:last);segment=segment-mean(segment);
                if sum(segment.^2)<1e-12,continue;end
                nf=max(2048,2^nextpow2(numel(segment)));
                [q,fq]=periodogram(segment,hamming(numel(segment)),nf,fs,'psd');
                allIdx=fq>=25 & fq<=400;
                partIdx=fq>=100 & fq<=200;
                denom=trapz(fq(allIdx),q(allIdx));
                if denom>0
                    bp(j)=100*trapz(fq(partIdx),q(partIdx))/denom;
                end
            end
            good=isfinite(bp);ncandidate=0;
            if any(good)
                med=median(bp(good)); madValue=median(abs(bp(good)-med));
                candidates=find(good & bp>med+1.5*madValue);
                ncandidate=numel(candidates);
                hold(axStft,'on');
                for j=candidates'
                    xline(axStft,sys(j,1),'r--','HandleVisibility','off');
                    xline(axStft,sys(j,2),'r--','HandleVisibility','off');
                end
                hold(axStft,'off');
            end
            nstates=[sum(A(:,3)==1) sum(A(:,3)==2) sum(A(:,3)==3) sum(A(:,3)==4)];
            refRecording=string(manifest.recording_murmur_label(midx));
            labelEligible=(refRecording=="Present" || refRecording=="Absent");
            completeCycle=all(nstates>0);
            canClassify=hasFeatures && completeCycle && labelEligible;
            if hasFeatures
                R=D(featureIdx,:);
                statsText=sprintf(['Recording: %s | Split: %s | Reference: %s | Fs: %d Hz | %.2f s\n' ...
                    'S1=%d  Systole=%d  S2=%d  Diastole=%d | Candidate regions=%d\n' ...
                    'Systole RMS=%.5g | Diastole RMS=%.5g | Envelope ratio=%.5g\n' ...
                    'Systole 100-200 Hz=%.2f%% | Centroid=%.2f Hz | STFT power=%.2f%%'], ...
                    char(id),sp,char(refRecording),fs,t(end),nstates,ncandidate, ...
                    R.systole_rms,R.diastole_rms,R.envelope_feature, ...
                    R.systole_band_100_200_pct,R.systole_centroid_hz,R.systole_stft_power_pct);
            else
                statsText=sprintf(['Recording: %s | Split: %s | Reference: %s | Fs: %d Hz | %.2f s\n' ...
                    'S1=%d  Systole=%d  S2=%d  Diastole=%d\n' ...
                    'Time-domain and frequency-domain features: NOT AVAILABLE\n' ...
                    'This recording is not in the combined feature dataset.'], ...
                    char(id),sp,char(refRecording),fs,t(end),nstates);
            end
            set(textStats,'String',statsText);
            if ~canClassify
                if ~completeCycle
                    reason='No complete, usable S1/systole/S2/diastole annotations.';
                elseif ~hasFeatures
                    reason='No matched recording-level feature row in the combined dataset.';
                else
                    reason='Recording label is Unknown/NotListed (excluded from binary evaluation).';
                end
                set(textDecision,'String',sprintf(['Detection unavailable for recording %s.\n' ...
                    '%s\nNo recording- or patient-level prediction is displayed.\n' ...
                    'PSD/STFT are visualizations only, not a validated classification.'],char(id),reason));
                set(status,'String',['Loaded ' char(id) '. ' reason]);
            else
                % Patient-level aggregation uses exactly the same labeled combined
                % dataset as the frozen validation rule: no missing-feature rows.
                pid=string(R.patient_id);
                member=string(D.patient_id)==pid;
                member=member & (string(D.murmur_label)=="Present" | ...
                                  string(D.murmur_label)=="Absent");
                values=double(D.envelope_feature(member));
                if isempty(values) || any(~isfinite(values))
                    error('No usable patient-level envelope ratios.');
                end
                pscore=mean(values);
                settings=mean_envelope_rule_settings();
                patientPos=pscore>settings.threshold;
                recPos=R.envelope_feature>1.3293;
                ref=string(manifest.patient_murmur_label(midx));
                if patientPos,patientTxt='Murmur';else,patientTxt='Normal';end
                if recPos,recordingTxt='Murmur';else,recordingTxt='Normal';end
                set(textDecision,'String',sprintf(['Patient %s: mean envelope = %.5f over %d labeled recordings\n' ...
                    'Exploratory patient rule (> %.6f): %s | Patient reference: %s\n' ...
                    'Original recording rule (> 1.3293): %s | Recording reference: %s\n' ...
                    'Red STFT lines = high-band candidates, NOT expert murmur labels.'], ...
                    char(pid),pscore,sum(member),settings.threshold,patientTxt,char(ref), ...
                    recordingTxt,char(refRecording)));
                if strcmpi(sp,'Test')
                    set(status,'String','TEST display only. The patient rule was selected on Validation; no independent test-performance claim.');
                else
                    set(status,'String',['Loaded ' char(id) '. Expert intervals and candidate regions are distinct.']);
                end
            end
        catch ME
            errordlg(ME.message,'Integrated GUI error');
        end
    end
end
