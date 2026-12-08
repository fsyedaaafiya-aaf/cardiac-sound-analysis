% Verify the missing-annotation recording is present in the full manifest.
root=fileparts(fileparts(mfilename('fullpath')));
M=readtable(fullfile(root,'shared','recording_manifest_with_splits.csv'),'TextType','string');
ids=strtrim(string(M.recording_id));
ix=find(strcmpi(ids,"50782_MV_1"));
assert(numel(ix)==1,'Expected exactly one 50782_MV_1 manifest row');
assert(strtrim(string(M.split(ix)))=="Validation",'Incorrect manifest split');
fprintf('PASS: %s | Split: %s | WAV: %s\n',char(ids(ix)),char(string(M.split(ix))),char(string(M.wav_file(ix))));
