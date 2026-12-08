%% CEN/BME464 - Start Integrated CirCor DSP Project
root = fileparts(mfilename('fullpath'));
addpath(fullfile(root,'shared'));
addpath(fullfile(root,'gui'));
addpath(fullfile(root,'scripts'));
assert(isfile(fullfile(root,'shared','recording_manifest_with_splits.csv')), 'Shared manifest missing.');
assert(isfile(fullfile(root,'results','combined_dsp_val.csv')), 'Combined Validation features missing.');
assert(exist('butter','file')~=0 && exist('spectrogram','file')~=0, ...
       'Signal Processing Toolbox is required.');
CirCor_Integrated_GUI();
