%% Vibrotactile chamber analysis
% Set rawDir and liveDir before running to skip the folder dialogs.

%% 0. Data folders
if ~exist('rawDir','var') || isempty(rawDir)
    rawDir=uigetdir(pwd,'Cadaver calibration folder (Pos1_Accelerometers.bin ... Pos5)');
end
if isequal(rawDir,0), error('No cadaver calibration folder selected.'); end
if ~exist('liveDir','var') || isempty(liveDir)
    liveDir=uigetdir(pwd,'Awake-rat session folder (ProcessedData.mat, CombinedVibroAcc*.bin)');
end
if isequal(liveDir,0), error('No awake-rat session folder selected.'); end
assert(isfolder(rawDir) && isfolder(liveDir),'The two input folders must exist.');

here = fileparts(mfilename('fullpath'));
if isempty(here) && usejava('desktop'), here = fileparts(matlab.desktop.editor.getActiveFilename); end
addpath(fullfile(here,'analysis'));
if ~exist('out','var') || isempty(out), out=fullfile(here,'output'); end

%% 1. Cadaver calibration
calibration(rawDir,out);

%% 2. Lateral displacement
lateral_motion(rawDir,out);

%% 3. Awake-rat platform motion
live_motion(liveDir,fullfile(out,'trains.mat'),fullfile(out,'calibration.mat'),fullfile(out,'live'));
compare_platform_motion(rawDir,fullfile(out,'calibration.mat'),fullfile(out,'trains.mat'), ...
    fullfile(out,'live','isolated_panel_d_analysis.mat'),fullfile(out,'live'));

%% 4. Figure 1d
plot_figure1(fullfile(out,'calibration.mat'),fullfile(out,'panels'));

%% 5. Figure 2
plot_figure2(rawDir,fullfile(out,'calibration.mat'),fullfile(out,'panels'));

%% 6. Figure 3
plot_figure3(rawDir,fullfile(out,'calibration.mat'),fullfile(out,'trains.mat'), ...
    fullfile(out,'live','isolated_panel_d_analysis.mat'),fullfile(out,'panels'));

%% 7. Optional author-held layouts
% Set layoutDir to render the full Figures 1 and 2.
if exist('layoutDir','var') && ~isempty(layoutDir)
    render_figures(layoutDir,fullfile(out,'figures'));
end
