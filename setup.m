% SETUP  Put the analysis functions and datasets on the MATLAB path.
% Run once per session before calling run_* / make_* from anywhere.
%   >> setup
% load('datamat.mat') then resolves via the path; figures/caches go to outputs/.
%
% Works from ANY current directory: the paths below are derived from this file's
% own location, not from pwd. Scripts still write to <repo>/outputs and
% <repo>/data regardless of where you run them from -- see nps_path.

nps_root_ = fileparts(mfilename('fullpath'));
addpath(genpath(fullfile(nps_root_,'common_functions')));  % run_* analyses + plot* helpers (incl. subfolders, e.g. bar_plots/)
addpath(nps_root_);            % build_dataframes, run_ica, run_displays, setup
addpath(fullfile(nps_root_,'data'));   % datamat.mat, datamat_old.mat (load searches path)
if ~exist(fullfile(nps_root_,'outputs'),'dir'), mkdir(fullfile(nps_root_,'outputs')); end
clear nps_root_
