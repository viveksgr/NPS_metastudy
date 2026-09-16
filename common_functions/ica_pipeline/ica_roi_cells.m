function [roi_mat, atlas_info] = ica_roi_cells(contrast_cells_mat, varargin)
% ICA_ROI_CELLS  Path to the ROI cache the ICA pipeline's 'roi' basis loads.
%
%   S = load(ica_roi_cells(), 'contrastCells', 'StudyID');
%   [f, ai] = ica_roi_cells([], 'Coverage', 0);      % unrestricted basis
%
% Every 'roi' step wants contrastCells + StudyID + Group_labels. Those live in
% a small per-coverage cache (~6 MB) rather than in the 3.5 GB
% data/contrast_cells.mat, which is slow to open and does not reliably carry
% contrastCells at all -- see ica_ensure_contrastcells for why. This resolves to
% the cache for the requested coverage rule, building it on first use.
%
%   contrast_cells_mat  source to build from if the cache is missing
%                       (default data/contrast_cells.mat; [] for the default)
%
% Name-value options are passed through to ica_ensure_contrastcells; the ones
% that matter are 'Coverage' (default 95) and 'MinFrac' (default 0.5).
%
% See also ICA_ENSURE_CONTRASTCELLS, NPS_ANALYSIS_ATLAS.

if nargin < 1 || isempty(contrast_cells_mat)
    contrast_cells_mat = nps_path('data/contrast_cells.mat');
end
roi_mat = ica_ensure_contrastcells('contrast_cells', contrast_cells_mat, varargin{:});
if nargout > 1
    L = load(roi_mat,'atlas_info'); atlas_info = L.atlas_info;
end
end
