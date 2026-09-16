function pth = ica_roi_cells_path(coverage, minFrac)
% ICA_ROI_CELLS_PATH  Where the ROI cache for a given coverage rule lives.
%
%   pth = ica_roi_cells_path(95, 0.5)   % data/contrast_cells_roi_cov95_f50.mat
%   pth = ica_roi_cells_path(0,  0.5)   % data/contrast_cells_roi.mat
%
% The coverage rule changes both the NUMBER of ROI columns and what each one
% means, so it belongs in the filename: a restricted and an unrestricted basis
% must not be able to stand in for each other by accident.
%
% See also ICA_ENSURE_CONTRASTCELLS, NPS_ANALYSIS_ATLAS.

if nargin < 1 || isempty(coverage), coverage = 95; end
if nargin < 2 || isempty(minFrac),  minFrac  = 0.5; end
if coverage <= 0
    pth = nps_path('data/contrast_cells_roi.mat');
else
    pth = nps_path(sprintf('data/contrast_cells_roi_cov%g_f%g.mat', coverage, 100*minFrac));
end
end
