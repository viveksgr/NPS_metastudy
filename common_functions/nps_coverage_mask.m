function [keepVox, pct] = nps_coverage_mask(volInfo, varargin)
% NPS_COVERAGE_MASK  Voxel mask for "imaged by at least N% of the studies".
%
%   keepVox = nps_coverage_mask(volInfo)                  % >= 95%
%   [keepVox, pct] = nps_coverage_mask(volInfo, 'Coverage', 100)
%
% The voxelwise counterpart to nps_analysis_atlas: same coverage map, same
% threshold, but returned as a logical index into a data object's voxel list
% rather than as an ROI basis. Pass the volInfo of the object you are masking
% (data_cell2{i}.volInfo, or the one stored in the voxel datamat).
%
% THE THRESHOLD IS COARSER THAN IT LOOKS. Coverage can only take the values
% k/nStudy, so with 37 studies the steps are 2.7% apart: 100%, 97.3%, 94.6%...
% Any cut in (94.6, 97.3] selects the SAME voxels, and the default 95% is
% exactly "at most one study missing". In-brain that keeps 85.0% of voxels,
% against 76.3% at a 100% cut and 95.7% at 90%.
%
% Errors rather than guessing if the coverage map is on a different grid from
% volInfo: a mask that is silently one voxel off is worse than no mask.
%
% Options
%   'Coverage'  %-of-studies cut-off (default 95; 0 returns all true)
%   'CovMap'    coverage NIfTI (default data/coverage_pct.nii, else
%               outputs/coverage_pct.nii)
%
% See also NPS_ANALYSIS_ATLAS, WRITE_COVERAGE_NII, BUILD_COVERAGE_MAP.

p = inputParser;
addParameter(p,'Coverage',95,@(x)isnumeric(x)&&isscalar(x)&&x>=0&&x<=100);
addParameter(p,'CovMap',nps_path('data/coverage_pct.nii'));
parse(p,varargin{:}); cfg = p.Results;

if cfg.Coverage <= 0
    keepVox = true(volInfo.n_inmask,1); pct = []; return
end

f = cfg.CovMap;
if exist(f,'file')~=2
    alt = nps_path('outputs/coverage_pct.nii');
    if exist(alt,'file')==2, f = alt; end
end
assert(exist(f,'file')==2, ...
    ['nps_coverage_mask: no coverage map at %s or outputs/coverage_pct.nii ' ...
     '(written by build_dataframes step 6).'], cfg.CovMap);

ica_add_toolboxes();
cov = fmri_data(f, f);                       % own mask => the grid it was written on

assert(isequal(cov.volInfo.dim, volInfo.dim) && ...
       norm(cov.volInfo.mat - volInfo.mat, 'fro') < 1e-6, ...
    ['nps_coverage_mask: the coverage map is on grid %s and the data on %s. ' ...
     'write_coverage_nii writes in the ANALYSIS grid on purpose -- do not ' ...
     'resample one onto the other here, rebuild the map on the right grid.'], ...
    mat2str(cov.volInfo.dim), mat2str(volInfo.dim));

% Both are full-grid images, but their in-mask voxel lists need not be listed in
% the same order, so go through the volume index rather than assuming.
pct = zeros(volInfo.n_inmask,1);
[tf, loc] = ismember(volInfo.wh_inmask, cov.volInfo.wh_inmask);
pct(tf) = double(cov.dat(loc(tf)));
keepVox = pct >= cfg.Coverage - 1e-9;
end
