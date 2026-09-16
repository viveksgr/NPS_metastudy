function [atlas, info] = nps_analysis_atlas(varargin)
% NPS_ANALYSIS_ATLAS  The ROI basis every analysis uses, restricted to voxels
% the studies actually imaged.
%
%   atlas          = nps_analysis_atlas();              % cached, coverage-restricted
%   [atlas, info]  = nps_analysis_atlas();              % + what was dropped
%   atlas          = nps_analysis_atlas('Coverage',0);  % unrestricted (all 518 ROIs)
%
% WHY THIS EXISTS. The studies were acquired on different fields of view, so a
% voxel at the temporal pole or the vertex may be imaged by only 30 of the 37
% studies. Averaging an ROI over all its voxels then mixes, within one number,
% regions estimated from very different subsets of the sample -- and a component
% can load on an ROI that most of the data never saw. This returns the atlas
% with those voxels removed, so every ROI mean is taken over voxels with near-
% complete coverage, and ROIs that lose too much of themselves are gone entirely
% rather than being silently represented by their well-covered fragment.
%
% THE THRESHOLD IS COARSER THAN IT LOOKS. Coverage can only take the values
% k/nStudy, so with 37 studies the steps are 2.7% apart: 100%, 97.3%, 94.6%, ...
% A cut anywhere in (94.6, 97.3] selects the SAME voxels. The default 95% is
% therefore exactly "at most one study missing". In-brain, that keeps 85.0% of
% voxels, against 76.3% at a 100% cut and 95.7% at 90%.
%
% ROIs that straddle the mask are averaged over their surviving voxels only, and
% dropped when they keep less than 'MinFrac' of their volume (default 0.5): a
% mean over a third of an ROI is a biased sample of it wearing the whole ROI's
% name. At the defaults this leaves 459 of 518 ROIs.
%
% The result is cached (keyed by threshold + MinFrac), because resampling and
% re-counting the atlas takes ~30 s and every ROI step needs the same object.
%
% Name-value options:
%   'Coverage'  % -of-studies voxel cut-off (default 95). 0 = no restriction,
%               which returns the plain atlas and an empty-drop info.
%   'MinFrac'   drop an ROI keeping less than this fraction of its voxels
%               (default 0.5)
%   'CovMap'    coverage map NIfTI (default data/coverage_pct.nii, written by
%               build_dataframes step 6 in the ANALYSIS grid)
%   'AtlasName' default 'canlab2024_coarse_fmriprep20_2mm'
%   'CacheDir'  default outputs/ica_cache
%   'Force'     rebuild the cache (default false)
%
% info: .nBefore .nAfter .kept (indices into the FULL atlas) .dropped
%       .table (per-ROI: Region, nVox, nVoxKept, fracKept, meanCoverage, kept)
%       .coverage .minFrac .voxKeptFrac
%
% See also BUILD_COVERAGE_MAP, WRITE_COVERAGE_NII, ICA_ENSURE_CONTRASTCELLS.

p = inputParser;
addParameter(p,'Coverage',95,@(x)isnumeric(x)&&isscalar(x)&&x>=0&&x<=100);
addParameter(p,'MinFrac',0.5,@(x)isnumeric(x)&&isscalar(x)&&x>=0&&x<=1);
addParameter(p,'CovMap',nps_path('data/coverage_pct.nii'));
addParameter(p,'AtlasName','canlab2024_coarse_fmriprep20_2mm');
addParameter(p,'CacheDir',nps_path('outputs/ica_cache'));
addParameter(p,'Force',false,@islogical);
parse(p,varargin{:}); cfg = p.Results;
ica_add_toolboxes();

if ~exist(cfg.CacheDir,'dir'), mkdir(cfg.CacheDir); end
plain = fullfile(cfg.CacheDir,'atlas_coarse.mat');

% ---- the unrestricted atlas (the existing cache, kept as-is) ----
if exist(plain,'file'), L=load(plain,'atlas'); A0=L.atlas;
else, A0 = load_atlas(cfg.AtlasName); atlas=A0; save(plain,'atlas','-v7.3'); clear atlas; end %#ok<NASGU>

if cfg.Coverage <= 0
    atlas = A0;
    info = struct('nBefore',num_regions(A0),'nAfter',num_regions(A0), ...
        'kept',(1:num_regions(A0))','dropped',[],'table',table(), ...
        'coverage',0,'minFrac',cfg.MinFrac,'voxKeptFrac',1);
    return
end

cf = fullfile(cfg.CacheDir, sprintf('atlas_cov%g_f%g.mat', cfg.Coverage, 100*cfg.MinFrac));
if exist(cf,'file') && ~cfg.Force
    L = load(cf,'atlas','info'); atlas = L.atlas; info = L.info; return
end

% write_coverage_nii writes into outputs/; a copy is normally kept in data/.
% Accept either, so the atlas does not depend on which one was tidied where.
if exist(cfg.CovMap,'file')~=2
    alt = nps_path('outputs/coverage_pct.nii');
    if exist(alt,'file')==2, cfg.CovMap = alt; end
end
assert(exist(cfg.CovMap,'file')==2, ...
    ['nps_analysis_atlas: no coverage map at %s or outputs/coverage_pct.nii. ' ...
     'It is written by build_dataframes step 6 (write_coverage_nii) from the ' ...
     'cached coverage fractions, which only step 2 can produce.'], cfg.CovMap);

% Load the coverage map on its OWN grid -- fmri_data would otherwise re-mask it
% with the default brain mask, which silently zeroes the brainstem and lower
% cerebellum and makes them look uncovered when they are merely out-of-mask.
cov = fmri_data(cfg.CovMap, cfg.CovMap);

% Resample the ATLAS onto the coverage grid, not the other way round. That grid
% IS the analysis grid -- the one data_cell2 lives on and the one
% extract_roi_averages would resample to anyway -- so ROI membership ends up
% defined exactly where the ROI means are taken. Going the other way also loses
% the inferior cerebellum and brainstem, which sit outside the atlas object's
% own voxel list and come back as 0 (reading as "uncovered" when they are only
% out-of-list).
Ag = resample_space(A0, cov, 'nearest');
lab = round(double(Ag.dat(:)));
cvec = double(cov.dat(:));
keepVox = cvec >= cfg.Coverage - 1e-9;

nR  = num_regions(A0);
nVox = zeros(nR,1); nKeptVox = zeros(nR,1); meanCov = nan(nR,1);
for r = 1:nR
    m = lab==r; nVox(r) = sum(m);
    if nVox(r)>0, nKeptVox(r) = sum(m & keepVox); meanCov(r) = mean(cvec(m)); end
end
fracKept = nKeptVox ./ max(nVox,1);
kept = find(nVox>0 & fracKept >= cfg.MinFrac);
assert(~isempty(kept), 'nps_analysis_atlas: coverage %g%% / MinFrac %g leaves no ROIs', ...
    cfg.Coverage, cfg.MinFrac);

% Restrict: blank the out-of-mask voxels, then keep only the surviving regions.
% Done on the analysis-grid copy, so the returned atlas needs no resampling when
% it meets data_cell2.
Am = Ag; Am.dat(~keepVox) = 0;
if ~isempty(Am.probability_maps), Am.probability_maps(~keepVox,:) = 0; end
atlas = select_atlas_subset(Am, kept);

info = struct();
info.nBefore = nR; info.nAfter = num_regions(atlas);
info.kept = kept(:); info.dropped = setdiff((1:nR)', kept(:));
info.coverage = cfg.Coverage; info.minFrac = cfg.MinFrac;
info.voxKeptFrac = mean(keepVox(lab>0));
info.table = table((1:nR)', string(A0.labels(:)), nVox, nKeptVox, fracKept, meanCov, ...
    ismember((1:nR)',kept), ...
    'VariableNames',{'Index','Region','nVox','nVoxKept','fracKept','meanCoverage','kept'});

assert(info.nAfter == numel(kept), ...
    'nps_analysis_atlas: asked for %d regions, select_atlas_subset returned %d', ...
    numel(kept), info.nAfter);

save(cf,'atlas','info','-v7.3');
fprintf(['[atlas] coverage >= %g%% (at most %.1f of %d studies missing), MinFrac %.2f: ' ...
         '%d -> %d ROIs, %.1f%% of in-atlas voxels kept\n'], ...
    cfg.Coverage, (100-cfg.Coverage)/100*37, 37, cfg.MinFrac, ...
    info.nBefore, info.nAfter, 100*info.voxKeptFrac);
end

function n = num_regions(a)
if isprop(a,'num_regions') && ~isempty(a.num_regions), n = a.num_regions;
else, n = numel(a.labels); end
end
