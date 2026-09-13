function M = qc_pipeline_metrics(dc, varargin)
% QC_PIPELINE_METRICS  Per-subject compartment metrics for one pipeline cell.
%
%   M = qc_pipeline_metrics(data_cell2)
%   M = qc_pipeline_metrics(dc, 'Masks', {...}, 'Verbose', false)
%
% For each intervention, returns per-subject summaries in the three tissue
% compartments that normalize_gm_by_wm_csf uses as its references. Feed the
% result to plotStudyMeansByGroup / plot_pipeline_qc_grid.
%
% Fields (each a 1 x nInterv cell of per-subject column vectors)
%   .gm       mean over gray-matter voxels           <- "the study mean"
%   .csf      mean over ventricle voxels
%   .wm       mean over white-matter voxels
%   .gmsd     SD across gray-matter voxels           <- "the distribution/scale"
%   .gm_csf   gm minus csf. NOTE: invariant to the WM/CSF shift -- see below.
% plus .nVox (per compartment) and .nSub.
%
% WHAT normalize_gm_by_wm_csf ACTUALLY DOES
%   Its own docstring says it normalizes GM voxels and copies non-GM through
%   "unchanged". That is not what happens. The core it calls,
%   normalize_gm_shift_scale, applies both corrections to the WHOLE image:
%
%       y_s = y_s - mu_nuis(s);          % shift, whole image
%       y_s = scale_factor(s) * y_s;     % scale, whole image
%
%   (its gm_idx line is commented out). So for every compartment
%   x' = k*(x - s), and therefore
%
%       gm' - csf' = k*(gm - csf)
%
%   The shift CANCELS in any difference between two compartments. .gm_csf can
%   only move by the scale factor, never by the shift, so it cannot show whether
%   the shift correction did anything -- verified empirically: the per-subject
%   ratio gm_csf'/gm_csf equals the ratio gmsd'/gmsd (i.e. k) at correlation
%   1.000000, max abs difference 3e-8.
%
%   The correction shows up in .gm instead: the shift is estimated from the
%   CSF/WM medians and removed from everything, so afterwards the GM mean is
%   CSF/WM-referenced and its spread across studies tightens (sd of the study
%   means 0.139 -> 0.090 on this dataset). .csf and .wm also move, for the same
%   whole-image reason. Use .gm as the diagnostic; .gm_csf is kept only because
%   it is cheap and occasionally useful as a scale-only probe.
%
% The masks are resampled ONCE from the first object and reused as logical
% indices: every object shares a voxel grid after alignFmriDataToReference, so
% per-object resampling would repeat identical work 42 times. The shared grid is
% asserted rather than assumed.
%
% See also PLOT_PIPELINE_QC_GRID, PLOTSTUDYMEANSBYGROUP, NORMALIZE_GM_BY_WM_CSF.

p = inputParser;
addParameter(p,'Masks', {'gray_matter_mask_sparse.img', ...
                         'canonical_white_matter.img', ...
                         'canonical_ventricles.img'}, @iscellstr);
addParameter(p,'Threshold', 0.5, @(x)isnumeric(x)&&isscalar(x));
addParameter(p,'Verbose', true, @islogical);
parse(p,varargin{:});
vb = p.Results.Verbose;
mk = p.Results.Masks;

dc = dc(:)';
nI = numel(dc);
nv = cellfun(@(o) size(o.dat,1), dc);
assert(all(nv==nv(1)), ...
    ['qc_pipeline_metrics: objects have %d..%d voxels. The cell must be on one ' ...
     'grid (post-alignFmriDataToReference) for a single mask to apply.'], ...
    min(nv), max(nv));

% ---- compartment masks, resampled once ----
if vb, fprintf('[qc] resampling %d compartment masks onto the shared grid...\n', numel(mk)); end
tmpl = dc{1};
idx = cell(1,numel(mk));
for i = 1:numel(mk)
    f = which(mk{i});
    assert(~isempty(f), ...
        'qc_pipeline_metrics: mask "%s" not on the path (needs CanlabCore).', mk{i});
    m = resample_space(image_vector('image_names', f), tmpl);
    v = m.dat(:);
    assert(numel(v)==nv(1), ...
        'qc_pipeline_metrics: mask "%s" resampled to %d voxels, grid has %d', ...
        mk{i}, numel(v), nv(1));
    idx{i} = isfinite(v) & v > p.Results.Threshold;
end
gmI = idx{1}; wmI = idx{2}; csfI = idx{3};
assert(any(gmI) && any(wmI) && any(csfI), ...
    'qc_pipeline_metrics: a compartment mask is empty on this grid (thresholds too high?)');
if vb
    fprintf('[qc] voxels: GM %d, WM %d, CSF %d (of %d)\n', ...
        sum(gmI), sum(wmI), sum(csfI), nv(1));
end

% ---- per-subject summaries ----
M = struct('gm',{cell(1,nI)}, 'wm',{cell(1,nI)}, 'csf',{cell(1,nI)}, ...
           'gmsd',{cell(1,nI)}, 'gm_csf',{cell(1,nI)});
nSub = nan(1,nI);
for ii = 1:nI
    D = double(dc{ii}.dat);
    nSub(ii) = size(D,2);
    g = D(gmI,:);
    M.gm{ii}     = mean(g, 1, 'omitnan')';
    M.gmsd{ii}   = std(g, 0, 1, 'omitnan')';
    M.wm{ii}     = mean(D(wmI,:),  1, 'omitnan')';
    M.csf{ii}    = mean(D(csfI,:), 1, 'omitnan')';
    M.gm_csf{ii} = M.gm{ii} - M.csf{ii};
    clear D g
end
M.nSub = nSub;
M.nVox = struct('gm',sum(gmI),'wm',sum(wmI),'csf',sum(csfI),'total',nv(1));
end
