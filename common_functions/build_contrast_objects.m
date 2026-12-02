function out = build_contrast_objects(cfg, varargin)
% BUILD_CONTRAST_OBJECTS  Harvest the imaging contrasts and make the 3 pipelines.
%
%   out = build_contrast_objects(cfg)
%   out = build_contrast_objects(cfg, 'Pipelines',{'raw','sc'})
%
% cfg from nps_study_config. Returns a struct of 1x43 cells of CANlab fmri_data
% objects, in canonical intervention order, all on a common voxel grid:
%
%   out.data_cell     raw          harvested, analgesia-signed, aligned
%   out.data_cell_sc  L2-rescaled  + rescale(obj,'l2norm_images') per image
%   out.data_cell2    WM/CSF       + normalize_gm_by_wm_csf, applied to _sc
%
% Pipeline order matters and is deliberate: the WM/CSF pipeline is built ON TOP
% of the L2-rescaled one, not on raw. (The comment in the original Basic_code.m
% said "CSF removal on unnormalized data", but the code applied it to the already
% rescaled cell, and the shipped data/contrast_cells.mat matches that: the masked
% per-image L2 has cv 2.94 for raw, 0.17 for _sc and 0.19 for _2.)
%
% Sign convention: cfg.idx_vec flips the non-placebo contrasts so every arm is
% low-minus-high pain (analgesia). The Zunhammer placebo block is already signed
% that way and is appended unflipped.
%
% Options
%   'Pipelines'  which pipelines to RETURN, a subset of {'raw','sc','csf'}
%                (default all three). 'csf' still builds 'sc' internally, since
%                it is derived from it, but only returns it if you asked for it --
%                so 'Pipelines',{'csf'} gives back data_cell2 alone and frees the
%                other two as it goes, which is what build_dataframes wants when
%                it is only persisting data_cell2.
%   'Rescale'    rescale mode for the _sc pipeline (default 'l2norm_images';
%                'csf_mean_var' and 'prctileimages' are the other options tried)
%   'RefIdx'     reference image index for alignFmriDataToReference (default 2)
%   'Coverage'   also return out.fracSub (nVox x 43 single) and out.covVolInfo,
%                the per-voxel fraction of each arm's subjects with usable data.
%                Default true. Computed on the RAW aligned cell because no later
%                pipeline preserves it -- see build_coverage_map.
%   'Verbose'    default true
%
% See also NPS_STUDY_CONFIG, BUILD_DATAFRAMES, BUILD_COVERAGE_MAP,
% ALIGNFMRIDATATOREFERENCE.

p = inputParser;
addParameter(p,'Pipelines',{'raw','sc','csf'},@(x)iscellstr(x)||isstring(x));
addParameter(p,'Rescale','l2norm_images',@(x)ischar(x)||isstring(x));
addParameter(p,'RefIdx',2,@(x)isnumeric(x)&&isscalar(x));
addParameter(p,'Coverage',true,@islogical);
addParameter(p,'Verbose',true,@islogical);
parse(p,varargin{:});
vb = p.Results.Verbose;
req  = cellstr(p.Results.Pipelines);          % what the caller wants back
need = req;                                    % what has to be computed
if ismember('csf',need), need = union(need,{'sc'}); end

% ---- harvest ----
if vb, fprintf('[imaging] harvesting %d non-placebo study folders...\n', numel(cfg.Idx)); end
BigDat_f = harvest_canlab_funccols(cfg.studydir, cfg.Idx);
assert(numel(BigDat_f)==numel(cfg.idx_vec), ...
    ['build_contrast_objects: harvested %d non-placebo contrasts but idx_vec ' ...
     'has %d signs'], numel(BigDat_f), numel(cfg.idx_vec));
for ii = 1:numel(BigDat_f)
    BigDat_f{ii}.dat = BigDat_f{ii}.dat .* cfg.idx_vec(ii);   % -> analgesia
end

if vb, fprintf('[imaging] harvesting %d placebo study folders...\n', cfg.nplac); end
Idx2 = num2cell(ones(cfg.nplac,1));
BigDat_f2 = harvest_canlab_funccols(cfg.studydir2, Idx2);     % already analgesia
assert(numel(BigDat_f2)==cfg.nplac, ...
    'build_contrast_objects: harvested %d placebo contrasts, expected %d', ...
    numel(BigDat_f2), cfg.nplac);

BigDat_f = cat(2, BigDat_f, BigDat_f2);
% No drop: all 43 arms are kept, including the neural-only one, which is the
% whole point of retaining it -- every neural analysis and every LOSO split
% gains that study. See nps_study_config.
assert(numel(BigDat_f)==cfg.nInterv, ...
    'build_contrast_objects: harvested %d contrasts, expected %d', ...
    numel(BigDat_f), cfg.nInterv);
if vb, fprintf('[imaging] kept index/indices %s (%s)\n', mat2str(cfg.noBehavIdx), cfg.noBehavReason); end

% ---- common voxel grid ----
if vb, fprintf('[imaging] aligning %d objects to reference %d...\n', ...
        numel(BigDat_f), p.Results.RefIdx); end
dc = alignFmriDataToReference(BigDat_f, p.Results.RefIdx);
clear BigDat_f
nv = cellfun(@(o) size(o.dat,1), dc);
assert(all(nv==nv(1)), ...
    'build_contrast_objects: alignment left mismatched voxel counts (%d..%d)', ...
    min(nv), max(nv));

out = struct();
out.nSub = cellfun(@(o) size(o.dat,2), dc)';

% ---- coverage bookkeeping, while missing voxels are still marked ----
% THIS HAS TO HAPPEN HERE. Out-of-FOV voxels come back from resample_space as
% exact zeros, but normalize_gm_by_wm_csf shifts and scales the WHOLE image, so
% in data_cell2 those zeros are a nonzero constant and coverage is gone for good
% -- which is why the saved contrast_cells.mat looks like 100% coverage
% everywhere. Cheap (one pass, ~57 MB as single) and it is the only chance.
if p.Results.Coverage
    out.fracSub = zeros(nv(1), numel(dc), 'single');
    for i = 1:numel(dc)
        d = dc{i}.dat;
        out.fracSub(:,i) = single(mean(isfinite(d) & d~=0, 2));
    end
    out.covVolInfo = dc{1}.volInfo;
end
if vb, fprintf('[imaging] %d voxels x %d subjects total\n', nv(1), sum(out.nSub)); end

if ismember('raw',req), out.data_cell = dc; end

% ---- L2-rescaled ----
% Held in a local, not in `out`, so that asking for 'csf' alone does not hand
% back (and keep alive) a second ~3 GB copy of the whole dataset.
dsc = {};
if ismember('sc',need)
    if vb, fprintf('[imaging] rescaling (%s)...\n', char(p.Results.Rescale)); end
    md = char(p.Results.Rescale);
    dsc = cellfun(@(o) rescale(o, md), dc, 'UniformOutput', false);
    if ismember('sc',req), out.data_cell_sc = dsc; end
end
if ~ismember('raw',req), clear dc; end

% ---- WM/CSF regressed, on top of the rescaled cell ----
if ismember('csf',req)
    if vb, fprintf('[imaging] regressing WM/CSF...\n'); end
    out.data_cell2 = cellfun(@(o) normalize_gm_by_wm_csf(o), dsc, 'UniformOutput', false);
end
clear dsc
end
