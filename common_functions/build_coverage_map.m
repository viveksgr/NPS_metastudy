function COV = build_coverage_map(dc, cfg, varargin)
% BUILD_COVERAGE_MAP  What fraction of studies actually image each voxel?
%
%   COV = build_coverage_map(dc, cfg)                 % dc = RAW aligned cell
%   COV = build_coverage_map([], cfg, 'FracSub', F)   % from cached fractions
%   COV = build_coverage_map(dc, cfg, 'MinSubjFrac', 0.8)
%
% The studies here were acquired on very different grids and field-of-views
% (91x109x91 down to 47x56x28) and alignFmriDataToReference resamples them all
% onto ONE reference grid. Voxels a study never imaged come back as exact zeros.
% This counts them: for each voxel, the percentage of studies with usable data.
%
% MUST BE CALLED ON THE RAW ALIGNED CELL, NOT data_cell2. normalize_gm_by_wm_csf
% applies its shift and scale to the WHOLE image, so an uncovered voxel's 0
% becomes a nonzero constant and the coverage information is destroyed -- which
% is why data_cell2 looks like it has 100% coverage everywhere. Nothing in the
% saved contrast_cells.mat can reconstruct this; it has to come from step 2.
%
% REPORT THE IN-BRAIN NUMBER, NOT THE WHOLE-GRID ONE. The reference grid has
% 329694 voxels and is generous -- it includes skull, neck and air. On the whole
% grid a quarter of voxels sit below 40% coverage, which looks alarming and is
% almost entirely meaningless: 98.5% of those voxels are outside gray matter.
% Restricted to GM, mean coverage is 99%, 82.5% of voxels are imaged by ALL 37
% studies and 98.6% by at least 90% of them. Both are printed; only the second
% belongs in a caption.
%
% Where GM coverage does drop, it drops in the expected places -- ventral
% temporal pole, OFC, frontal pole, superior parietal and the vertex -- i.e.
% susceptibility dropout and field-of-view cutoff, not anything about the
% interventions.
%
% UNIT IS THE STUDY, NOT THE ARM. Arms from the same paper are the same subjects
% on the same scanner, so counting all 43 would weight multi-arm papers twice
% for what is one acquisition. A study counts as covering a voxel if ANY of its
% arms does. Pass 'Unit','arm' for the 43-arm version.
%
% Inputs
%   dc   1 x nArm cell of RAW aligned fmri_data objects (from
%        build_contrast_objects / alignFmriDataToReference). Pass [] when
%        supplying 'FracSub'.
%   cfg  from nps_study_config (uses .StudyID, .ColNames, .nInterv)
%
% Options
%   'FracSub'     nVox x nArm precomputed subject fractions, to skip the
%                 recount (this is what gets cached, so the threshold can be
%                 changed later without re-harvesting 1758 images)
%   'MinSubjFrac' an arm covers a voxel when at least this fraction of its
%                 subjects have usable data there (default 0.5). Guards against
%                 one subject's dropout deleting a voxel for a whole arm.
%   'VolInfo'     volInfo for the output image (defaults to dc{1}.volInfo)
%   'Unit'        'study' (default) or 'arm'
%   'NSub'        per-arm subject counts, for the summary table when only
%                 'FracSub' is given (the counts cannot be recovered from it)
%   'BrainMask'   mask image for the in-brain summary (default
%                 brainmask_canlab.nii -- WHOLE brain, not gray matter: whether
%                 the scanner saw a voxel is a field-of-view property, not a
%                 tissue one, and a GM mask also renders as visual speckle.
%                 Set [] to skip the in-brain pass.
%   'Atlas'       atlas name for the per-region table (default
%                 'canlab2024_coarse_fmriprep20_2mm'; [] to skip)
%   'Verbose'     default true
%
% Output COV
%   .pct        fmri_data on the reference grid, values 0-100 (% of units)
%   .n          nVox x 1 count of units covering each voxel
%   .fracSub    nVox x nArm subject fractions (cache this)
%   .armMask    nVox x nArm logical, after MinSubjFrac
%   .unitMask   nVox x nUnit logical (study- or arm-level)
%   .nUnit .unit .minSubjFrac .nVox
%   .gmIdx      nVox x 1 logical, the brain mask used for the in-brain summary
%   .summary    per-arm table: name, study, n subjects, % of grid covered
%   .byRegion   per-region table: region, nVox, mean % coverage (atlas order),
%                 sorted worst-first. Empty if 'Atlas' was [].
%
% See also BUILD_CONTRAST_OBJECTS, PLOT_COVERAGE_MAP, BUILD_DATAFRAMES.

p = inputParser;
addParameter(p,'FracSub',[],@(x)isempty(x)||isnumeric(x));
addParameter(p,'MinSubjFrac',0.5,@(x)isnumeric(x)&&isscalar(x)&&x>0&&x<=1);
addParameter(p,'VolInfo',[],@(x)isempty(x)||isstruct(x));
addParameter(p,'Unit','study',@(x)any(strcmpi(x,{'study','arm'})));
addParameter(p,'NSub',[],@(x)isempty(x)||isnumeric(x));
addParameter(p,'BrainMask','brainmask_canlab.nii',@(x)isempty(x)||ischar(x)||isstring(x));
addParameter(p,'Atlas','canlab2024_coarse_fmriprep20_2mm',@(x)isempty(x)||ischar(x)||isstring(x));
addParameter(p,'Verbose',true,@islogical);
parse(p,varargin{:});
vb   = p.Results.Verbose;
mf   = p.Results.MinSubjFrac;
unit = lower(p.Results.Unit);

nA = cfg.nInterv;
F  = p.Results.FracSub;
vi = p.Results.VolInfo;

if isempty(F)
    assert(~isempty(dc), ...
        'build_coverage_map: need either the raw aligned cell or ''FracSub''');
    assert(numel(dc)==nA, 'build_coverage_map: %d arms, expected %d', numel(dc), nA);
    nV = size(dc{1}.dat,1);
    F  = zeros(nV, nA, 'single');
    nSub = zeros(1,nA);
    for i = 1:nA
        d = double(dc{i}.dat);
        assert(size(d,1)==nV, ...
            ['build_coverage_map: arm %d has %d voxels but arm 1 has %d -- the ' ...
             'cell is not aligned to a common grid'], i, size(d,1), nV);
        % "usable" = finite AND not an exact zero. Exact zeros are how
        % resample_space marks out-of-FOV; a genuine contrast value is never
        % bit-exactly 0.
        F(:,i) = single(mean(isfinite(d) & d~=0, 2));
        nSub(i) = size(d,2);
    end
    if isempty(vi), vi = dc{1}.volInfo; end
else
    F = single(F);
    assert(size(F,2)==nA, 'build_coverage_map: FracSub has %d columns, expected %d', ...
        size(F,2), nA);
    nV = size(F,1);
    nSub = p.Results.NSub;
    if isempty(nSub), nSub = nan(1,nA); end
    assert(numel(nSub)==nA, 'build_coverage_map: NSub has %d entries, expected %d', ...
        numel(nSub), nA);
    assert(~isempty(vi) || ~isempty(dc), ...
        'build_coverage_map: with ''FracSub'' you must also pass ''VolInfo''');
    if isempty(vi), vi = dc{1}.volInfo; end
end

armMask = F >= mf;

% ---- collapse arms to units ----
sid = cfg.StudyID(:);
assert(numel(sid)==nA, 'build_coverage_map: StudyID has %d entries, expected %d', ...
    numel(sid), nA);
switch unit
    case 'arm'
        unitMask = armMask;
    case 'study'
        uid = unique(sid, 'stable');
        unitMask = false(nV, numel(uid));
        for u = 1:numel(uid)
            unitMask(:,u) = any(armMask(:, sid==uid(u)), 2);
        end
end
nU = size(unitMask,2);

n   = sum(unitMask, 2);
pct = 100 * double(n) / nU;

COV = struct();
COV.pct = fmri_data(image_vector('volInfo', vi, 'dat', pct));
COV.n = n; COV.fracSub = F; COV.armMask = armMask; COV.unitMask = unitMask;
COV.nUnit = nU; COV.unit = unit; COV.minSubjFrac = mf; COV.nVox = nV;
COV.volInfo = vi;

COV.summary = table( ...
    string(cfg.ColNames(:)), sid, nSub(:), 100*mean(armMask,1)', ...
    'VariableNames', {'arm','study','nSubj','pctGridCovered'});

% ---- in-brain summary ----
% The whole-grid figure is dominated by skull and air, so it understates
% coverage badly. This is the number that means anything.
COV.gmIdx = true(nV,1);
bm = p.Results.BrainMask;
if ~isempty(bm)
    try
        gm = fmri_data(which(char(bm)));
        gm = resample_space(gm, COV.pct);
        COV.gmIdx = gm.dat(:) > 0.5;
    catch ME
        warning('build_coverage_map:mask', ...
            'could not load brain mask "%s" (%s); in-brain summary is whole-grid', ...
            char(bm), ME.message);
    end
end

% ---- per-region table ----
COV.byRegion = table();
at = p.Results.Atlas;
if ~isempty(at)
    try
        A = resample_space(load_atlas(char(at)), COV.pct);
        lab = A.dat(:);
        reg = strings(0,1); nv = []; mp = [];
        for k = 1:numel(A.labels)
            ix = lab==k;
            if sum(ix) < 200, continue; end      % skip slivers left by resampling
            reg(end+1,1) = string(A.labels{k}); %#ok<AGROW>
            nv(end+1,1)  = sum(ix);             %#ok<AGROW>
            mp(end+1,1)  = mean(pct(ix));       %#ok<AGROW>
        end
        COV.byRegion = sortrows(table(reg, nv, mp, ...
            'VariableNames', {'region','nVox','meanPctCoverage'}), 'meanPctCoverage');
    catch ME
        warning('build_coverage_map:atlas', ...
            'could not build the per-region table from "%s" (%s)', char(at), ME.message);
    end
end

if vb
    u = unit; if strcmp(u,'study'), up = 'studies'; else, up = 'arms'; end
    fprintf(['[coverage] %d voxels | unit = %s (n = %d) | an arm covers a voxel ' ...
             'when >=%.0f%% of its subjects do\n'], nV, unit, nU, 100*mf);
    fprintf('%-28s %12s %12s\n', 'voxels imaged by at least', 'whole grid', 'in brain');
    for t = [100 90 75 50]
        fprintf('  %3d%% of %-18s %11.1f%% %11.1f%%\n', t, up, ...
            100*mean(pct >= t-eps), 100*mean(pct(COV.gmIdx) >= t-eps));
    end
    fprintf('  %-24s %11.1f%% %11.1f%%\n', 'mean coverage', mean(pct), ...
        mean(pct(COV.gmIdx)));
    fprintf(['  NB the whole-grid column is mostly skull and air (%.1f%% of ' ...
             'sub-90%% voxels are outside the brain mask) -- quote the in-brain ' ...
             'column.\n'], 100*mean(~COV.gmIdx(pct<90)));
    if ~isempty(COV.byRegion)
        fprintf('  thinnest regions: %s\n', strjoin(compose('%s (%.0f%%)', ...
            COV.byRegion.region(1:min(5,height(COV.byRegion))), ...
            COV.byRegion.meanPctCoverage(1:min(5,height(COV.byRegion))))', ', '));
    end
end
end
