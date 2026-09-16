function [vals, armIdx, info] = extract_subject_roi_values(maskIdx, cfg, varargin)
% EXTRACT_SUBJECT_ROI_VALUES  Per-subject mean over a set of voxels.
%
%   [vals, armIdx] = extract_subject_roi_values(maskIdx, cfg)
%   [...] = extract_subject_roi_values(maskIdx, cfg, 'Cache', 'outputs/x.mat')
%
% maskIdx is a logical (or index) vector on the ANALYSIS grid -- the same
% 329694-voxel space as data_cell2, armMean and the coverage masks. Returns one
% value per subject (mean of the analgesia contrast over those voxels), in the
% canonical arm order, plus the arm index of each subject.
%
% Reads data_cell2 ONE ARM AT A TIME through matfile, so peak memory is one
% arm (~60 MB) rather than the 3.3 GB cell. Still takes a few minutes, because
% the bottleneck is pulling 43 compressed v7.3 arrays off disk -- hence the
% cache.
%
% THE CACHE STORES THE MASK IT WAS BUILT FROM and refuses to serve a cache
% built from different voxels. A silently stale cache here would attach the
% wrong subject values to a figure, which is far worse than recomputing.
%
% Options
%   'CCMat'    voxelwise cell (default data/contrast_cells.mat)
%   'Var'      variable name inside it (default 'data_cell2')
%   'Cache'    path to read/write; [] disables caching
%   'Force'    recompute even if a matching cache exists (default false)
%   'Verbose'  default true
%
% Output
%   vals    nSubj x 1 subject means over the mask
%   armIdx  nSubj x 1 arm index (1..43)
%   info    struct: .nVox .nSubj .ccmat .maskIdx
%
% See also RUN_CLASS_GLM, PLOT_OMNIBUS_F_FIGURE, BUILD_COVERAGE_MAP.

p = inputParser;
addParameter(p,'CCMat',nps_path('data/contrast_cells.mat'),@(x)ischar(x)||isstring(x));
addParameter(p,'Var','data_cell2',@(x)ischar(x)||isstring(x));
addParameter(p,'Cache',[],@(x)isempty(x)||ischar(x)||isstring(x));
addParameter(p,'Force',false,@islogical);
addParameter(p,'Verbose',true,@islogical);
parse(p,varargin{:});
vb = p.Results.Verbose;

mi = find(maskIdx(:));
assert(~isempty(mi), 'extract_subject_roi_values: the mask is empty');

cachePath = p.Results.Cache;
if ~isempty(cachePath), cachePath = nps_path(char(cachePath)); end

% ---- cache, validated against the mask ----
if ~isempty(cachePath) && ~p.Results.Force && exist(cachePath,'file')
    S = load(cachePath);
    if isfield(S,'maskIdx') && isequal(S.maskIdx(:), mi)
        vals = S.vals; armIdx = S.armIdx; info = S.info;
        if vb
            fprintf('[roi vals] cache hit: %d subjects over %d voxels (%s)\n', ...
                numel(vals), numel(mi), cachePath);
        end
        return
    elseif vb
        fprintf(['[roi vals] cache at %s was built from a DIFFERENT mask ' ...
                 '(%d vs %d voxels) -- recomputing\n'], cachePath, ...
                 numel(S.maskIdx), numel(mi));
    end
end

cc = char(p.Results.CCMat);
assert(exist(cc,'file')==2, 'extract_subject_roi_values: no such file: %s', cc);
m = matfile(cc);
vn = char(p.Results.Var);

nA = cfg.nInterv;
vals = []; armIdx = [];
t0 = tic;
for i = 1:nA
    o = m.(vn)(1,i); o = o{1};
    d = double(o.dat);
    assert(max(mi) <= size(d,1), ...
        ['extract_subject_roi_values: mask index %d exceeds arm %d''s %d voxels ' ...
         '-- the mask is not on this grid'], max(mi), i, size(d,1));
    v = mean(d(mi,:), 1)';
    vals   = [vals; v];                        %#ok<AGROW>
    armIdx = [armIdx; repmat(i, numel(v), 1)]; %#ok<AGROW>
    if vb && mod(i, 10) == 0
        fprintf('  arm %2d/%d (%.0f s)\n', i, nA, toc(t0));
    end
end

info = struct('nVox', numel(mi), 'nSubj', numel(vals), 'ccmat', cc, 'maskIdx', mi);
if vb
    fprintf('[roi vals] %d subjects over %d voxels in %.0f s\n', ...
        numel(vals), numel(mi), toc(t0));
end

if ~isempty(cachePath)
    d0 = fileparts(cachePath);
    if ~isempty(d0) && ~exist(d0,'dir'), mkdir(d0); end
    maskIdx = mi;
    save(cachePath, 'vals', 'armIdx', 'info', 'maskIdx', '-v7.3');
    if vb, fprintf('[roi vals] cached -> %s\n', cachePath); end
end
end
