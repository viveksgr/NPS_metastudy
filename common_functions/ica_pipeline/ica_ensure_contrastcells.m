function roi_mat = ica_ensure_contrastcells(varargin)
% ICA_ENSURE_CONTRASTCELLS  Make sure the small ROI cache for the ICA pipeline exists.
%
%   roi_mat = ica_ensure_contrastcells()               % default paths + coverage
%   roi_mat = ica_ensure_contrastcells('force',true)   % rebuild it
%   roi_mat = ica_ensure_contrastcells('Coverage',0)   % unrestricted, all 518 ROIs
%
% WHAT THIS FIXES
% The ROI arm of the ICA pipeline needs contrastCells (per-arm subjects x ROI
% averages). build_dataframes writes data_cell2 into data/contrast_cells.mat
% early (step 2) but only APPENDS contrastCells at the end (step 9), and only if
% DO_PARC ran in the same session. That append is a write into a 3.5 GB -v7.3
% (HDF5) file, which fails outright if any other MATLAB session still holds a
% handle on it -- so a rebuild can finish looking fine and leave a
% contrast_cells.mat with data_cell2 and no contrastCells.
%
% This builds the ROI averages from the saved data_cell2 and caches them in
% their OWN small file. Nothing writes to the 3.5 GB file, so the lock problem
% cannot recur, and every later ROI run loads ~6 MB instead of 3.5 GB.
%
% COVERAGE RESTRICTION (default on). The ROI means are taken over the
% coverage-restricted atlas from nps_analysis_atlas: voxels imaged by fewer than
% 'Coverage'% of the studies are excluded, and ROIs keeping less than 'MinFrac'
% of their volume are dropped. At the defaults that is 459 of 518 ROIs, so the
% cache -- and every IC built from it -- has 459 columns, not 518. The cache
% filename carries the setting, so a restricted and an unrestricted basis can
% coexist without one silently standing in for the other, and the stored
% atlas_info is checked on load.
%
% Name-value options:
%   'contrast_cells' source .mat (default data/contrast_cells.mat)
%   'out'            cache path (default from ica_roi_cells_path)
%   'Coverage'       voxel coverage cut-off in % (default 95; 0 = unrestricted)
%   'MinFrac'        drop ROIs keeping less than this fraction (default 0.5)
%   'atlas'          atlas name (default canlab2024_coarse_fmriprep20_2mm --
%                    the one build_dataframes step 7 uses; must match, or the
%                    ROI columns mean something different)
%   'force'          rebuild even if the cache already exists (default false)
%
% Returns the cache path, so callers can use it as a resolver:
%     load(ica_ensure_contrastcells(), 'contrastCells', 'StudyID')
%
% See also NPS_ANALYSIS_ATLAS, ICA_ROI_CELLS, ICA_ROI_CELLS_PATH.

p = inputParser;
addParameter(p,'contrast_cells', nps_path('data/contrast_cells.mat'));
addParameter(p,'out','');
addParameter(p,'Coverage',95,@(x)isnumeric(x)&&isscalar(x));
addParameter(p,'MinFrac',0.5,@(x)isnumeric(x)&&isscalar(x));
addParameter(p,'atlas','canlab2024_coarse_fmriprep20_2mm');
addParameter(p,'force',false);
parse(p,varargin{:}); cfg = p.Results;

roi_mat = cfg.out;
if isempty(roi_mat), roi_mat = ica_roi_cells_path(cfg.Coverage, cfg.MinFrac); end

if exist(roi_mat,'file')==2 && ~cfg.force
    check_cache(roi_mat, cfg);       % cheap; catches a stale or mismatched basis
    return
end

assert(exist(cfg.contrast_cells,'file')==2, ...
    'ica_ensure_contrastcells: %s not found -- run build_dataframes first.', cfg.contrast_cells);
w = whos('-file', cfg.contrast_cells); have = {w.name};
meta = load(cfg.contrast_cells,'Group_labels','StudyID','ColNames');
ica_add_toolboxes();

[atlas, atlas_info] = nps_analysis_atlas('Coverage',cfg.Coverage,'MinFrac',cfg.MinFrac, ...
    'AtlasName',cfg.atlas);

if cfg.Coverage <= 0 && ismember('contrastCells', have)
    % Valid only unrestricted: what is stored in contrast_cells.mat was
    % parcellated with the full atlas, so it cannot stand in for a
    % coverage-restricted basis.
    fprintf('[roi] copying contrastCells out of %s\n', cfg.contrast_cells);
    S = load(cfg.contrast_cells,'contrastCells'); contrastCells = S.contrastCells; clear S
else
    assert(ismember('data_cell2', have), ...
        ['ica_ensure_contrastcells: %s has no data_cell2 (has: %s) -- the ROI ' ...
         'averages have to be recomputed from it and cannot be recovered otherwise.'], ...
        cfg.contrast_cells, strjoin(have, ', '));
    fprintf('[roi] parcellating data_cell2 over %d ROIs (%s)\n', atlas_info.nAfter, cfg.atlas);
    S = load(cfg.contrast_cells,'data_cell2'); data_cell2 = S.data_cell2; clear S
    f_correct = cell(1, numel(data_cell2));
    contrastCells = apply_parc_contrasiobj(data_cell2, atlas, f_correct);
    clear data_cell2
end

nrow = sum(cellfun(@(x) size(x,1), contrastCells(:)));
ncol = unique(cellfun(@(x) size(x,2), contrastCells(:)));
fprintf('[roi] %d arms / %d subject rows / %d ROIs\n', numel(contrastCells), nrow, ncol);
assert(isscalar(ncol), 'ica_ensure_contrastcells: arms disagree on ROI count (%s)', mat2str(ncol(:)'));
assert(ncol == atlas_info.nAfter, ...
    'ica_ensure_contrastcells: %d ROI columns but the atlas has %d regions', ncol, atlas_info.nAfter);
assert(numel(contrastCells)==numel(meta.Group_labels), ...
    'ica_ensure_contrastcells: %d ROI cells vs %d Group_labels', ...
    numel(contrastCells), numel(meta.Group_labels));

Group_labels = meta.Group_labels; StudyID = meta.StudyID; ColNames = meta.ColNames; %#ok<NASGU>
atlas_name = cfg.atlas; source_mat = cfg.contrast_cells;                            %#ok<NASGU>
roi_labels = string(atlas.labels(:));                                               %#ok<NASGU>
od = fileparts(roi_mat); if ~isempty(od) && ~exist(od,'dir'), mkdir(od); end
save(roi_mat,'contrastCells','Group_labels','StudyID','ColNames','atlas_name', ...
    'source_mat','atlas_info','roi_labels');
fprintf('[roi] wrote %s\n', roi_mat);
end

% -------------------------------------------------------------------------
function check_cache(roi_mat, cfg)
% A cache built under a different coverage rule has a different number of
% columns MEANING different regions -- the kind of mismatch that yields a
% plausible-looking ICA solution rather than an error. Refuse it.
w = whos('-file', roi_mat);
if ~ismember('atlas_info', {w.name})
    if cfg.Coverage > 0
        error('ica_ensure_contrastcells:staleCache', ...
            ['%s predates the coverage restriction (no atlas_info) but Coverage=%g ' ...
             'was asked for. Delete it, or pass ''force'',true to rebuild.'], ...
            roi_mat, cfg.Coverage);
    end
    return
end
L = load(roi_mat,'atlas_info'); ai = L.atlas_info;
assert(ai.coverage == cfg.Coverage && ai.minFrac == cfg.MinFrac, ...
    ['ica_ensure_contrastcells: %s was built at Coverage=%g / MinFrac=%g but ' ...
     'Coverage=%g / MinFrac=%g was asked for. Pass ''force'',true to rebuild.'], ...
    roi_mat, ai.coverage, ai.minFrac, cfg.Coverage, cfg.MinFrac);
end
