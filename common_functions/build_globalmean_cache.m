function cachePath = build_globalmean_cache(varargin)
% BUILD_GLOBALMEAN_CACHE  Per-subject global-mean summaries for the 3 pipelines.
%
%   cachePath = build_globalmean_cache()
%   cachePath = build_globalmean_cache('Source','data/contrast_cells.mat')
%
% Reads the (large) contrast_cells.mat one pipeline variable at a time and writes
% a compact cache so run_globalmean_bygroup / run_globalmeans never touch the big
% file again. Takes ~2.5 min and ~4 GB peak for the 8.9 GB source.
%
% Pipelines summarized:
%   data_cell     - raw, unprocessed
%   data_cell_sc  - each subject rescaled by its L2 norm
%   data_cell2    - WM/CSF regressed out
%
% Voxel mask: voxels finite and non-zero for EVERY subject in the RAW pipeline,
% computed per intervention and applied unchanged to all three pipelines. Masking
% on raw (rather than per pipeline) is what makes the three directly comparable --
% otherwise data_cell2, which fills previously-zero CSF voxels, would be averaged
% over a larger voxel set than the other two. The deliberate CSF zeroing still
% shows up, in the .fzero field.
%
% Cache fields, per pipeline (each a 42x1 cell of per-subject column vectors):
%   .gm     global mean over masked voxels   <- primary readout
%   .gm_all global mean over all voxels      (unmasked reference)
%   .sd     SD across masked voxels
%   .l2     L2 norm over masked voxels
%   .fzero  fraction of exactly-zero voxels (all voxels)
% plus .nVox/.nSub/.nMask counts per intervention.
%
% See also RUN_GLOBALMEAN_BYGROUP, PLOTGLOBALMEANBARS, RUN_GLOBALMEANS.

p = inputParser;
addParameter(p,'Source',nps_path('data/contrast_cells.mat'),@(x)ischar(x)||isstring(x));
addParameter(p,'Out',nps_path('outputs/globalmeans_cache.mat'),@(x)ischar(x)||isstring(x));
addParameter(p,'Verbose',true,@islogical);
parse(p,varargin{:});
F = char(p.Results.Source); cachePath = char(p.Results.Out);
vb = p.Results.Verbose;

assert(exist(F,'file')==2, 'build_globalmean_cache: cannot find %s', F);
outdir = fileparts(cachePath);
if ~isempty(outdir) && ~exist(outdir,'dir'), mkdir(outdir); end

S = load(F,'Group_labels','StudyID');
Group_labels = S.Group_labels; StudyID = S.StudyID;
nI = numel(Group_labels);

pipes  = {'data_cell','data_cell_sc','data_cell2'};
pnames = {'raw','L2-rescaled','WM/CSF-regressed'};

maskCell = cell(nI,1);            % filled on the first (raw) pass, reused after
res = struct();

for pp = 1:numel(pipes)
    if vb, fprintf('\n===== %s (%s) =====\n', pipes{pp}, pnames{pp}); end
    t = tic;
    L = load(F, pipes{pp});
    dc = L.(pipes{pp}); clear L
    if vb, fprintf('loaded in %.0f s\n', toc(t)); end
    assert(numel(dc)==nI, 'expected %d interventions in %s, got %d', nI, pipes{pp}, numel(dc));

    gm = cell(nI,1); gm_all = cell(nI,1); sdv = cell(nI,1);
    l2 = cell(nI,1); fz = cell(nI,1);
    nVox = nan(nI,1); nSub = nan(nI,1); nMask = nan(nI,1);

    for ii = 1:nI
        D = double(dc{ii}.dat);                    % [nVox x nSubj]
        nVox(ii) = size(D,1); nSub(ii) = size(D,2);

        if pp == 1
            maskCell{ii} = all(isfinite(D) & D~=0, 2);
        else
            assert(size(D,1)==numel(maskCell{ii}), ...
                ['build_globalmean_cache: voxel-count mismatch at intervention %d ' ...
                 '(%s has %d, raw has %d) -- pipelines are not in a common space'], ...
                ii, pipes{pp}, size(D,1), numel(maskCell{ii}));
        end
        msk = maskCell{ii}; nMask(ii) = sum(msk);

        Dm = D(msk,:);
        gm{ii}     = mean(Dm,1)';
        sdv{ii}    = std(Dm,0,1)';
        l2{ii}     = sqrt(sum(Dm.^2,1))';
        gm_all{ii} = mean(D,1,'omitnan')';
        fz{ii}     = mean(D==0,1)';
        clear D Dm
    end
    clear dc

    res.(matlab.lang.makeValidName(pipes{pp})) = struct( ...
        'name',pipes{pp},'label',pnames{pp}, ...
        'gm',{gm},'gm_all',{gm_all},'sd',{sdv},'l2',{l2},'fzero',{fz}, ...
        'nVox',nVox,'nSub',nSub,'nMask',nMask);
    if vb
        fprintf('done in %.0f s | %d subjects | mask %d-%d of %d vox\n', ...
            toc(t), sum(nSub), min(nMask), max(nMask), max(nVox));
    end
end

save(cachePath,'res','pipes','pnames','Group_labels','StudyID','-v7.3');
if vb, fprintf('\nwrote %s\n', cachePath); end
end
