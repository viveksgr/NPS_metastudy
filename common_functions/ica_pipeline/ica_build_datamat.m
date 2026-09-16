function ica_build_datamat(basis, varargin)
% ICA_BUILD_DATAMAT  Spatial ICA on contrast maps -> a datamat with IC columns.
%
%   ica_build_datamat('roi')     % 518-ROI averages  (contrastCells)
%   ica_build_datamat('voxel')   % ~330k voxels      (data_cell2, needs CanlabCore)
%
% Runs FastICA (spatial ICA: rows=subjects=mixtures, cols=features=samples), so
% the sources are independent spatial maps and the mixing matrix A holds the
% per-subject loadings. Components are ordered by reconstruction energy
% (||loadings|| x ||map||, descending), sign-fixed (see 'SignBy'), and the
% z-scored loadings are attached to the datamat as IC1..ICK (the old C1..C4
% coords are dropped). Row alignment to the datamat is asserted.
%
% SIGN CONVENTION
%   ICA determines each component only up to sign, so the convention is what
%   makes a positive loading mean anything. Three anchors:
%
%   'analgesia' (default) -- flip each component so its LOADINGS correlate
%       positively with the behavioural analgesia rating. Positive score = more
%       relief, for every component, which is what makes the class-profile
%       image and the pain betas readable in one direction.
%   'contrast' -- flip each MAP to project positively onto the grand-mean
%       contrast map. Every input contrast is low-pain-minus-high-pain, so that
%       map is the analgesia direction in feature space. Spatially anchored,
%       and it needs no behavioural data (so it is the only option that also
%       orients the imaging-only arm's component consistently).
%   'peak' -- largest |value| positive. Arbitrary with respect to analgesia.
%
%   THE TWO ANCHORS CAN DISAGREE, and neither is wrong: a component can point
%   along the average contrast map in space while its subject loadings track
%   pain the other way. Both correlations are saved every time -- ic_align (map
%   vs contrast, printed as rContrast) and ic_align_behav (loadings vs
%   analgesia, printed as rAnalg) -- so the disagreement is visible rather than
%   hidden by whichever anchor was used.
%
%   SMALL ANCHOR CORRELATIONS MEAN ARBITRARY SIGNS. Behavioural correlations
%   here are inherently small (|r| ~ 0-0.2), so a component whose anchoring
%   correlation is not significantly different from zero has its polarity set by
%   noise and will flip between runs. Those are warned about by name. Do not
%   read the polarity of a flagged component as a direction of effect.
%
% Name-value options:
%   'K'              number of components (default 15)
%   'contrast_cells' path to contrast_cells.mat (default 'data/contrast_cells.mat');
%                    only the 'voxel' basis reads it directly
%   'roi_cells'      small ROI cache for the 'roi' basis (default: the one
%                    ica_roi_cells_path gives for 'Coverage'/'MinFrac'); built
%                    on demand from contrast_cells.mat by ica_ensure_contrastcells
%   'Coverage'       restrict to voxels imaged by at least this %% of the
%                    studies (default 95; 0 = unrestricted). Applies to BOTH
%                    bases: it selects the ROI cache for 'roi', and masks the
%                    voxels directly for 'voxel'. See nps_analysis_atlas.
%   'MinFrac'        ROI survival floor for the 'roi' basis (default 0.5)
%   'datamat'        base datamat to inherit non-C columns from (default 'datamat.mat')
%   'out'            output .mat path (default per basis, into data/<name>/)
%   'seed'           RNG seed (default 7)
%   'SignBy'         'analgesia' (default) orients each IC's LOADINGS to the
%                    behavioural analgesia rating; 'contrast' orients each MAP
%                    to the grand-mean contrast map; 'peak' = legacy rule

p = inputParser;
addParameter(p,'K',15); addParameter(p,'contrast_cells',nps_path('data/contrast_cells.mat'));
addParameter(p,'roi_cells','');
addParameter(p,'Coverage',95); addParameter(p,'MinFrac',0.5);
addParameter(p,'datamat','datamat.mat'); addParameter(p,'out',''); addParameter(p,'seed',7);
addParameter(p,'SignBy','analgesia');  % 'analgesia' (behaviour) | 'contrast' (map) | 'peak' (legacy)
parse(p,varargin{:}); cfg = p.Results;
ica_add_toolboxes(); rng(cfg.seed);
GRP = {'Cognitive','Conditioning','Control','Mindfulness','Placebo','Placebo_C','Remifentanil','Social'};
K = cfg.K; isvox = strcmpi(basis,'voxel');

% ---- features X (subjects x features) + per-row group labels ----
if isvox
    S = load(cfg.contrast_cells,'data_cell2','Group_labels'); GL = S.Group_labels; d2 = S.data_cell2; clear S
    ni = cellfun(@(o) size(o.dat,2), d2(:)); nvox = size(d2{1}.dat,1); N = sum(ni);
    volInfo = d2{1}.volInfo;
    X = zeros(N,nvox); c=0; for i=1:numel(d2), k=ni(i); X(c+1:c+k,:)=d2{i}.dat'; c=c+k; end
    clear d2
    % Same restriction as the ROI basis, applied to the columns directly: a
    % voxel most studies never imaged is a column whose variance is mostly
    % which-studies-were-present, and spatial ICA will happily build a
    % component out of that.
    if cfg.Coverage > 0
        keepVox = nps_coverage_mask(volInfo, 'Coverage',cfg.Coverage);
        fprintf('[voxel] coverage >= %g%%: %d / %d voxels kept\n', ...
            cfg.Coverage, sum(keepVox), numel(keepVox));
        X = X(:, keepVox);
    else
        keepVox = true(nvox,1);
    end
else
    % ROI averages live in their own small cache (see ica_ensure_contrastcells):
    % contrast_cells.mat is 3.5 GB and does not always carry contrastCells at all.
    roi_src = cfg.roi_cells;
    if isempty(roi_src) || exist(roi_src,'file')~=2
        roi_src = ica_ensure_contrastcells('contrast_cells',cfg.contrast_cells, ...
            'Coverage',cfg.Coverage,'MinFrac',cfg.MinFrac, ...
            'out',cfg.roi_cells);
    end
    S = load(roi_src,'contrastCells','Group_labels'); GL = S.Group_labels; CC = S.contrastCells;
    ni = cellfun(@(x) size(x,1), CC(:)); N = sum(ni); X = cat(1, CC{:});
end
grp_cc = strrep(GL(repelem((1:numel(GL))', ni)), '+','_');

% Grand-mean contrast map. Every input contrast is signed low-pain-minus-high-
% pain, so this vector IS the analgesia direction in feature space, and it is
% what 'SignBy','contrast' orients each component against.
mref = mean(X, 1);

% ---- align to datamat (assert, never build on a mismatch) ----
D = load(cfg.datamat); T = D.tbl2;
assert(height(T)==N, 'ROW MISMATCH datamat=%d vs X=%d', height(T), N);
Dm = T{:,GRP}; [~,gi] = max(Dm,[],2); grp_dm = GRP(gi)';
nmis = sum(~strcmp(grp_cc, grp_dm));
fprintf('[%s] alignment: %d / %d rows mismatch\n', basis, nmis, N);
assert(nmis==0, 'ALIGNMENT FAILED - not building');

% ---- spatial ICA ----
[icasig, A, W] = fastica(X, 'numOfIC',K,'firstEig',1,'lastEig',K,'approach','symm', ...
    'g','tanh','verbose','off','maxNumIterations',1000,'stabilization','on');  %#ok<ASGLU>
assert(size(A,2)==K, 'ICA returned %d comps (wanted %d)', size(A,2), K);
if ~isvox, clear X; end

E = (vecnorm(A,2,1)').*vecnorm(icasig,2,2);          % order by energy
[~,ord] = sort(E,'descend'); A=A(:,ord); icasig=icasig(ord,:); E=E(ord);
% ---- sign convention ----
% ICA fixes each component only up to sign, so the convention decides what a
% positive loading MEANS. 'contrast' (default) orients every map to the
% grand-mean contrast, i.e. positive = the analgesia (low-minus-high pain)
% direction of the contrast template, so IC signs are comparable with each other
% and with the signature/behavioural axes. 'peak' is the previous rule (largest
% |value| positive), which is arbitrary with respect to analgesia.
% Behavioural anchor. 'rows','complete' because the imaging-only arm has NaN
% analgesia; p_behav is what decides whether a sign is meaningful at all.
analg = analgesia_from_table(T);
ic_align = nan(K,1); ic_align_behav = nan(K,1); p_behav = nan(K,1);
for k=1:K
    ic_align(k) = corr(icasig(k,:)', mref(:));                 % map vs contrast
    [rb, pb] = corr(A(:,k), analg, 'rows','complete');         % loadings vs analgesia
    ic_align_behav(k) = rb; p_behav(k) = pb;
    switch lower(cfg.SignBy)
        case 'analgesia'
            s = sign(rb);
        case 'contrast'
            s = sign(ic_align(k));
        case 'peak'
            [~,mi] = max(abs(icasig(k,:))); s = sign(icasig(k,mi));
        otherwise
            error('ica_build_datamat: unknown SignBy "%s" (use analgesia, contrast or peak)', ...
                cfg.SignBy);
    end
    if s==0 || isnan(s), s = 1; end
    icasig(k,:) = icasig(k,:)*s; A(:,k) = A(:,k)*s;
    % Both alignments follow the flip, so whichever anchor was used, the other
    % one is still reported on the delivered orientation.
    ic_align(k) = ic_align(k)*s; ic_align_behav(k) = ic_align_behav(k)*s;
end
% A component whose anchoring correlation is indistinguishable from zero has its
% polarity set by noise: it will flip between runs, and its sign carries no
% direction of effect. Flag those by name rather than letting them be read.
switch lower(cfg.SignBy)
    case 'analgesia'
        weak = find(~(p_behav < 0.05));
        if ~isempty(weak)
            warning('ica_build_datamat:weakAlignment', ...
                ['[%s] IC%s have no significant loading-analgesia correlation ' ...
                 '(p >= 0.05), so their sign is arbitrary despite ' ...
                 'SignBy=analgesia. Do not read their polarity as a direction ' ...
                 'of relief.'], basis, strjoin(compose('%d', weak(:)')', ','));
        end
    case 'contrast'
        weak = find(abs(ic_align) < 0.05);
        if ~isempty(weak)
            warning('ica_build_datamat:weakAlignment', ...
                ['[%s] IC%s are nearly orthogonal to the contrast map ' ...
                 '(|r| < 0.05), so their sign is arbitrary despite ' ...
                 'SignBy=contrast. Do not read their polarity as analgesia ' ...
                 'direction.'], basis, strjoin(compose('%d', weak(:)')', ','));
        end
end
ica_A = A; ica_maps = icasig; ICz = zscore(A);

% ---- assemble & save ----
drop = intersect({'C1','C2','C3','C4','C5'}, T.Properties.VariableNames);
tbl2 = T(:, setdiff(T.Properties.VariableNames, drop, 'stable'));
for k=1:K, tbl2.(sprintf('IC%d',k)) = ICz(:,k); end
cl_mat = D.cl_mat;
out = cfg.out;
if isempty(out)
    if isvox, out = nps_path('data/datamat_ica_voxel/datamat_ica_voxel.mat'); else, out = nps_path('data/datamat_ica/datamat.mat'); end
end
od = fileparts(out); if ~isempty(od) && ~exist(od,'dir'), mkdir(od); end
% Write to a temp file, then move it into place. Overwriting an existing -v7.3
% file in situ has failed here with "Unable to write file ...: Invalid argument"
% -- an HDF5 write into a file another process still holds a handle on (a
% crashed MATLAB, an open interactive session). Writing fresh then renaming
% avoids that, and means a failed save can never leave a half-written datamat
% that the next step would happily load.
tmpOut = [out '.tmp'];
if exist(tmpOut,'file'), delete(tmpOut); end
if isvox, save(tmpOut,'tbl2','cl_mat','ica_A','ica_maps','ic_align', ...
        'ic_align_behav','p_behav','volInfo','keepVox','-v7.3');
else,     save(tmpOut,'tbl2','cl_mat','ica_A','ica_maps','ic_align', ...
        'ic_align_behav','p_behav','-v7.3'); end
[okMv, msgMv] = movefile(tmpOut, out, 'f');
assert(okMv, ['ica_build_datamat: wrote %s but could not move it onto %s (%s). ' ...
    'Something is holding the target open -- close other MATLAB sessions.'], ...
    tmpOut, out, msgMv);
fprintf('[%s] saved %s  (dropped %s)\n', basis, out, strjoin(drop,','));

% ---- sanity print + the same numbers as a CSV ----
NPSz=zscore(T.NPS); SIz=zscore(T.SIIPS); pz=zscore_omitnan(-analgesia_from_table(T));   % pain-oriented; NaN-safe (see zscore_omitnan)
energyPct = 100*E(:)/sum(E);
rNPS = corr(ICz,NPSz); rSIIPS = corr(ICz,SIz);
rPain = corr(ICz,pz,'rows','complete');
fprintf('  (signs anchored on %s; rAnalg flagged ns = polarity is arbitrary)\n', ...
    lower(cfg.SignBy));
for k=1:K
    fprintf('  IC%-2d energy=%4.1f%%  rContrast=%+.2f  rAnalg=%+.2f%s  rNPS=%+.2f rSIIPS=%+.2f rPain=%+.2f\n', ...
        k, energyPct(k), ic_align(k), ic_align_behav(k), ...
        char(" " + string(repmat('ns', 1, double(~(p_behav(k) < 0.05))))), ...
        rNPS(k), rSIIPS(k), rPain(k));
end
save_stats(table((1:K)', energyPct, ic_align(:), ic_align_behav(:), p_behav(:), ...
    ~(p_behav(:) < 0.05), rNPS, rSIIPS, rPain, ...
    'VariableNames',{'IC','energyPct','rContrast','rAnalgesia','pAnalgesia', ...
                     'signArbitrary','rNPS','rSIIPS','rPain'}), ...
    sprintf('outputs/ica_components_%s.csv', basis));
end
