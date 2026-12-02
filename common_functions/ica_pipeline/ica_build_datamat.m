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
%   makes a positive loading mean anything. Four anchors:
%
%   'positive' (default) -- flip each MAP so its strong values are POSITIVE, so
%       that every component reads as "these regions", full stop. Nothing about
%       analgesia or the contrast enters the orientation, which is the point: a
%       negative map, carried by a negative loading, weighted by a negative
%       beta, meaning suppression of a region that codes pain negatively, is
%       four sign flips deep and nobody can read it. Direction of effect then
%       lives in exactly one place -- the loading-to-behaviour relationship,
%       reported separately -- instead of being half-absorbed into the map.
%   'analgesia' -- flip each component so its LOADINGS correlate positively
%       with the behavioural analgesia rating, i.e. positive score = more
%       relief for every component. Reads in one direction, but at the cost of
%       putting a behavioural claim into the orientation, and of anchoring on
%       correlations of |r| ~ 0-0.2 that are mostly not significant.
%   'contrast' -- flip each MAP to project positively onto the grand-mean
%       contrast map. Every input contrast is low-pain-minus-high-pain, so that
%       map is the analgesia direction in feature space. Spatially anchored,
%       and it needs no behavioural data (so it is the only option that also
%       orients the imaging-only arm's component consistently).
%   'peak' -- largest |value| positive. Arbitrary with respect to analgesia.
%
%   WHAT "POSITIVE" MEANS FOR A MAP. Every map has both signs in it, so this is
%   a question about which side carries the STRONG values -- which lobe you
%   would actually see in a thresholded montage. Two diagnostics are computed
%   and saved for every component: mapSkew (the standard ICA convention) and
%   tailAsym, the suprathreshold-mass asymmetry (P - N)/(P + N) beyond
%   'SignTail' SDs of the Z-SCORED map, which asks the montage's own question.
%   'positive' orients on tailAsym.
%
%   ASK IT OF THE CENTERED MAP. A source's overall level is an artefact, not a
%   spatial fact: fastica row-centers the input (each SUBJECT's mean over
%   features) and returns W*X on the uncentered data, re-adding W*mixedmean, so
%   every map carries an arbitrary offset -- here +0.03 to +0.59 against a map
%   SD of 1.0, while the data's own spatial mean is ~0. ica_slice_grid and
%   ica_montages z-score each map before thresholding, so the diagnostic must
%   too, or it answers a different question from the one the figure shows. It
%   is not a small difference: on the raw map IC7 scores 0.85 (11 positive
%   regions, 1 negative) and looks single-signed, while the map actually
%   DISPLAYED is 8 positive against 6 negative, i.e. 0.22 and plainly
%   two-lobed. That discrepancy is how this was found.
%
%   DUAL-VALUED COMPONENTS HAVE NO ALL-POSITIVE ORIENTATION. When the weaker
%   lobe carries a substantial share of the stronger one's mass
%   (|tailAsym| < 'SignDualThr'), the map is genuinely bipolar and flipping it
%   does not make it positive -- it only decides which lobe is which. Those
%   components are warned about by name and flagged in the CSV; read them as
%   two-lobed maps, where the orientation shown says no more than "the heavier
%   lobe is the positive one".
%
%   WHERE THE DUAL CUT COMES FROM, AND WHERE IT MUST NOT COME FROM. It is set
%   at the GAP in the observed distribution, not at a tidy algebraic point. At
%   K = 10 the tailAsym values are 1.00 (x7), 0.89, 0.31, 0.22: two components
%   are two-lobed and the rest are not, and the gap is 0.58 wide against a
%   next-largest gap of 0.11. Anything in (0.31, 0.89] gives that same answer,
%   and 0.6 sits mid-gap, so the default is 0.6.
%
%   The first version of this used 1/3, on the reasoning that |tailAsym| = 1/3
%   is exactly "the weaker lobe carries half the mass of the stronger". That is
%   a true identity and the wrong threshold: it lands BELOW the gap (by 0.03,
%   which is all it took), so the one genuinely bipolar component passed as
%   single-signed while its second lobe was plainly visible in the slice grid.
%   By the time a map is half-and-half you are long past being able to see two
%   lobes. A quarter of the mass is about where the eye starts to call it, so
%   the identity was a worse guide than the picture.
%
%   THE REGION COUNTS AGREE, which is the check worth doing when the cut moves.
%   At 2 SD on the z-scored map the two dual components run 19 positive / 13
%   negative and 8 positive / 6 negative, while every other component has
%   either 0 or 2 negative regions against 17-34 positive. Lobes versus
%   specks, so the call does not hinge on the metric.
%
%   'SignTail' = 2 SD IS WHERE THIS QUESTION CAN BE ASKED, and it is also
%   ica_slice_grid's zthr default, which is the point. Push the tail out and
%   the second lobes disappear before the first ones do, so a stricter cut
%   HIDES bipolarity rather than testing for it. The montage cut is the right
%   cut, because the question is what the montage shows.
%
%   THE ANCHORS CAN DISAGREE, and none is wrong: a component can point along
%   the average contrast map in space while its subject loadings track pain the
%   other way. Both correlations are saved every time -- ic_align (map vs
%   contrast, printed as rContrast) and ic_align_behav (loadings vs analgesia,
%   printed as rAnalg) -- so the disagreement is visible on the delivered
%   orientation rather than hidden by whichever anchor was used.
%
%   WHICHEVER ANCHOR, SOME SIGNS ARE ARBITRARY, and the CSV's signArbitrary
%   column names them for the anchor actually used: not-significant behavioural
%   correlation under 'analgesia', near-orthogonality to the contrast under
%   'contrast', dual-valued under 'positive'. Do not read the polarity of a
%   flagged component as a direction of effect.
%
%   SIGN-INVARIANT RESULTS. Changing the anchor changes no decomposition and no
%   test that sees the components only through squares or absolute values. The
%   split-half reliabilities (|r|), the class-profile ANOVAs (F is unchanged by
%   flipping a column), and the coupling participation ratios (a sign flip is a
%   diagonal similarity transform of Dev, so PR_edge and PR_eig are exactly
%   invariant) are all identical. Component IDENTITY is preserved too at fixed
%   K and seed, so IC names and slice positions survive an anchor change; what
%   changes is map polarity, the sign of the loadings, and anything read off
%   them directionally (pain betas, the class image's colour direction).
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
%   'SignBy'         'positive' (default) orients each MAP so its strong values
%                    are positive; 'analgesia' orients each IC's LOADINGS to the
%                    behavioural analgesia rating; 'contrast' orients each MAP
%                    to the grand-mean contrast map; 'peak' = legacy rule
%   'SignTail'       SDs defining the "strong values" whose mass tailAsym
%                    compares (default 2, i.e. a conventional montage cut)
%   'SignDualThr'    |tailAsym| below which a map is called dual-valued
%                    (default 0.6, i.e. the weaker lobe carries more than a
%                    quarter of the mass of the stronger; set from the gap in
%                    the observed distribution -- see the help)

p = inputParser;
addParameter(p,'K',15); addParameter(p,'contrast_cells',nps_path('data/contrast_cells.mat'));
addParameter(p,'roi_cells','');
addParameter(p,'Coverage',95); addParameter(p,'MinFrac',0.5);
addParameter(p,'datamat','datamat.mat'); addParameter(p,'out',''); addParameter(p,'seed',7);
addParameter(p,'SignBy','positive');   % 'positive' (map tails) | 'analgesia' (behaviour) | 'contrast' (map) | 'peak' (legacy)
addParameter(p,'SignTail',2);          % SDs: what counts as a "strong" value
addParameter(p,'SignDualThr',0.6);     % |tailAsym| below this = dual-valued (see the help)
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
% ---- sign convention (see the SIGN CONVENTION block in the help) ----
% ICA fixes each component only up to sign, so the convention decides what a
% positive value MEANS. Under the default 'positive' it means "strongly in this
% map", and nothing else: every directional claim is then made downstream from
% the loadings rather than pre-baked into the polarity of the map.
%
% MAP POLARITY DIAGNOSTICS. "Is this map positive?" is a question about the
% TAILS, not the mean -- and it must be asked of the CENTERED map, because that
% is the map that gets displayed. A map's overall level is not a spatial fact
% about it: fastica row-centers the input (it removes each SUBJECT's mean over
% features, not each feature's mean over subjects) and then returns W*X on the
% uncentered data, which re-adds W*mixedmean, so each source carries an
% arbitrary offset. Here those offsets run from +0.03 to +0.59 against a map SD
% of 1.0, while the actual spatial mean of the data is ~0 (-0.008 +/- 0.043) --
% i.e. the level is an artefact of the decomposition, not signal. Threshold the
% raw map and that offset silently inflates one tail and suppresses the other.
%
% mapSkew is the standard ICA answer and already centers internally. tailAsym
% asks the same question of the suprathreshold mass of the z-scored map, which
% is literally what ica_slice_grid draws at its zthr default of 2, and is what
% 'positive' orients on.
mapSkew  = skewness(icasig, 0, 2);
tailAsym = nan(K,1);
for k = 1:K
    % z-score, i.e. CENTER and scale, exactly as ica_slice_grid and
    % ica_montages do before thresholding. See the note above on why the
    % centering is not optional here.
    z = zscore(icasig(k,:));
    mp = sum(z(z > cfg.SignTail)); mn = -sum(z(z < -cfg.SignTail));
    if (mp + mn) > 0, tailAsym(k) = (mp - mn) / (mp + mn); end
end

% Behavioural anchor, computed for every component whether or not it is the
% anchor in use: it is reported either way. 'rows','complete' because the
% imaging-only arm has NaN analgesia; p_behav is what decides whether a
% behaviourally anchored sign is meaningful at all.
analg = analgesia_from_table(T);
ic_align = nan(K,1); ic_align_behav = nan(K,1); p_behav = nan(K,1);
for k=1:K
    ic_align(k) = corr(icasig(k,:)', mref(:));                 % map vs contrast
    [rb, pb] = corr(A(:,k), analg, 'rows','complete');         % loadings vs analgesia
    ic_align_behav(k) = rb; p_behav(k) = pb;
    switch lower(cfg.SignBy)
        case 'positive'
            % Heavier tail positive. Fall back to skewness only when nothing
            % clears the threshold either way (a near-Gaussian map, which has
            % no montage to be positive in).
            s = sign(tailAsym(k));
            if s == 0 || isnan(s), s = sign(mapSkew(k)); end
        case 'analgesia'
            s = sign(rb);
        case 'contrast'
            s = sign(ic_align(k));
        case 'peak'
            [~,mi] = max(abs(icasig(k,:))); s = sign(icasig(k,mi));
        otherwise
            error(['ica_build_datamat: unknown SignBy "%s" ' ...
                '(use positive, analgesia, contrast or peak)'], cfg.SignBy);
    end
    if s==0 || isnan(s), s = 1; end
    icasig(k,:) = icasig(k,:)*s; A(:,k) = A(:,k)*s;
    % Both alignments follow the flip, so whichever anchor was used, the other
    % one is still reported on the delivered orientation.
    ic_align(k) = ic_align(k)*s; ic_align_behav(k) = ic_align_behav(k)*s;
    mapSkew(k) = mapSkew(k)*s; tailAsym(k) = tailAsym(k)*s;
end
% A component whose anchoring correlation is indistinguishable from zero has its
% polarity set by noise: it will flip between runs, and its sign carries no
% direction of effect. Flag those by name rather than letting them be read.
isDual = abs(tailAsym) < cfg.SignDualThr;   % reported under every anchor
signArbitrary = false(K,1);
switch lower(cfg.SignBy)
    case 'positive'
        % Not a defect: a bipolar component is a real thing to find. But it has
        % no all-positive orientation, so say so rather than letting the map be
        % read as one-signed.
        weak = find(isDual);
        signArbitrary = isDual(:);
        if ~isempty(weak)
            warning('ica_build_datamat:dualValued', ...
                ['[%s] IC%s are DUAL-VALUED (|tailAsym| < %.2f, i.e. the ' ...
                 'weaker lobe carries more than %.0f%% of the mass of the ' ...
                 'stronger), so there is no all-positive orientation for ' ...
                 'them. Read them as two-lobed maps -- the polarity shown ' ...
                 'only says which lobe is heavier, and whatever they are ' ...
                 'named should describe BOTH lobes.'], basis, ...
                 strjoin(compose('%d', weak(:)')', ','), cfg.SignDualThr, ...
                 100*(1-cfg.SignDualThr)/(1+cfg.SignDualThr));
        end
    case 'analgesia'
        weak = find(~(p_behav < 0.05));
        signArbitrary = ~(p_behav(:) < 0.05);
        if ~isempty(weak)
            warning('ica_build_datamat:weakAlignment', ...
                ['[%s] IC%s have no significant loading-analgesia correlation ' ...
                 '(p >= 0.05), so their sign is arbitrary despite ' ...
                 'SignBy=analgesia. Do not read their polarity as a direction ' ...
                 'of relief.'], basis, strjoin(compose('%d', weak(:)')', ','));
        end
    case 'contrast'
        weak = find(abs(ic_align) < 0.05);
        signArbitrary = abs(ic_align(:)) < 0.05;
        if ~isempty(weak)
            warning('ica_build_datamat:weakAlignment', ...
                ['[%s] IC%s are nearly orthogonal to the contrast map ' ...
                 '(|r| < 0.05), so their sign is arbitrary despite ' ...
                 'SignBy=contrast. Do not read their polarity as analgesia ' ...
                 'direction.'], basis, strjoin(compose('%d', weak(:)')', ','));
        end
    case 'peak'
        % Deterministic but meaningless: the largest |value| being positive
        % says nothing about any direction of effect.
        signArbitrary = true(K,1);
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
signBy = lower(cfg.SignBy);
if isvox, save(tmpOut,'tbl2','cl_mat','ica_A','ica_maps','ic_align', ...
        'ic_align_behav','p_behav','mapSkew','tailAsym','isDual','signBy', ...
        'volInfo','keepVox','-v7.3');
else,     save(tmpOut,'tbl2','cl_mat','ica_A','ica_maps','ic_align', ...
        'ic_align_behav','p_behav','mapSkew','tailAsym','isDual','signBy','-v7.3'); end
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
fprintf('  (signs anchored on %s; asym = suprathreshold tail asymmetry,\n', signBy);
fprintf('   DUAL = bipolar map with no all-positive orientation, ns = pAnalgesia >= .05)\n');
for k=1:K
    fprintf('  IC%-2d energy=%4.1f%%  asym=%+.2f%s  rContrast=%+.2f  rAnalg=%+.2f%s  rNPS=%+.2f rSIIPS=%+.2f rPain=%+.2f\n', ...
        k, energyPct(k), tailAsym(k), ...
        char(" " + string(repmat('DUAL', 1, double(isDual(k))))), ...
        ic_align(k), ic_align_behav(k), ...
        char(" " + string(repmat('ns', 1, double(~(p_behav(k) < 0.05))))), ...
        rNPS(k), rSIIPS(k), rPain(k));
end
% signArbitrary means "the anchor in use did not determine this polarity", so
% its definition follows signBy -- which is written next to it for that reason.
save_stats(table((1:K)', energyPct, tailAsym(:), mapSkew(:), isDual(:), ...
    ic_align(:), ic_align_behav(:), p_behav(:), signArbitrary(:), ...
    repmat(string(signBy),K,1), rNPS, rSIIPS, rPain, ...
    'VariableNames',{'IC','energyPct','tailAsym','mapSkew','isDual', ...
                     'rContrast','rAnalgesia','pAnalgesia', ...
                     'signArbitrary','signBy','rNPS','rSIIPS','rPain'}), ...
    sprintf('outputs/ica_components_%s.csv', basis));
end
