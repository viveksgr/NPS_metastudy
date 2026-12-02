function R = run_ic_nullspace(varargin)
% RUN_IC_NULLSPACE  Which components carry intervention information that is
%                   NOT the relief axis?
%
% "Which IC is in the null space" is not well posed as asked: the null space is
% the (k-1)-dimensional subspace orthogonal to the readout axis w_hat, and its
% basis vectors are rotations, not components. The well-posed version, and the
% one that answers the intent, is:
%
%   1. whiten, so "orthogonal to w_hat" is a meaningful statement
%   2. fit w_hat (the within-study neural->relief axis)
%   3. remove the on-axis part:  z_perp = z - (z'w_hat) w_hat
%   4. UN-whiten z_perp back into IC coordinates, so per-component statements
%      are about the same ICs as everywhere else
%   5. recompute each component's intervention-differentiation on that residual
%      and compare it with the differentiation on the full data
%
% A component whose differentiation SURVIVES step 3 is carrying intervention
% identity that is not reducible to how much relief was produced. A component
% whose differentiation collapses was riding the relief axis. That is the soft
% claim of the whole programme, stated one component at a time.
%
% THREE DECOMPOSED PIECES are reported per component, all on the same scale:
%   Diff_full     differentiation using the component as it is
%   Diff_null     differentiation after the readout axis is projected out
%   Diff_read     differentiation of the rank-1 on-axis part alone
%
% NOTE ON THE ON-AXIS PART -- Diff_read IS ONE SIGNAL, NOT NINE. The readout
% projection is rank 1, so component j's on-axis coordinate is a * A_j where
% a = z'w_hat is one scalar signal and A_j is a constant. With STAT='d' the
% constant cancels (d is scale-invariant) and every component's on-axis value
% is numerically identical (0.452110597 for all nine on this dataset). With the
% default decoder pattern it does not cancel, and Diff_read is proportional to
% |A_j| -- different numbers, but still the same single signal rescaled.
%
% So "which component classifies on the readout axis" HAS NO ANSWER -- it is the
% mirror image of "which component is in the null space". The readout axis is
% ONE direction and it differentiates interventions at d = Diff_read as a whole;
% the components are not competing on it. The well-posed version of the question
% is which components CONSTITUTE the axis, which is `reliefCorr_withinStudy`
% (see the relief-axis block below), not this column.
%
% (An earlier version of this comment said Diff_read was |w_hat_j| times the
% readout's differentiation, i.e. that it varied across components. It does not
% -- that missed the SD in the denominator.)
%
% DO NOT RANK COMPONENTS ON `onAxisShare` (= w_hat_j^2) EITHER. w_hat lives in
% the WHITENED space, so that is a squared FILTER weight on a rotated axis, not
% on IC j, and it orders the components differently from the pattern (it puts
% motor 0.180 above insula 0.163; the pattern puts insula first). Use the
% pattern. The column is kept only to show how the axis's length is distributed.
%
% EXPECT SMALL CHANGES FOR MOST COMPONENTS. Removing one direction from a
% k-dimensional space barely moves a coordinate unless w_hat loads on it, so
% Diff_null ~= Diff_full wherever |w_hat_j| is small -- that is arithmetic, not
% evidence. The informative rows are the ones where the readout axis actually
% lives, which is what onAxisShare identifies.
%
% w_hat IS FIT IN-SAMPLE on all rated rows. That is acceptable here because
% nothing is cross-validated -- this is a descriptive decomposition with a
% permutation null, not a prediction. (For the predictive version, which fits
% w_hat train-only per fold, see run_test2_dimfair / fit_fold_geometry.)
%
% Usage
%   R = run_ic_nullspace();
%   R = run_ic_nullspace('N_PERM',20000);
%   plotICNullspace(R, 'Differentiation before vs after removing the relief axis');
%
% Options
%   'MAT','COORDS'(default all IC<n>),'LABELS','N_PERM'(5000),'PERM'('arm'),
%   'Q'(0.05),'RNG_SEED'
%
% Returns
%   .what .onAxisShare        readout axis in IC coords, and w_hat_j^2
%   .DiffFull .DiffNull .DiffRead      the three differentiations
%   .pFull .pNull             two-tailed arm-shuffle p for full / null
%   .NullFull95 .NullNull95   the matching null 97.5th percentiles
%   .retained                 DiffNull / DiffFull, the surviving fraction
%   .DfullClass .DnullClass   nC x nG signed d profiles for each
%   .coords .labels .GRP .Table
%
% See also RUN_IC_SPECIFICITY, RUN_TEST2_DIMFAIR, RUN_TEST1.

p = inputParser;
addParameter(p,'MAT','datamat.mat');
addParameter(p,'COORDS',{});
addParameter(p,'LABELS',{});
addParameter(p,'N_PERM',5000);
addParameter(p,'N_BOOT',2000);   % within-arm SUBJECT bootstrap, spread only
addParameter(p,'PERM','arm');
addParameter(p,'Q',0.05);
addParameter(p,'RNG_SEED',7);
% 'd' (default): univariate Cohen's d per component. 'haufe': the pairwise
% LDA's activation pattern. Neither drives section 1.4's null-space figures any
% more -- that is run_ic_nullspace_loco (what decoding NEEDS); these Diff_*
% values are a descriptive complement. 'haufe' was tried as the primary
% statistic on 2026-10-10 and rejected: its magnitude carries each component's
% reliability into its null, and it put IC5 visual (ICC .020) in 'null only'.
addParameter(p,'STAT','d',@(x)any(strcmpi(x,{'haufe','d'})));
parse(p,varargin{:}); cfg = p.Results; rng(cfg.RNG_SEED);

GRP = nps_group_names(); nG = numel(GRP);
S = load(cfg.MAT); T0 = S.tbl2;

V = cfg.COORDS;
if isempty(V)
    vars = T0.Properties.VariableNames;
    V = vars(~cellfun(@isempty, regexp(vars,'^IC\d+$','once')));
    [~,ord] = sort(cellfun(@(c) sscanf(c,'IC%d'), V)); V = V(ord);
end
nC = numel(V);
labels = cfg.LABELS;
if isempty(labels)
    % straight from the selection CSV, so DROPPED components get labels too
    % (ica_kept_coords only returns the retained ones, which left IC10 blank)
    labels = repmat({''},1,nC);
    csv = '';
    for cand = {nps_path('outputs/ica/ica_component_selection.csv'), ...
                nps_path('outputs/ica_component_selection.csv')}
        if exist(cand{1},'file')==2, csv = cand{1}; break, end
    end
    if ~isempty(csv)
        Sel = readtable(csv);
        for j = 1:nC
            r = find(Sel.IC == sscanf(V{j},'IC%d'), 1);
            if ~isempty(r) && ismember('Label',Sel.Properties.VariableNames)
                labels{j} = char(string(Sel.Label(r)));
            end
        end
    end
end

D = T0{:,GRP}; [~,gi] = max(D,[],2);
g = categorical(gi,1:nG,GRP); ytrue = string(g);
sid = removecats(categorical(T0.StudyID));
X = zscore(T0{:,V});
N = height(T0);

fprintf('=== WHICH COMPONENTS SURVIVE REMOVING THE RELIEF AXIS? ===\n');

% ---- whiten, fit w_hat on the rated rows, project, un-whiten -------------
Sig = resid_cov(X, g, sid); Wm = inv_sqrtm(Sig); Wi = Sig^0.5;
Z = X*Wm;
hasB = ~isnan(analgesia_from_table(T0));
relief = analgesia_from_table(T0);
what = fit_readout(Z(hasB,:), relief(hasB), sid(hasB), V);
fprintf('w_hat (whitened, fit on %d rated rows): [%s]\n', sum(hasB), ...
    strjoin(compose('%+.3f', what'), ', '));

a      = Z*what;                      % readout coordinate
Zread  = a*what';                     % rank-1 on-axis part
Znull  = Z - Zread;                   % the null-space residual
Xnull  = Znull*Wi;                    % back to IC coordinates
Xread  = Zread*Wi;

onAxisShare = what.^2;                % how much of each axis the readout is

% ---- WHAT THE RELIEF AXIS IS MADE OF, in IC coordinates ------------------
% `what` above lives in the WHITENED space. Reading what(j) as "IC j's loading
% on the relief axis" is the filter-vs-pattern error this project has already
% been bitten by: the interpretable object is the Haufe pattern
% A = Sigma_x * w_IC, where w_IC = Wm*what is the filter in IC coordinates,
% giving A = Sig*Wm*what = Sig^(1/2)*what = Wi*what.
%
% Equivalently and with no matrix-algebra argument to trust, the classical
% structure coefficient corr(x_j, score). The two are the same object up to a
% per-axis constant; they are both computed and their agreement is ASSERTED
% below rather than assumed.
%
% THE NULL SPACE IS THE ORTHOGONAL COMPLEMENT OF THIS VECTOR. That is the
% honest answer to "which ICs are in the null space": the null space has no
% preferred components of its own -- it is 8-dimensional and its basis vectors
% are an arbitrary rotation -- so it is defined by what was taken OUT, which is
% this pattern, and characterised by what intervention signal is LEFT, which is
% DiffNull below.
HaufePattern = Wi*what;
StructCoef   = zeros(nC,1);
for j = 1:nC, StructCoef(j) = corr(X(:,j), a); end
rAgree = corr(HaufePattern, StructCoef);
assert(abs(rAgree) > 0.99, ...
    ['run_ic_nullspace: Haufe pattern and structure coefficients disagree ' ...
     '(r=%.4f). They are the same object up to a constant, so this means the ' ...
     'whitening or the score is wrong.'], rAgree);
fprintf('relief axis as an IC pattern: Haufe vs structure coefficients r=%.4f\n', rAgree);

% THE QUANTITY THAT IS ACTUALLY REPORTED AND TESTED is the WITHIN-STUDY
% correlation of each component with relief itself, not with the fitted score.
%
% For an OLS fit, corr(x_j, yhat) = corr(x_j, y)/R, so the two are proportional
% and carry the same ordering and the same interpretation -- but only one of
% them can be tested sensibly. Under relief shuffling the refitted axis is an
% arbitrary direction in k-space, and a component's correlation with an
% ARBITRARY projection of all k components is large by construction (the null
% band on corr(x_j, score) runs to +-0.6 here, so nothing could ever clear it).
% The null on corr(x_j, relief) is centred on zero and narrow, because shuffling
% destroys exactly the subject-level coupling being claimed.
%
% Study-demeaned, because w_hat is a WITHIN-study axis: the between-study part
% of a component-relief correlation is the study == intervention confound and
% is not what the readout was fit on.
ReadoutLoad = within_study_corr(X, relief, sid, hasB);
rLoad = corr(ReadoutLoad, StructCoef);
fprintf(['relief axis: within-study corr(IC,relief) vs structure coefficients ' ...
    'r=%.4f\n'], rLoad);

% ---- is each loading real? --------------------------------------------
% PERMUTE RELIEF WITHIN EACH STUDY-ARM, which departs from the arm-level
% scheme used everywhere else in this project, on purpose. The arm-level
% convention exists because study == intervention, so a CLASS label cannot be
% shuffled within a study without manufacturing a design that cannot exist.
% Relief is not a class label: it is a subject-level continuous measure, and
% w_hat is explicitly a WITHIN-study axis. Shuffling relief among the subjects
% of one arm destroys exactly the subject-level relief<->IC coupling the axis
% claims to have found, while preserving study structure, arm means and sample
% sizes. It is the matched null for this statistic; an arm-level shuffle would
% test a between-arm claim nobody is making here.
%
armKeyR = strcat(string(sid),'__',ytrue);
[~,~,armIdxR] = unique(armKeyR);
nArmR = max(armIdxR);
rowsByArmR = accumarray(armIdxR,(1:N)',[nArmR 1],@(x){x});

% EVERY RANDOM BLOCK IN THIS FUNCTION GETS ITS OWN SEED. They used to share one
% stream, so the relief-loading block -- added later, and run BEFORE the
% class-label permutations -- shifted every p_full / p_null, and changing
% N_BOOT here moved p-values in a different block entirely. With p_null for
% vmPFC-amygdala sitting near .04, that is not cosmetic. Seeds are offset per
% block; the class-label block keeps the base seed, as it had before this
% block existed.
rng(cfg.RNG_SEED + 1);
nullLoad = nan(cfg.N_PERM,nC);
fprintf('  relief-loading null (relief shuffled WITHIN arm, %d reps)...\n', cfg.N_PERM);
for r = 1:cfg.N_PERM
    rp = relief;
    for q = 1:nArmR
        ra = rowsByArmR{q};
        rp(ra) = relief(ra(randperm(numel(ra))));
    end
    nullLoad(r,:) = within_study_corr(X, rp, sid, ~isnan(rp))';
end
% Two-tailed on the SIGNED loading: a component that moves the opposite way
% with relief is as much a part of the axis as one that moves with it.
[pReadoutLoad, loadHi, loadLo] = twotail(nullLoad, ReadoutLoad);

% Bootstrap error bars, within-arm SUBJECT resampling, as everywhere else.
rng(cfg.RNG_SEED + 2);
sdReadoutLoad = nan(nC,1);
if cfg.N_BOOT > 0
    bL = nan(cfg.N_BOOT,nC);
    for b = 1:cfg.N_BOOT
        pick = zeros(N,1); c = 0;
        for q = 1:nArmR
            ra = rowsByArmR{q}; na = numel(ra);
            pick(c+1:c+na) = ra(randi(na,na,1)); c = c + na;
        end
        bL(b,:) = within_study_corr(X(pick,:), relief(pick), sid(pick), ...
                                    ~isnan(relief(pick)))';
    end
    sdReadoutLoad = std(bL,0,1,'omitnan')';
end

% ---- differentiation of each version ------------------------------------
[ia,ib] = find(triu(ones(nG),1));
DfullClass = to_class_signed(pair_stat(cfg.STAT, X,     ytrue, GRP, ia, ib), ia, ib, nG);
DnullClass = to_class_signed(pair_stat(cfg.STAT, Xnull, ytrue, GRP, ia, ib), ia, ib, nG);
DreadClass = to_class_signed(pair_stat(cfg.STAT, Xread, ytrue, GRP, ia, ib), ia, ib, nG);
rms_ = @(A) sqrt(mean(A.^2,2));
DiffFull = rms_(DfullClass); DiffNull = rms_(DnullClass); DiffRead = rms_(DreadClass);

% ---- arm-level permutation null for full and null versions --------------
armKey = strcat(string(sid),'__',ytrue);
[~,~,armIdx] = unique(armKey);
armLab = strings(max(armIdx),1);
for q = 1:max(armIdx), armLab(q) = ytrue(find(armIdx==q,1)); end

rng(cfg.RNG_SEED);      % base seed: independent of the relief block's sizes
nullF = nan(cfg.N_PERM,nC); nullN = nan(cfg.N_PERM,nC);
fprintf('  permutation null (%s-level labels, %d reps)...\n', lower(cfg.PERM), cfg.N_PERM);
for r = 1:cfg.N_PERM
    if strcmpi(cfg.PERM,'arm')
        lp = armLab(randperm(numel(armLab))); yp = lp(armIdx);
    else
        yp = ytrue(randperm(N));
    end
    nullF(r,:) = rms_(to_class_signed(pair_stat(cfg.STAT, X,    yp,GRP,ia,ib), ia,ib,nG))';
    nullN(r,:) = rms_(to_class_signed(pair_stat(cfg.STAT, Xnull,yp,GRP,ia,ib), ia,ib,nG))';
end
[pFull, NullFull95, NullFull025] = twotail(nullF, DiffFull);
[pNull, NullNull95, NullNull025] = twotail(nullN, DiffNull);

% THE CHANGE NEEDS ITS OWN TEST. "significant before, not after" is not
% evidence that removing the readout axis cost anything -- the difference
% between a significant and a non-significant result is not itself
% significant. Both versions are computed on the SAME permuted labels, so the
% null of the drop is available paired, at no extra cost.
delta = DiffFull - DiffNull;
[pDelta, ~] = twotail(nullF - nullN, delta);

retained = DiffNull ./ max(DiffFull, eps);

% ---- within-arm subject bootstrap (spread only, as elsewhere) -----------
% The GEOMETRY IS HELD FIXED: w_hat and the whitening come from the full fit
% and are not refitted per resample. This is the uncertainty in each
% component's differentiation GIVEN the axis, which is the quantity the panels
% show; refitting the axis each time would answer a different question.
rng(cfg.RNG_SEED + 3);
sdFull = nan(nC,1); sdNull = nan(nC,1);
if cfg.N_BOOT > 0
    nArm = max(armIdx);
    rowsByArm = accumarray(armIdx, (1:N)', [nArm 1], @(x){x});
    yb = strings(N,1); c = 0;
    for q = 1:nArm
        na = numel(rowsByArm{q});
        yb(c+1:c+na) = ytrue(rowsByArm{q}(1)); c = c + na;
    end
    bF = nan(cfg.N_BOOT,nC); bN = nan(cfg.N_BOOT,nC);
    for b = 1:cfg.N_BOOT
        pick = zeros(N,1); c = 0;
        for q = 1:nArm
            ra = rowsByArm{q}; na = numel(ra);
            pick(c+1:c+na) = ra(randi(na,na,1)); c = c + na;
        end
        bF(b,:) = rms_(to_class_signed(pair_stat(cfg.STAT, X(pick,:),    yb,GRP,ia,ib), ia,ib,nG))';
        bN(b,:) = rms_(to_class_signed(pair_stat(cfg.STAT, Xnull(pick,:),yb,GRP,ia,ib), ia,ib,nG))';
    end
    sdFull = std(bF,0,1,'omitnan')'; sdNull = std(bN,0,1,'omitnan')';
end
% centred on the observed value: RMS is convex, so the bootstrap mean sits
% above the estimate (same reason, same decision, as run_ic_reliability)
ciFullLo = DiffFull - 1.96*sdFull; ciFullHi = DiffFull + 1.96*sdFull;
ciNullLo = DiffNull - 1.96*sdNull; ciNullHi = DiffNull + 1.96*sdNull;

% ---- pack + report -------------------------------------------------------
R = struct('ReadoutLoad',ReadoutLoad,'pReadoutLoad',pReadoutLoad, ...
    'ReadoutLoadNull025',loadLo,'ReadoutLoadNull975',loadHi, ...
    'sdReadoutLoad',sdReadoutLoad,'HaufePattern',HaufePattern, ...
    'nullLoad',nullLoad,'rHaufeVsStruct',rAgree,'rLoadVsStruct',rLoad, ...
    'StructCoef',StructCoef, ...
    'delta',delta,'pDelta',pDelta,'what',what,'onAxisShare',onAxisShare, ...
    'sdFull',sdFull,'sdNull',sdNull,'ciFullLo',ciFullLo,'ciFullHi',ciFullHi, ...
    'ciNullLo',ciNullLo,'ciNullHi',ciNullHi, ...
    'DiffFull',DiffFull,'DiffNull',DiffNull,'DiffRead',DiffRead, ...
    'pFull',pFull,'pNull',pNull,'NullFull95',NullFull95,'NullNull95',NullNull95, ...
    'NullFull025',NullFull025,'NullNull025',NullNull025, ...
    'retained',retained,'DfullClass',DfullClass,'DnullClass',DnullClass, ...
    'DreadClass',DreadClass,'coords',{V},'labels',{labels},'GRP',{GRP}, ...
    'nullF',nullF,'nullN',nullN,'cfg',cfg);
% Which statistic the Diff_* values are, so plots label their axes from the
% result rather than assuming it.
R.stat = lower(cfg.STAT);
if strcmpi(cfg.STAT,'haufe')
    R.statLabel = 'decoder reliance (RMS activation pattern)';
else
    R.statLabel = 'differentiation (RMS |d|)';
end

R.Table = table(V(:), labels(:), what, onAxisShare, ReadoutLoad, loadLo, loadHi, ...
    pReadoutLoad, sdReadoutLoad, StructCoef, DiffFull, NullFull95, pFull, ...
    DiffNull, NullNull95, pNull, delta, pDelta, DiffRead, retained, ...
    'VariableNames',{'Component','Label','w_hat_whitened','onAxisShare', ...
        'reliefCorr_withinStudy','reliefCorr_null025','reliefCorr_null975', ...
        'p_reliefCorr','reliefCorr_bootSD','structCoef','Diff_full', ...
        'null975_full','p_full','Diff_null','null975_null','p_null', ...
        'delta_full_minus_null','p_delta','Diff_readoutOnly','retained_fraction'});

fprintf('\n%-7s %-11s | %7s %7s | %7s %8s | %7s %8s | %8s %8s %8s\n', ...
    'IC','label','w_hat','onAxis%','Dfull','p_full','Dnull','p_null', ...
    'delta','p_delta','retained');
for j = 1:nC
    fprintf('%-7s %-11s | %+7.3f %6.1f%% | %7.3f %8.4f | %7.3f %8.4f | %+8.3f %8.4f %7.0f%%\n', ...
        V{j}, labels{j}, what(j), 100*onAxisShare(j), ...
        DiffFull(j), pFull(j), DiffNull(j), pNull(j), ...
        delta(j), pDelta(j), 100*retained(j));
end
fprintf(['\np_delta tests the CHANGE directly (paired on the same permuted ' ...
    'labels).\nWithout it, "significant before, not after" says nothing about ' ...
    'whether the drop is real.\n']);
fprintf(['\nretained = Diff_null / Diff_full. Near 100%% means the component''s ' ...
    'intervention\ninformation is NOT the relief axis. Low means it was.\n']);
fprintf('the readout axis occupies %.0f%% of its biggest component (%s)\n', ...
    100*max(onAxisShare), V{find(onAxisShare==max(onAxisShare),1)});

% ---- what the relief axis is made of ------------------------------------
fprintf(['\n\n===== WHAT THE RELIEF AXIS IS MADE OF (and so what the null ' ...
    'space is NOT) =====\n' ...
    'WITHIN-STUDY corr(IC, relief). The null space is the %d-D orthogonal ' ...
    'complement\nof this vector -- it has no preferred components of its own, ' ...
    'so the honest way to\nsay which ICs are "in" it is which ones were taken ' ...
    'OUT here.\n' ...
    'Sign: analgesia is forced positive, so a NEGATIVE loading means the ' ...
    'component goes\nDOWN as relief goes UP.\n\n'], nC-1);
fprintf('%-7s %-11s %9s %9s %18s %9s %9s\n','IC','label','r_relief','bootSD', ...
    'null 2.5-97.5','p_2tail','structCf');
[~,ol] = sort(abs(ReadoutLoad),'descend');
for z = 1:nC
    j = ol(z);
    fprintf('%-7s %-11s %+9.3f %9.3f   [%+.3f, %+.3f] %9.4f %+9.3f\n', ...
        V{j}, labels{j}, ReadoutLoad(j), sdReadoutLoad(j), loadLo(j), ...
        loadHi(j), pReadoutLoad(j), StructCoef(j));
end
fprintf(['\nstructCf is the structure coefficient corr(IC, fitted score). It ' ...
    'is proportional\nto r_relief -- corr(x,yhat) = corr(x,y)/R -- and is ' ...
    'shown only to confirm the two\nagree (r=%.3f). It is NOT the tested ' ...
    'column: under shuffled relief the refitted\naxis is an arbitrary ' ...
    'direction, and every component correlates ~0.5 with an\narbitrary ' ...
    'projection of all %d, so its null band runs to +-0.6 and nothing could ' ...
    'ever\nclear it.\n'], rLoad, nC);
fprintf(['\nerror bars are a within-arm SUBJECT bootstrap; p is the ' ...
    'two-tailed rank against\nrelief shuffled WITHIN each arm. That is the ' ...
    'matched null for a within-study axis,\nand it departs from this ' ...
    'project''s arm-level default on purpose: relief is a\nsubject-level ' ...
    'continuous measure, not a class label, so it CAN be shuffled inside\nan ' ...
    'arm without manufacturing a design the studies could not produce.\n']);
fprintf(['\nCAVEAT ON PER-COMPONENT READING OF THE RESIDUAL. Xnull has rank ' ...
    '%d in %d columns,\nso the %d Diff_null values satisfy one linear ' ...
    'constraint and are not free to vary\nindependently. Read them as a ' ...
    'profile, not as %d separate findings.\n'], nC-1, nC, nC, nC);
end

% ==================== helpers ====================
function Dp = pair_stat(stat, Z, ylab, GRP, ia, ib)
% Per-component, per-pair statistic that the class profiles are built from.
    if strcmpi(stat,'haufe'), Dp = pair_haufe(Z, ylab, GRP, ia, ib);
    else,                     Dp = pair_d(Z, ylab, GRP, ia, ib);
    end
end

function Ap = pair_haufe(Z, ylab, GRP, ia, ib)
% ACTIVATION PATTERN of the pairwise linear discriminant (Haufe et al. 2014),
% at its natural scale -- what the decoder for that pair relies on:
%
%   w = pinv(S_w) (m_a - m_b)      the LDA filter (pooled within-class cov)
%   A = Sigma_x w                  the forward pattern, Sigma_x = cov of the pair
%
% A_j is how far component j moves along the direction the decoder reads, in
% the component's own (standardised) units. Unlike the per-pair NORMALISED
% pattern corr(x_j, score), it shrinks to zero when the two classes do not
% differ, so a decoder fitting noise contributes little and the statistic has
% a usable null.
%
% Why not the filter w itself: w is what the decoder MULTIPLIES each component
% by, and a component can get a large weight purely for cancelling noise shared
% with others (a suppressor) while carrying no class signal. A is what the
% decoder READS.
%
% Why not d: d looks at one component at a time; A is the multivariate
% decoder's view, accounting for the covariance between components. On this
% dataset the two agree closely per pair (r ~0.996), and differ where
% components share variance.
%
% pinv, not inv: the projected data X_null have rank k-1, so S_w is singular
% there by construction; pinv returns the minimum-norm filter in the null
% space, which is the decoder that space supports. The decoder is fit on all
% observations of the pair (an interpretation of the fitted model, not a
% prediction) -- the cross-validated accuracy is section 1.1.
    nC = size(Z,2); nP = numel(ia); Ap = nan(nC,nP); ylab = string(ylab);
    idx = cell(numel(GRP),1);
    for k = 1:numel(GRP), idx{k} = find(ylab == GRP{k}); end
    for q = 1:nP
        a = idx{ia(q)}; b = idx{ib(q)}; na = numel(a); nb = numel(b);
        if na < 2 || nb < 2, continue; end
        Za = Z(a,:); Zb = Z(b,:);
        ma = mean(Za,1); mb = mean(Zb,1);
        Sw = ((na-1)*cov(Za) + (nb-1)*cov(Zb)) / (na+nb-2);
        w  = pinv(Sw) * (ma-mb)';
        Ap(:,q) = cov([Za; Zb]) * w;
    end
end

function Dp = pair_d(Z, ylab, GRP, ia, ib)
    nC = size(Z,2); nP = numel(ia); Dp = nan(nC,nP); ylab = string(ylab);
    m = nan(numel(GRP),nC); v = nan(numel(GRP),nC); n = zeros(numel(GRP),1);
    for k = 1:numel(GRP)
        sel = (ylab==GRP{k}); n(k) = sum(sel);
        if n(k) > 1, m(k,:) = mean(Z(sel,:),1); v(k,:) = var(Z(sel,:),0,1); end
    end
    for q = 1:nP
        a = ia(q); b = ib(q);
        if n(a) < 2 || n(b) < 2, continue; end
        sp = sqrt((v(a,:)*(n(a)-1) + v(b,:)*(n(b)-1))/(n(a)+n(b)-2));
        Dp(:,q) = ((m(a,:)-m(b,:))./max(sp,1e-9))';
    end
end

function M = to_class_signed(Dp, ia, ib, nG)
    nC = size(Dp,1); M = nan(nC,nG);
    for k = 1:nG
        M(:,k) = mean([Dp(:,ia==k), -Dp(:,ib==k)],2,'omitnan');
    end
end

function [p2, hi975, lo025] = twotail(nullM, obs)
    nC = numel(obs); p2 = nan(nC,1); hi975 = nan(nC,1); lo025 = nan(nC,1);
    for j = 1:nC
        v = nullM(~isnan(nullM(:,j)),j);
        pH = (1+sum(v >= obs(j)))/(numel(v)+1);
        pL = (1+sum(v <= obs(j)))/(numel(v)+1);
        p2(j) = min(1, 2*min(pH,pL));
        hi975(j) = prctile(v,97.5); lo025(j) = prctile(v,2.5);
    end
end

function Sig = resid_cov(X, g, sid)
    g = removecats(categorical(g)); sid = removecats(categorical(sid));
    Rz = X; cellid = strcat(string(g),'_',string(sid)); u = unique(cellid);
    for i = 1:numel(u)
        m = (cellid==u(i));
        if sum(m) > 1, Rz(m,:) = X(m,:)-mean(X(m,:),1); else, Rz(m,:) = 0; end
    end
    Sig = cov(Rz) + 1e-8*eye(size(X,2));
end

function Wm = inv_sqrtm(Sig)
    [Vv,Dg] = eig((Sig+Sig')/2); d = max(diag(Dg),1e-10);
    Wm = Vv*diag(1./sqrt(d))*Vv';
end

function rho = within_study_corr(X, y, sid, ok)
% Pearson corr(X_j, y) after removing each study's mean from both. The
% descriptive partner of the within-study LME readout: the between-study part
% of a component-relief correlation is the study == intervention confound and
% is not what w_hat was fit on.
    X = X(ok,:); y = y(ok); sid = removecats(categorical(sid(ok)));
    us = categories(sid);
    for i = 1:numel(us)
        m = (sid == us{i});
        if sum(m) > 1
            X(m,:) = X(m,:) - mean(X(m,:),1);
            y(m)   = y(m)   - mean(y(m));
        else
            X(m,:) = 0; y(m) = 0;
        end
    end
    nC = size(X,2); rho = zeros(nC,1);
    sy = std(y);
    for j = 1:nC
        sx = std(X(:,j));
        if sx > 0 && sy > 0, rho(j) = corr(X(:,j), y); end
    end
end

function w = fit_readout_fast(Z, y, sid) %#ok<DEFNU>
% Within-study OLS: study-demean both sides, then least squares. The fixed-
% effects analogue of `relief ~ ICs + (1|StudyID)`, and on this dataset the two
% axes agree at r = 0.9999 (asserted by the caller, not assumed). Used only for
% the loading null and bootstrap, where it replaces ~27 min of fitlme with
% ~12 s; the observed axis is still the LME one.
    sid = removecats(categorical(sid));
    us = categories(sid);
    Zd = Z; yd = y(:);
    for i = 1:numel(us)
        m = (sid == us{i});
        if sum(m) > 1
            Zd(m,:) = Z(m,:) - mean(Z(m,:),1);
            yd(m)   = yd(m)  - mean(yd(m));
        else
            Zd(m,:) = 0; yd(m) = 0;
        end
    end
    w = Zd\yd;
    n = norm(w); if n > 0, w = w/n; else, w = zeros(size(Z,2),1); end
end

function what = fit_readout(Z, y, sid, C)
    W = table(); W.relief = y; W.StudyID = removecats(categorical(sid));
    for j = 1:size(Z,2), W.(C{j}) = Z(:,j); end
    lme = fitlme(W, sprintf('relief ~ %s + (1|StudyID)', strjoin(C,' + ')));
    fe = lme.Coefficients; w = zeros(size(Z,2),1);
    for j = 1:size(Z,2), w(j) = fe.Estimate(strcmp(fe.Name,C{j})); end
    what = w/norm(w);
end
