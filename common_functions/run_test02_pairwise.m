function R = run_test02_pairwise(varargin)
% RUN_TEST02_PAIRWISE  Test 0 and Test 2 in ONE pairwise analysis.
%
% Both tests ask whether intervention is decodable from the neural coordinates;
% they differ in what they take away first. Running them on the same folds,
% the same pairs and the same train-only geometry makes their bars directly
% comparable, which they are not when the two scripts are run separately.
%
% Every number is 2-class balanced accuracy (chance 0.5) averaged over the 28
% intervention pairs -- so no bar can beat another just by having more
% dimensions, which is what made the 8-way versions uninterpretable.
%
% THE FOUR CONDITIONS
%   full        decode from all k whitened coordinates, all subjects.
%               The reference: everything the coordinates know. (Test 2)
%   full_strat  the same decode, but subjects are first binned into equal-count
%               bands of ACTUAL relief and every comparison happens WITHIN a
%               band, so the two arms being separated are matched on the relief
%               they actually experienced. Above-floor here cannot be explained
%               by "these interventions just worked better". (Test 0)
%   null        decode from the k-1 directions orthogonal to the readout axis --
%               everything EXCEPT the relief the readout predicts. (Test 2)
%   readout     decode from the position along the readout axis alone: predicted
%               relief and nothing else. (Test 2)
%
% THE CONTROL YOU NEED TO READ full_strat (computed, off the figure by default)
%   full_nmatch full model with the TRAINING SET SUBSAMPLED to the per-band size.
%               full_strat sees ~1/N_BINS of the data, so full_strat < full could
%               be a sample-size effect rather than lost relief information. The
%               honest comparison for full_strat is full_nmatch, not full. Add
%               it to the figure with plotTest2DimFair(...,'Sets',{...}).
%               Subsampling is per class per fold, averaged over N_SUB draws.
%
% PERMUTATION FLOOR. Default 'PERM','arm': the intervention label is permuted
% between ARMS so every subject in a study-arm keeps one shared label, which is
% how labels actually occur given study == intervention. 'subject' (what
% run_test2/run_test2_dimfair use) shuffles labels across individuals, which
% manufactures studies with mixed interventions and changes the floor; 'both'
% reports the pair so the difference is visible rather than assumed. The floor
% is computed SEPARATELY PER CONDITION, because each has its own null.
%
% Geometry (standardization, Sigma_resid whitening, the readout axis w) is fit
% on TRAINING STUDIES ONLY via fit_fold_geometry, pooled over all groups.
%
% Usage
%   R = run_test02_pairwise('COORDS',C5);
%   R = run_test02_pairwise('COORDS',C5,'PERM','both','N_BINS',5);
%   plotTest2DimFair(R, 'Test 0 + Test 2 - pairwise');
%
% Options
%   'MAT','MODE'('loso'|'cv'),'KFOLD','COORDS'
%   'N_BINS'  equal-count relief bands for full_strat (default 7, as run_test0)
%   'MIN_CLASS_PER_BIN'  a class needs this many rows in a band to be decoded
%                        there (default 5, as run_test0)
%   'N_SUB'   subsample draws for full_nmatch (default 10)
%   'N_PERM'  permutations per condition (default 200; 0 to skip)
%   'PERM'    'arm' (default) | 'subject' | 'both'
%   'N_BOOT'  study bootstrap resamples (default 1000)
%   'RNG_SEED'
%
% Returns a struct shaped for plotTest2DimFair (sets, dims, agg, BA, boot,
% perm, usable, target, mode) plus PairNames and Table/PairTable for CSVs.
%
% See also RUN_TEST2_DIMFAIR, RUN_TEST0_DECODE, FIT_FOLD_GEOMETRY,
%          PLOTTEST2DIMFAIR.

p = inputParser;
addParameter(p,'MAT','datamat.mat');
% 'TBL': a table to use instead of loading MAT (e.g. one with the IC product
% columns from ic_product_table). The has_behavior filter is still applied.
addParameter(p,'TBL',[],@(x)isempty(x)||istable(x));
addParameter(p,'MODE','loso');
addParameter(p,'KFOLD',5);
addParameter(p,'COORDS',{});
addParameter(p,'N_BINS',7);
addParameter(p,'MIN_CLASS_PER_BIN',5);
addParameter(p,'N_SUB',10);
addParameter(p,'N_PERM',200);
addParameter(p,'PERM','arm');
addParameter(p,'N_BOOT',1000);
addParameter(p,'RNG_SEED',7);
parse(p,varargin{:}); cfg = p.Results;
% rng(seed,'twister'), not rng(seed): parallel workers default to a different
% generator, so a bare rng(seed) gave DIFFERENT draws in parfor than in a
% serial session with the same seed. 'twister' is the ordinary session
% default, so serial results are unchanged.
rng(cfg.RNG_SEED,'twister');
assert(any(strcmpi(cfg.PERM,{'arm','subject','both'})), ...
    'run_test02_pairwise: PERM must be ''arm'', ''subject'' or ''both''.');
isLOSO = strcmpi(cfg.MODE,'loso');

GRP = nps_group_names(); nG = numel(GRP);
if ~isempty(cfg.TBL), T = cfg.TBL; else, S = load(cfg.MAT); T = S.tbl2; end
if isempty(cfg.COORDS), cfg.COORDS = ica_kept_coords(T); end
C = cfg.COORDS; k = numel(C);

% Relief is needed both for the readout fit and for the Test-0 bands, so this
% runs on the arms that have ratings.
[~, T] = has_behavior(T);
relief = analgesia_from_table(T);
D = T{:,GRP}; [~,gi] = max(D,[],2);
g   = categorical(gi,1:nG,GRP);
ytrue = string(g);
sid = removecats(categorical(T.StudyID));
X   = T{:,C};
N   = height(T);

edges = quantile(relief, linspace(0,1,cfg.N_BINS+1));
edges(1) = -inf; edges(end) = inf;
bin = discretize(relief, edges);

fprintf('=== TEST 0 + TEST 2, PAIRWISE | %s | COORDS={%s} (k=%d) | %d relief bands | chance 0.500 ===\n', ...
    upper(cfg.MODE), strjoin(C,','), k, cfg.N_BINS);

% ---------------- folds + train-only geometry ----------------
studies = categories(sid);
if isLOSO
    foldTe = arrayfun(@(s) (sid==studies{s}), 1:numel(studies), 'UniformOutput',false);
else
    cvp = cvpartition(removecats(g),'KFold',cfg.KFOLD);
    foldTe = arrayfun(@(f) test(cvp,f), 1:cvp.NumTestSets, 'UniformOutput',false);
end
F = fit_fold_geometry(X, relief, g, sid, foldTe, C);
wAll = cell2mat(arrayfun(@(f) f.what', F, 'UniformOutput',false)');
fprintf('fitted %d folds. mean w_hat = [%s]\n\n', numel(F), ...
    strjoin(compose('%+.3f', mean(wAll,1)),', '));

[ia,ib] = find(triu(ones(nG),1));
nP = numel(ia);
pairNames = arrayfun(@(a,b) sprintf('%s vs %s',GRP{a},GRP{b}), ia, ib, ...
    'UniformOutput',false);

SETS = {'full','full_strat','null','readout','full_nmatch'};
DIMS = [k, k, k-1, 1, k];

% ---------------- observed ----------------
BA  = nan(nP, numel(SETS));
OOF = cell(nP, numel(SETS));
for s = 1:numel(SETS)
    [BA(:,s), OOF(:,s)] = all_pairs(F, g, GRP, ia, ib, SETS{s}, bin, cfg);
end
agg = mean(BA,1,'omitnan');
usable = ~isnan(BA(:,1));

% ---------------- bootstrap over studies ----------------
boot = nan(cfg.N_BOOT, numel(SETS));
us = categories(sid);
for b = 1:cfg.N_BOOT
    pick = us(randi(numel(us), numel(us), 1));
    keepRow = false(N,1);
    for i = 1:numel(pick), keepRow = keepRow | (sid==pick{i}); end
    for s = 1:numel(SETS)
        v = nan(nP,1);
        for q = 1:nP
            o = OOF{q,s};
            if isempty(o), v(q) = BA(q,s); continue; end
            if isfield(o,'yhatD') && ~isempty(o.yhatD)
                % full_nmatch: resample studies within EACH subsample draw and
                % average -- the same estimator as the observed value
                vv = nan(size(o.yhatD,2),1);
                for rr = 1:size(o.yhatD,2)
                    vv(rr) = ba_from_parts(o.yhatD(:,rr), o.scoredD(:,rr) & keepRow, o.pos, o.neg);
                end
                v(q) = mean(vv,'omitnan'); continue
            end
            if o.approx, v(q) = BA(q,s); continue; end
            v(q) = ba_from_parts(o.yhat, o.scored & keepRow, o.pos, o.neg);
        end
        boot(b,s) = mean(v,'omitnan');
    end
end

% ---------------- permutation floors, per condition ----------------
armKey = strcat(string(sid),'__',ytrue);
[~,~,armIdx] = unique(armKey);
armLab = strings(max(armIdx),1);
for a = 1:max(armIdx), armLab(a) = ytrue(find(armIdx==a,1)); end

if strcmpi(cfg.PERM,'both'), schemeList = {'arm','subject'}; else, schemeList = {lower(cfg.PERM)}; end
permOut = struct('scheme',{},'perm',{},'floor',{},'p',{});
for z = 1:numel(schemeList)
    if cfg.N_PERM <= 0, break; end
    sch = schemeList{z};
    fprintf('  permutation floor (%s-level labels, %d reps x %d conditions)...\n', ...
        sch, cfg.N_PERM, numel(SETS));
    nullA = nan(cfg.N_PERM, numel(SETS));
    for r = 1:cfg.N_PERM
        switch sch
            case 'arm'
                lp = armLab(randperm(numel(armLab)));
                gp = categorical(lp(armIdx), GRP, GRP);
            case 'subject'
                gp = g(randperm(N));
        end
        for s = 1:numel(SETS)
            pb = all_pairs(F, gp, GRP, ia, ib, SETS{s}, bin, cfg);
            nullA(r,s) = mean(pb,1,'omitnan');
        end
    end
    e = numel(permOut)+1;
    permOut(e).scheme = sch;
    permOut(e).perm   = nullA;
    permOut(e).floor  = mean(nullA,1,'omitnan');
    pv = nan(1,numel(SETS));
    for s = 1:numel(SETS)
        v = nullA(~isnan(nullA(:,s)),s);
        if ~isempty(v), pv(s) = (1+sum(v >= agg(s)))/(numel(v)+1); end
    end
    permOut(e).p = pv;
end

% ---------------- pack (plotTest2DimFair-shaped) ----------------
R = struct();
R.sets = SETS; R.dims = DIMS; R.BA = BA; R.agg = agg;
R.usable = usable; R.boot = boot;
R.perm = nan(max(cfg.N_PERM,1), numel(SETS));
R.PermScheme = '';
if ~isempty(permOut)
    R.perm       = permOut(1).perm;
    R.PermScheme = permOut(1).scheme;
    R.PermFloor  = permOut(1).floor;
    R.pPerm      = permOut(1).p;
    if numel(permOut) > 1
        R.Perm2Scheme = permOut(2).scheme;
        R.Perm2Floor  = permOut(2).floor;
        R.Perm2p      = permOut(2).p;
    end
end
R.targets = pairNames; R.target = 'pairwise'; R.mode = cfg.MODE;
R.PairNames = pairNames; R.PairI = ia; R.PairJ = ib;
R.w = wAll; R.cfg = cfg;

R.Table = array2table(BA,'VariableNames',SETS);
R.Table = addvars(R.Table, pairNames, 'Before',1, 'NewVariableNames','Pair');
R.PairTable = R.Table;

% ---------------- report ----------------
fprintf('\n%-12s %5s %9s %18s %9s\n','condition','dims','bal.acc','95%% CI (studies)','perm p');
for s = 1:numel(SETS)
    ci = prctile(boot(:,s),[2.5 97.5]);
    if isfield(R,'pPerm'), pvs = sprintf('%9.4f', R.pPerm(s)); else, pvs = sprintf('%9s','-'); end
    fprintf('%-12s %5d %9.3f     [%.3f, %.3f] %s\n', SETS{s}, DIMS(s), agg(s), ci(1), ci(2), pvs);
end
if isfield(R,'PermFloor')
    fprintf('%-12s %5s %9s  floors: %s\n','(perm floor)','-','', ...
        strjoin(compose('%.3f',R.PermFloor),' '));
    fprintf('   scheme = %s-level labels', R.PermScheme);
    if isfield(R,'Perm2Floor')
        fprintf(' | %s-level floors: %s', R.Perm2Scheme, ...
            strjoin(compose('%.3f',R.Perm2Floor),' '));
    end
    fprintf('\n');
end

fprintf('\n--- readings ---\n');
d = @(a,b) mean(BA(usable,strcmp(SETS,a)) - BA(usable,strcmp(SETS,b)),'omitnan');
pw = @(a,b) signrank(BA(usable,strcmp(SETS,a)) - BA(usable,strcmp(SETS,b)));
fprintf('full_strat vs full_nmatch = %+.3f (p=%.4f)  <- the Test-0 question,\n', ...
    d('full_strat','full_nmatch'), pw('full_strat','full_nmatch'));
fprintf('    N-matched. Near zero => relief-matching costs nothing, i.e.\n');
fprintf('    intervention identity is not carried by relief magnitude.\n');
fprintf('full_strat vs full        = %+.3f (p=%.4f)  (confounded by sample size --\n', ...
    d('full_strat','full'), pw('full_strat','full'));
fprintf('    full_strat trains on ~1/%d of the rows; use the line above)\n', cfg.N_BINS);
fprintf('null  vs full             = %+.3f (p=%.4f)\n', d('null','full'), pw('null','full'));
fprintf('readout vs full           = %+.3f (p=%.4f)\n', d('readout','full'), pw('readout','full'));
end

% ==================== helpers ====================
function [PairBA, OOF] = all_pairs(F, g, GRP, ia, ib, setName, bin, cfg)
    nP = numel(ia);
    PairBA = nan(nP,1);
    keepOOF = nargout > 1;
    if keepOOF
        OOF = repmat({[]}, nP, 1);
    end
    ys = string(g);
    for q = 1:nP
        pos = (ys==GRP{ia(q)}); neg = (ys==GRP{ib(q)});
        [PairBA(q), o] = decode_pair(F, pos, neg, setName, bin, cfg);
        if keepOOF, OOF{q} = o; end
    end
end

function [ba, oof] = decode_pair(F, pos, neg, setName, bin, cfg)
% One pair, one condition. `full_strat` loops relief bands and pools the
% out-of-fold predictions across them; `full_nmatch` averages over subsampled
% training sets and therefore has no single cached prediction vector.
    n = numel(pos);
    switch setName
        case 'full_strat'
            yhat = false(n,1); scored = false(n,1);
            for b = 1:cfg.N_BINS
                rowMask = (bin==b);
                [~, yh, sc] = one_pass(F, pos, neg, 'full', rowMask, cfg, []);
                yhat(sc) = yh(sc); scored = scored | sc;
            end
            ba = ba_from_parts(yhat, scored, pos, neg);
            oof = struct('yhat',yhat,'scored',scored,'pos',pos,'neg',neg,'approx',false);

        case 'full_nmatch'
            % Training rows thinned to the per-band share, averaged over draws.
            % Each draw's out-of-fold predictions are KEPT so the study
            % bootstrap can resample them. They used not to be, and the
            % bootstrap fell back to the observed value in every draw -- a
            % zero-width CI ([0.526, 0.526]) for this condition.
            v = nan(cfg.N_SUB,1);
            YD = false(n,cfg.N_SUB); SD = false(n,cfg.N_SUB);
            for r = 1:cfg.N_SUB
                [v(r), YD(:,r), SD(:,r)] = one_pass(F, pos, neg, 'full', true(n,1), cfg, 1/cfg.N_BINS);
            end
            ba = mean(v,'omitnan');
            oof = struct('yhat',[],'scored',[],'yhatD',YD,'scoredD',SD, ...
                'pos',pos,'neg',neg,'approx',false);

        otherwise
            [ba, yhat, scored] = one_pass(F, pos, neg, setName, true(n,1), cfg, []);
            oof = struct('yhat',yhat,'scored',scored,'pos',pos,'neg',neg,'approx',false);
    end
end

function [ba, yhat, scored] = one_pass(F, pos, neg, featMode, rowMask, cfg, thin)
% Out-of-fold decode restricted to rowMask. `thin` (a fraction, or []) keeps
% only that share of each class's training rows, for the N-matched control.
    n = numel(pos);
    yhat = false(n,1); scored = false(n,1);
    for f = 1:numel(F)
        tr = F(f).tr & rowMask; te = F(f).te & rowMask;
        trP = tr & pos; trN = tr & neg;
        if ~isempty(thin)
            trP = thin_mask(trP, thin); trN = thin_mask(trN, thin);
        end
        if sum(trP) < cfg.MIN_CLASS_PER_BIN || sum(trN) < cfg.MIN_CLASS_PER_BIN
            continue
        end
        teP = te & pos; teN = te & neg;
        if ~any(teP) && ~any(teN), continue; end

        % map global row indices into this fold's Ztr/Zte row order
        iTr = cumsum(F(f).tr); iTe = cumsum(F(f).te);
        selTr = iTr(trP | trN); ytr = trP(trP | trN);
        selTe = iTe(teP | teN);

        Ztr = F(f).Ztr(selTr,:); Zte = F(f).Zte(selTe,:);
        switch featMode
            case 'full',    A = Ztr;            B = Zte;
            case 'null',    A = Ztr*F(f).Nb;    B = Zte*F(f).Nb;
            case 'readout', A = Ztr*F(f).what;  B = Zte*F(f).what;
        end
        pred = lda2(A, ytr, B);
        idx = find(teP | teN);
        yhat(idx) = pred; scored(idx) = true;
    end
    ba = ba_from_parts(yhat, scored, pos, neg);
end

function m = thin_mask(m, frac)
% Keep `frac` of the rows, but never ask for more rows than exist: under
% arm-level permutation a class can have 0 or 1 training rows in a fold, and
% the floor of 2 would then exceed the pool and error out of randperm. Such a
% fold is dropped downstream by the MIN_CLASS_PER_BIN guard anyway.
    idx = find(m);
    kn = min(numel(idx), max(2, round(numel(idx)*frac)));
    m = false(size(m));
    if kn >= 1, m(idx(randperm(numel(idx), kn))) = true; end
end

function pred = lda2(Ftr, ytr, Fte)
% Two-class LDA, uniform priors (threshold at the midpoint of the projected
% class means). Equivalent to fitcdiscr pseudoLinear + uniform prior, but fast
% enough to sit inside a permutation loop.
    m1 = mean(Ftr(ytr,:),1); m0 = mean(Ftr(~ytr,:),1);
    Sw = cov([Ftr(ytr,:)-m1; Ftr(~ytr,:)-m0]) + 1e-6*eye(size(Ftr,2));
    wv = Sw\(m1-m0)';
    pred = (Fte*wv) > 0.5*(m0+m1)*wv;
end

function ba = ba_from_parts(yhat, scored, pos, neg)
    mp = scored & pos; mn = scored & neg;
    if ~any(mp) || ~any(mn), ba = NaN; return, end
    ba = 0.5*(mean(yhat(mp)) + mean(~yhat(mn)));
end
