function R = run_test2_dimfair(varargin)
% RUN_TEST2_DIMFAIR  Test 2 (spec §6) as a DIMENSION-FAIR 2-class comparison.
%
% WHY THIS EXISTS. run_test2 decodes 8 classes and compares A_readout (1 dim)
% with A_null (k-1 dims). At k=9 that comparison cannot be won or lost on
% content: a single scalar puts 8 class means on a line, so 8-way balanced
% accuracy sits at the floor for ANY 1-D feature (measured: readout 0.126,
% random-1d 0.156, NPS alone 0.123, chance 0.125 -- and NPS alone is at chance
% under random CV too, so this is not a LOSO artifact). Meanwhile A_null
% matches a random (k-1)-D subspace. Both ends of the spec's predicted pattern
% are dimension counting.
%
% The fix is to ask the same question where 1-D is actually viable: 2-class
% decoding, chance 0.5. Two targets:
%   'pairwise'   every intervention pair (28 at 8 groups)
%   'onevsrest'  each intervention against all others (8)
%
% THE THREE NUMBERS THAT MATTER are all 1-dimensional, so no dimension count
% can explain a difference between them:
%   readout  w_hat alone                              (the relief axis)
%   full1    the best discriminating direction in z   (train-only LDA axis)
%   null1    that same direction with its on-w_hat part deleted
%
% full1 is identical to `full` by construction -- a 2-class LDA on k dims IS a
% threshold on one Fisher direction -- so the two columns agreeing to the digit
% is the check that the hand-rolled discriminant matches the full-space
% classifier. It is reported anyway so the 1-D block (readout / rand1 / full1 /
% null1) can be read off at a glance.
%
% Thesis (null-space dominance) predicts  null1 ~= full1 >> readout: the best
% way to tell two interventions apart survives deleting the relief axis. The
% falsifier is null1 << full1 (the discriminative direction IS largely the
% relief axis) or readout ~= full1 (relief magnitude is the whole story).
%
% Matched-dimension controls remain, now interpretable rather than decisive:
%   readout vs rand1     is the relief axis special among 1-D directions?
%   null    vs randk1    is the null space special among (k-1)-D subspaces?
%
% INFERENCE. The primary test is the PAIRED difference between feature sets
% across targets (signed-rank over the targets) -- every set sees identical
% folds, rows and geometry, so the pairing is exact. Bootstrap over studies
% gives CIs on the aggregate; the permutation floor (labels shuffled) says
% whether a set beats chance at all given the study==intervention confound,
% which matters because study-out CV can push balanced accuracy below 0.5.
%
% Geometry (standardization, whitening, w_hat) is fit on TRAINING STUDIES ONLY
% via fit_fold_geometry, pooled over ALL groups -- not just the two being
% compared -- so w_hat is estimated the same way for every target.
%
% Usage
%   R = run_test2_dimfair();                            % LOSO, pairwise
%   R = run_test2_dimfair('TARGET','onevsrest');
%   R = run_test2_dimfair('MODE','cv','N_PERM',0);      % fast ceiling pass
%
% Options
%   'MAT','MODE'('loso'|'cv'),'KFOLD','COORDS','TARGET'('pairwise'|'onevsrest')
%   'N_RAND' random projections averaged per target (default 100)
%   'N_PERM' label permutations for the floor (default 200; 0 to skip)
%   'N_BOOT' study bootstrap resamples (default 1000)
%   'RNG_SEED'
%
% See also RUN_TEST2, FIT_FOLD_GEOMETRY, PLOTTEST2DIMFAIR.

p = inputParser;
addParameter(p,'MAT','datamat.mat');
addParameter(p,'MODE','loso');
addParameter(p,'KFOLD',5);
addParameter(p,'COORDS',{});
addParameter(p,'TARGET','pairwise');
addParameter(p,'N_RAND',100);
addParameter(p,'N_PERM',200);
addParameter(p,'N_BOOT',1000);
addParameter(p,'RNG_SEED',7);
parse(p,varargin{:}); cfg = p.Results; rng(cfg.RNG_SEED);
isLOSO = strcmpi(cfg.MODE,'loso');
modeLabel = ternary(isLOSO,'LOSO',sprintf('%d-fold random CV',cfg.KFOLD));

GRP = nps_group_names();
S = load(cfg.MAT); T = S.tbl2;
if isempty(cfg.COORDS), cfg.COORDS = ica_kept_coords(T); end
C = cfg.COORDS; k = numel(C);

% Models relief, so it runs on the arms that have ratings (the imaging-only
% arm has no y for the readout fit and would not be skipped by the CV splits).
[~, T] = has_behavior(T);
relief = analgesia_from_table(T);
D = T{:,GRP}; [~,gi] = max(D,[],2);
g   = categorical(gi,1:numel(GRP),GRP);
sid = removecats(categorical(T.StudyID));
X   = T{:,C};

fprintf('=== TEST 2 (dimension-fair, 2-class) ===\n');
fprintf('COORDS={%s} (k=%d, null dim=%d) | %s | target=%s | chance=0.500 | seed %d\n\n', ...
    strjoin(C,','), k, k-1, modeLabel, cfg.TARGET, cfg.RNG_SEED);

% ---------------- folds ----------------
studies = categories(sid);
if isLOSO
    foldTe = arrayfun(@(s) (sid==studies{s}), 1:numel(studies), 'UniformOutput',false);
else
    cvp = cvpartition(removecats(g),'KFold',cfg.KFOLD);
    foldTe = arrayfun(@(f) test(cvp,f), 1:cvp.NumTestSets, 'UniformOutput',false);
end

% ---------------- per-fold geometry, train-only (shared by every target) ----
F = fit_fold_geometry(X, relief, g, sid, foldTe, C);
nF = numel(F);
wAll = cell2mat(arrayfun(@(f) f.what', F, 'UniformOutput',false)');
fprintf('fitted %d %s folds. mean w_hat = [%s]\n', nF, modeLabel, ...
    strjoin(compose('%+.3f', mean(wAll,1)),', '));
fprintf('w_hat stability across folds (SD): [%s]\n\n', ...
    strjoin(compose('%.3f', std(wAll,0,1)),', '));

% Random projections: drawn once per (fold, draw) and reused for every target
% and feature set, so no set is advantaged by a luckier draw.
P1 = cell(nF,cfg.N_RAND); Pk = cell(nF,cfg.N_RAND);
for f = 1:nF
    for r = 1:cfg.N_RAND
        P1{f,r} = orth(randn(k,1));
        Pk{f,r} = orth(randn(k,k-1));
    end
end

% ---------------- targets ----------------
switch lower(cfg.TARGET)
    case 'pairwise'
        [ii,jj] = find(triu(ones(numel(GRP)),1));
        tgt = arrayfun(@(a,b) struct('name',sprintf('%s vs %s',GRP{a},GRP{b}), ...
            'pos',{{GRP{a}}},'neg',{{GRP{b}}}), ii, jj);
    case 'onevsrest'
        tgt = arrayfun(@(a) struct('name',sprintf('%s vs rest',GRP{a}), ...
            'pos',{{GRP{a}}},'neg',{setdiff(GRP,GRP{a})}), (1:numel(GRP))');
    otherwise
        error('run_test2_dimfair: TARGET must be ''pairwise'' or ''onevsrest''.');
end
nT = numel(tgt);

SETS = {'full','null','randk1','readout','rand1','full1','null1'};
DIMS = [k, k-1, k-1, 1, 1, 1, 1];

% ---------------- decode ----------------
BA  = nan(nT, numel(SETS));
OOF = cell(nT, numel(SETS));
for t = 1:nT
    for s = 1:numel(SETS)
        [BA(t,s), OOF{t,s}] = decode_target(F, g, tgt(t), SETS{s}, P1, Pk);
    end
end

usable = ~isnan(BA(:,1));
if ~all(usable)
    fprintf('[note] %d of %d targets unscorable (a class never appears in both train and test):\n', ...
        sum(~usable), nT);
    fprintf('       %s\n', strjoin({tgt(~usable).name},'; '));
end

% ---------------- aggregate, bootstrap, permutation ----------------
agg = mean(BA(usable,:),1);

boot = nan(cfg.N_BOOT, numel(SETS));
us = categories(sid);
for b = 1:cfg.N_BOOT
    pickS = us(randi(numel(us), numel(us), 1));
    keepRow = false(numel(sid),1);
    for i = 1:numel(pickS), keepRow = keepRow | (sid==pickS{i}); end
    for s = 1:numel(SETS)
        v = nan(nT,1);
        for t = find(usable)'
            v(t) = ba_from_oof(OOF{t,s}, keepRow);
        end
        boot(b,s) = mean(v,'omitnan');
    end
end

% The random-projection sets are matched-dimension CONTROLS, not claims to be
% tested against chance, and each costs N_RAND re-decodes per permutation. They
% are skipped here (perm column stays NaN) so the floor costs ~5 sets, not ~205.
isRandSet = ismember(SETS, {'rand1','randk1'});
perm = nan(max(cfg.N_PERM,0), numel(SETS));
for r = 1:cfg.N_PERM
    gp = g(randperm(numel(g)));
    for s = find(~isRandSet)
        v = nan(nT,1);
        for t = find(usable)'
            v(t) = decode_target(F, gp, tgt(t), SETS{s}, P1, Pk);
        end
        perm(r,s) = mean(v,'omitnan');
    end
end

% ---------------- report ----------------
fprintf('%-9s %5s %8s %18s %9s\n','features','dims','bal.acc','95%% CI (studies)','perm p');
for s = 1:numel(SETS)
    if isRandSet(s)
        % averaged over draws, so there are no cached per-row predictions to
        % resample and no chance test to run -- point value only.
        fprintf('%-9s %5d %8.3f     %18s %9s\n', SETS{s}, DIMS(s), agg(s), ...
            '(mean of draws)', '-');
        continue
    end
    ci = prctile(boot(:,s),[2.5 97.5]);
    if cfg.N_PERM > 0
        pv = (1+sum(perm(:,s) >= agg(s)))/(cfg.N_PERM+1);
        pvs = sprintf('%9.4f', pv);
    else
        pvs = sprintf('%9s','-');
    end
    fprintf('%-9s %5d %8.3f     [%.3f, %.3f] %s\n', SETS{s}, DIMS(s), agg(s), ci(1), ci(2), pvs);
end
if cfg.N_PERM > 0
    fprintf('%-9s %5s %8.3f\n','permfloor','-',mean(perm(:,1)));
end

% Paired comparisons: identical folds/rows/geometry, so pair over targets.
fprintf('\n--- paired comparisons over %d %s targets (signed-rank) ---\n', ...
    sum(usable), cfg.TARGET);
CMP = {'null1','readout','same 1 dim: does the best discriminant survive deleting w?'
       'full1','null1',  'same 1 dim: what does deleting w cost the discriminant?'
       'full1','readout','same 1 dim: is the relief axis the best 1-D separator?'
       'readout','rand1','same 1 dim: is w special among random directions?'
       'null','randk1',  'same k-1 dims: is the null space special among subspaces?'
       'full','null',    'k vs k-1: cost of removing the readout axis entirely'};
cmpRows = cell(size(CMP,1),1);
for c = 1:size(CMP,1)
    ia = find(strcmp(SETS,CMP{c,1})); ib = find(strcmp(SETS,CMP{c,2}));
    d = BA(usable,ia) - BA(usable,ib);
    pv = signrank(d);
    fprintf('  %-8s - %-8s = %+.3f  (median %+.3f, p=%.4f)  %s\n', ...
        SETS{ia}, SETS{ib}, mean(d), median(d), pv, CMP{c,3});
    cmpRows{c} = {SETS{ia}, SETS{ib}, mean(d), median(d), pv};
end

tblT = array2table(BA,'VariableNames',SETS);
tblT = addvars(tblT, {tgt.name}', 'Before',1, 'NewVariableNames','Target');
cmpT = cell2table(vertcat(cmpRows{:}), ...
    'VariableNames',{'SetA','SetB','MeanDiff','MedianDiff','p_signrank'});

R = struct('BA',BA,'agg',agg,'sets',{SETS},'dims',DIMS,'targets',{{tgt.name}'}, ...
           'usable',usable,'boot',boot,'perm',perm,'w',wAll, ...
           'table',tblT,'cmp',cmpT,'mode',cfg.MODE,'target',cfg.TARGET,'cfg',cfg);
end

% ==================== helpers ====================
function [ba, oof] = decode_target(F, g, tg, setName, P1, Pk)
% Out-of-fold 2-class balanced accuracy for one target and one feature set.
    n = numel(g);
    yhat = false(n,1); scored = false(n,1);
    pos = ismember(string(g), string(tg.pos));
    neg = ismember(string(g), string(tg.neg));

    isRand = any(strcmp(setName,{'rand1','randk1'}));
    reps = ternary(isRand, size(P1,2), 1);
    accR = nan(reps,1);

    for rep = 1:reps
        yhat(:) = false; scored(:) = false;
        for f = 1:numel(F)
            tr = F(f).tr; te = F(f).te;
            trP = tr & pos; trN = tr & neg;
            if sum(trP) < 2 || sum(trN) < 2, continue; end
            teP = te & pos; teN = te & neg;
            if ~any(teP) && ~any(teN), continue; end

            % map global row indices into Ztr/Zte row order
            iTr = cumsum(tr); iTe = cumsum(te);
            selTr = iTr(trP | trN); ytr = trP(trP | trN);
            selTe = iTe(teP | teN);

            Ztr = F(f).Ztr(selTr,:); Zte = F(f).Zte(selTe,:);
            [Ptr, Pte] = project(Ztr, Zte, ytr, F(f), setName, P1{f,rep}, Pk{f,rep});
            pred = lda2(Ptr, ytr, Pte);

            idx = find(teP | teN);
            yhat(idx) = pred; scored(idx) = true;
        end
        accR(rep) = ba_from_parts(yhat, scored, pos, neg);
    end

    if isRand
        ba = mean(accR,'omitnan'); oof = struct('rand',true,'acc',ba);
    else
        ba = accR(1);
        oof = struct('rand',false,'yhat',yhat,'scored',scored,'pos',pos,'neg',neg);
    end
end

function [Ptr, Pte] = project(Ztr, Zte, ytr, Fs, setName, p1, pk)
% Feature construction. full1/null1 need a train-only discriminant direction,
% so they are built from the training rows of THIS fold and this target.
    switch setName
        case 'full',    Ptr = Ztr;         Pte = Zte;
        case 'null',    Ptr = Ztr*Fs.Nb;   Pte = Zte*Fs.Nb;
        case 'randk1',  Ptr = Ztr*pk;      Pte = Zte*pk;
        case 'readout', Ptr = Ztr*Fs.what; Pte = Zte*Fs.what;
        case 'rand1',   Ptr = Ztr*p1;      Pte = Zte*p1;
        case {'full1','null1'}
            u = lda_dir(Ztr, ytr);
            if strcmp(setName,'null1')
                u = Fs.Nb*(Fs.Nb'*u);          % delete the on-readout part
                nu = norm(u);
                if nu < 1e-12
                    Ptr = zeros(size(Ztr,1),1); Pte = zeros(size(Zte,1),1); return
                end
                u = u/nu;
            end
            Ptr = Ztr*u; Pte = Zte*u;
    end
end

function u = lda_dir(Z, y)
% Fisher direction from training rows only: Sw^-1 (m1 - m0), ridge-stabilized.
    m1 = mean(Z(y,:),1); m0 = mean(Z(~y,:),1);
    Rz = [Z(y,:)-m1; Z(~y,:)-m0];
    Sw = cov(Rz) + 1e-6*eye(size(Z,2));
    u = Sw\(m1-m0)';
    nu = norm(u); if nu > 0, u = u/nu; end
end

function pred = lda2(Ftr, ytr, Fte)
% Two-class linear discriminant with UNIFORM priors (threshold at the midpoint
% of the projected class means, so the large 'rest' class cannot swamp the
% target class in the one-vs-rest runs).
    m1 = mean(Ftr(ytr,:),1); m0 = mean(Ftr(~ytr,:),1);
    Rz = [Ftr(ytr,:)-m1; Ftr(~ytr,:)-m0];
    Sw = cov(Rz) + 1e-6*eye(size(Ftr,2));
    wv = Sw\(m1-m0)';
    thr = 0.5*(m0+m1)*wv;
    pred = (Fte*wv) > thr;
end

function ba = ba_from_parts(yhat, scored, pos, neg)
    mp = scored & pos; mn = scored & neg;
    if ~any(mp) || ~any(mn), ba = NaN; return, end
    ba = 0.5*(mean(yhat(mp)) + mean(~yhat(mn)));
end

function ba = ba_from_oof(oof, keepRow)
% Randoms are averaged over draws inside decode_target, so there are no cached
% per-row predictions to resample -- their bootstrap column is the point value.
    if oof.rand, ba = oof.acc; return, end
    ba = ba_from_parts(oof.yhat, oof.scored & keepRow, oof.pos, oof.neg);
end

function out = ternary(c,a,b), if c, out=a; else, out=b; end, end
