function R = run_decode_pairwise(varargin)
% RUN_DECODE_PAIRWISE  Basic decode of intervention, PAIRWISE instead of 8-way.
%
% The section-1 basic decode asks one 8-way question, which forces every
% intervention through a single 8-class decision rule and makes per-group
% recall depend on how the other seven classes are arranged. This asks the
% same question one PAIR at a time: for each of the 28 intervention pairs,
% train a 2-class LDA and score balanced accuracy (chance 0.5). Each
% intervention's bar is then the mean over the 7 pairs it takes part in, and
% the faded dots are those 7 pairs.
%
% Unlike run_test2/run_test2_dimfair there is NO geometry here -- no whitening,
% no readout axis, no null-space split. Raw coordinates, standardized per fold.
% (LDA is affine-invariant, so for a 2-class problem whitening would not change
% the answer anyway; leaving it out keeps this the "basic" decode.)
%
% WHAT THE NUMBERS MEAN
%   bar (per intervention)  mean balanced accuracy over its 7 pairs
%   bar (Overall)           mean balanced accuracy over all 28 pairs
%   dots                    the individual pair accuracies behind each bar
%   dashed floor            permutation floor for that same quantity
%   error bar               bootstrap-over-studies standard error
%   chance                  0.5, because every decode is 2-class
%
% PERMUTATION SCHEME -- see also the note in run_decode_study. Because study ==
% intervention, labels are permuted BETWEEN ARMS by default ('PERM','arm'), so
% every subject in a study-arm keeps one shared label and the blocking of the
% real design survives into the null. Permuting labels across SUBJECTS
% manufactures studies with mixed interventions, which the design cannot
% produce, and gives a floor that is too low. 'both' reports the pair.
%
% Note the floor is NOT 0.5 in general: with study == intervention, an
% arm-level relabelling still leaves whole arms internally consistent, so a
% decoder can pick up arm-level structure under the null. Read each bar against
% its own dashed line, never against 0.5.
%
% Usage
%   R = run_decode_pairwise('COORDS',C5);
%   R = run_decode_pairwise('COORDS',C5,'PERM','both','N_PERM',500);
%
% Returns a struct deliberately field-compatible with run_decode_study, so
% plotDecodeByGroup renders it unchanged:
%   GRP, AccMean, AccSE, AccCI, OverallMean, OverallSE, OverallCI,
%   studyByGroup (here: the 7 pair values per intervention -> the dots),
%   studyOverall (here: all 28 pair values), Chance (0.5),
%   PermScheme, PermFloorGrp, PermFloor, pGrpPerm, pOverallPerm
%   pGrpUsed / pOverallUsed / pSource
%                the p-values the figure actually shows, plus what produced
%                them. LOOK HERE FIRST for p-values.
%   pGrp/pOverall
%                ALL NaN, on purpose. In run_decode_study those fields are the
%                one-sided t-test over per-study values; the pairwise statistic
%                has no t-test version, so they are left empty rather than
%                filled with a different test's numbers. Use pGrpUsed (or
%                pGrpPerm) instead.
% plus the pair-level detail:
%   PairNames  28x1 'A vs B'
%   PairBA     28x1 balanced accuracy
%   PairFloor  28x1 permutation floor per pair
%   PairP      28x1 permutation p per pair
%   PairTable  table of the above, for writetable
%
% See also RUN_DECODE_STUDY, PLOTDECODEBYGROUP, RUN_TEST2_DIMFAIR.

p = inputParser;
addParameter(p,'MAT','datamat.mat');
% 'TBL' lets a caller hand in a table it has already built (e.g. one with extra
% derived columns) instead of a path, so no temporary .mat has to be written
% just to pass data between functions. When given, MAT is ignored.
addParameter(p,'TBL',[],@(x)isempty(x)||istable(x));
addParameter(p,'MODE','loso');
addParameter(p,'KFOLD',5);
addParameter(p,'COORDS',{});
addParameter(p,'N_PERM',500);
addParameter(p,'PERM','arm');
addParameter(p,'N_BOOT',1000);
% 'BOOT': how a resampled study set enters balanced accuracy.
%   'collapse' (historical) -- a study drawn more than once counts ONCE: each
%              draw is an equally weighted subset of the ~63% of studies drawn,
%              not a true bootstrap, so the SE comes out too narrow.
%   'weighted' -- each subject is weighted by how many times its study was
%              drawn: the standard nonparametric bootstrap.
% Both consume the RNG identically, so permutations are unaffected.
addParameter(p,'BOOT','collapse',@(x)any(strcmpi(x,{'collapse','weighted'})));
addParameter(p,'RNG_SEED',7);
parse(p,varargin{:}); cfg = p.Results;
% rng(seed,'twister'), not rng(seed): parallel workers default to a different
% generator, so a bare rng(seed) gave DIFFERENT draws in parfor than in a
% serial session with the same seed. 'twister' is the ordinary session
% default, so serial results are unchanged.
rng(cfg.RNG_SEED,'twister');
assert(any(strcmpi(cfg.PERM,{'arm','subject','both'})), ...
    'run_decode_pairwise: PERM must be ''arm'', ''subject'' or ''both''.');
isLOSO = strcmpi(cfg.MODE,'loso');

GRP = nps_group_names(); nG = numel(GRP);
if ~isempty(cfg.TBL), T = cfg.TBL; else, S = load(cfg.MAT); T = S.tbl2; end
if isempty(cfg.COORDS), cfg.COORDS = ica_kept_coords(T); end
C = cfg.COORDS;

D = T{:,GRP}; [~,gi] = max(D,[],2);
g   = categorical(gi,1:nG,GRP);
ytrue = string(g);
sid = removecats(categorical(T.StudyID));
X   = T{:,C};
N   = height(T);

fprintf('=== DECODE PAIRWISE | MODE=%s | COORDS={%s} | chance=0.500 ===\n', ...
    upper(cfg.MODE), strjoin(C,','));

% ---------------- folds ----------------
studies = categories(sid);
if isLOSO
    foldTe = arrayfun(@(s) (sid==studies{s}), 1:numel(studies), 'UniformOutput',false);
else
    cvp = cvpartition(removecats(g),'KFold',cfg.KFOLD);
    foldTe = arrayfun(@(f) test(cvp,f), 1:cvp.NumTestSets, 'UniformOutput',false);
end

% Standardization depends only on X and the fold mask, never on labels, so it
% is computed once and reused by every pair and every permutation.
F = struct('tr',{},'te',{},'Xtr',{},'Xte',{});
for f = 1:numel(foldTe)
    te = foldTe{f}(:); tr = ~te;
    mu = mean(X(tr,:),1); sg = std(X(tr,:),0,1); sg(sg==0) = 1;
    F(end+1) = struct('tr',tr,'te',te, ...
        'Xtr',(X(tr,:)-mu)./sg, 'Xte',(X(te,:)-mu)./sg);   %#ok<AGROW>
end

[ia,ib] = find(triu(ones(nG),1));
nP = numel(ia);
pairNames = arrayfun(@(a,b) sprintf('%s vs %s',GRP{a},GRP{b}), ia, ib, ...
    'UniformOutput',false);

% ---------------- observed ----------------
[PairBA, OOF] = all_pairs(F, g, GRP, ia, ib);
[OverallMean, AccMean] = aggregate(PairBA, ia, ib, nG);

% ---------------- bootstrap over studies ----------------
bootG = nan(cfg.N_BOOT, nG); bootO = nan(cfg.N_BOOT,1);
us = categories(sid);
for b = 1:cfg.N_BOOT
    pick = us(randi(numel(us), numel(us), 1));
    keepRow = false(N,1); cnt = zeros(N,1);
    for i = 1:numel(pick)
        m = (sid==pick{i}); keepRow = keepRow | m; cnt(m) = cnt(m) + 1;
    end
    pb = nan(nP,1);
    if strcmpi(cfg.BOOT,'weighted')
        for q = 1:nP, pb(q) = ba_weighted(OOF(q).yhat, OOF(q).scored, ...
                                          OOF(q).pos, OOF(q).neg, cnt); end
    else
        for q = 1:nP, pb(q) = ba_from_parts(OOF(q).yhat, OOF(q).scored & keepRow, ...
                                            OOF(q).pos, OOF(q).neg); end
    end
    [bootO(b), bg] = aggregate(pb, ia, ib, nG);
    bootG(b,:) = bg(:)';
end
AccSE = std(bootG,0,1,'omitnan')';
AccCI = 1.96*AccSE;
OverallSE = std(bootO,'omitnan'); OverallCI = 1.96*OverallSE;

% ---------------- permutation floor ----------------
armKey = strcat(string(sid),'__',ytrue);
[~,~,armIdx] = unique(armKey);
armLab = strings(max(armIdx),1);
for a = 1:max(armIdx), armLab(a) = ytrue(find(armIdx==a,1)); end

if strcmpi(cfg.PERM,'both'), schemeList = {'arm','subject'}; else, schemeList = {lower(cfg.PERM)}; end
permOut = struct('scheme',{},'floorGrp',{},'floor',{},'pGrp',{},'pOverall',{}, ...
                 'floorPair',{},'pPair',{},'nullO',{},'nullG',{},'permSig',{});
for q = 1:numel(schemeList)
    if cfg.N_PERM <= 0, break; end
    sch = schemeList{q};
    fprintf('  permutation floor (%s-level labels, %d reps)...\n', sch, cfg.N_PERM);
    nullG = nan(cfg.N_PERM,nG); nullO = nan(cfg.N_PERM,1); nullP = nan(cfg.N_PERM,nP);
    permSig = nan(cfg.N_PERM,1);
    for r = 1:cfg.N_PERM
        switch sch
            case 'arm'
                lp = armLab(randperm(numel(armLab)));
                gp = categorical(lp(armIdx), GRP, GRP);
            case 'subject'
                gp = g(randperm(N));
        end
        % Cheap deterministic fingerprint of THIS shuffle. Two runs meant to be
        % paired must produce identical signatures; if they do not, their RNG
        % streams diverged (different N_BOOT, N_PERM, seed or row set) and any
        % paired difference test over their nulls is invalid. Checked, not
        % assumed -- the divergence is otherwise completely silent.
        permSig(r) = mod(sum(double(gp(:))' .* (1:N)), 2^31);
        pb = all_pairs(F, gp, GRP, ia, ib);
        nullP(r,:) = pb(:)';
        [nullO(r), ng] = aggregate(pb, ia, ib, nG);
        nullG(r,:) = ng(:)';
    end
    e = numel(permOut)+1;
    permOut(e).scheme   = sch;
    permOut(e).floorGrp = mean(nullG,1,'omitnan')';
    permOut(e).floor    = mean(nullO,'omitnan');
    permOut(e).floorPair= mean(nullP,1,'omitnan')';
    permOut(e).pOverall = (1+sum(nullO >= OverallMean))/(cfg.N_PERM+1);
    pg = nan(nG,1);
    for i = 1:nG
        v = nullG(~isnan(nullG(:,i)),i);
        if ~isempty(v) && ~isnan(AccMean(i))
            pg(i) = (1+sum(v >= AccMean(i)))/(numel(v)+1);
        end
    end
    permOut(e).pGrp = pg;
    pp = nan(nP,1);
    for q2 = 1:nP
        v = nullP(~isnan(nullP(:,q2)),q2);
        if ~isempty(v) && ~isnan(PairBA(q2))
            pp(q2) = (1+sum(v >= PairBA(q2)))/(numel(v)+1);
        end
    end
    permOut(e).pPair = pp;
    % Keep the whole null distribution, not just its mean. Two runs that share
    % RNG_SEED, row set, arm structure, N_BOOT and N_PERM draw the SAME shuffle
    % on replicate r, so their nullO vectors are paired element by element. That
    % is what lets a caller test a DIFFERENCE between two runs (e.g. full vs
    % null-space decoding of one basis) instead of eyeballing two marginal
    % p-values, which is the difference-between-significances fallacy.
    permOut(e).nullO = nullO;
    permOut(e).nullG = nullG;
    permOut(e).permSig = permSig;
end

% ---------------- pack (plotDecodeByGroup-compatible) ----------------
R = struct();
R.GRP = GRP;
R.AccMean = AccMean; R.AccSE = AccSE; R.AccCI = AccCI;
R.OverallMean = OverallMean; R.OverallSE = OverallSE; R.OverallCI = OverallCI;
% The bootstrap DRAWS, not just their SD. Two runs that share RNG_SEED, rows
% and N_BOOT resample the same studies on draw b (the bootstrap runs before the
% permutations), so a caller can form the SE of a DIFFERENCE between runs as
% std(BootOverall_A - BootOverall_B) -- a paired SE -- rather than combining two
% marginal SEs as if the runs were independent.
R.BootOverall = bootO; R.BootGrp = bootG;
% dots: the pair accuracies behind each bar (plotDecodeByGroup calls these
% studyByGroup/studyOverall because in run_decode_study they are per-study)
R.studyByGroup = arrayfun(@(i) PairBA((ia==i)|(ib==i)), 1:nG, 'UniformOutput',false);
R.studyOverall = PairBA;
R.studyByGrpN  = arrayfun(@(i) sum((ia==i)|(ib==i)), 1:nG, 'UniformOutput',false);
R.studyOverallN = nP;
R.Chance = 0.5;
R.pGrp = nan(nG,1); R.pOverall = NaN;   % no t-test version of this statistic
R.PermScheme = ''; R.PermFloorGrp = nan(nG,1); R.PermFloor = NaN;
R.pGrpPerm = nan(nG,1); R.pOverallPerm = NaN;
R.PairNames = pairNames; R.PairBA = PairBA;
R.PairI = ia; R.PairJ = ib;     % group indices per pair, for the 8x8 matrix
R.PairFloor = nan(nP,1); R.PairP = nan(nP,1);
R.PermNullOverall = []; R.PermNullGrp = []; R.PermSig = [];
if ~isempty(permOut)
    R.PermScheme   = permOut(1).scheme;
    R.PermFloorGrp = permOut(1).floorGrp;
    R.PermFloor    = permOut(1).floor;
    R.pGrpPerm     = permOut(1).pGrp;
    R.pOverallPerm = permOut(1).pOverall;
    R.PairFloor    = permOut(1).floorPair;
    R.PairP        = permOut(1).pPair;
    R.PermNullOverall = permOut(1).nullO;   % N_PERM x 1, paired across runs
    R.PermNullGrp     = permOut(1).nullG;   % N_PERM x nG
    R.PermSig         = permOut(1).permSig; % shuffle fingerprints, for pairing
    if numel(permOut) > 1
        R.Perm2Scheme = permOut(2).scheme;
        R.Perm2FloorGrp = permOut(2).floorGrp; R.Perm2Floor = permOut(2).floor;
        R.Perm2pGrp = permOut(2).pGrp; R.Perm2pOverall = permOut(2).pOverall;
    end
end
% ONE PREDICTABLE PLACE FOR "the p-value the figure shows", whatever its
% source. pGrp/pOverall above stay NaN because in run_decode_study those name
% the one-sided t-test over per-study values, and this statistic has no t-test
% version -- filling them would misreport which test ran. Rather than leave a
% field that is always NaN and make the caller guess, pGrpUsed/pOverallUsed
% carry the live p-values and pSource says where they came from.
if ~isempty(permOut)
    R.pSource      = sprintf('permutation (%s-level labels, %d reps)', ...
                             R.PermScheme, cfg.N_PERM);
    R.pGrpUsed     = R.pGrpPerm;
    R.pOverallUsed = R.pOverallPerm;
else
    R.pSource      = 'none (N_PERM=0: no test was run)';
    R.pGrpUsed     = nan(nG,1);
    R.pOverallUsed = NaN;
end

R.PairTable = table(pairNames, PairBA, R.PairFloor, R.PairP, ...
    'VariableNames',{'Pair','BalAcc','PermFloor','p_perm'});
R.MODE = cfg.MODE; R.COORDS = C; R.cfg = cfg;

% ---------------- report ----------------
fprintf('\n%-14s %8s %8s %8s %8s %6s\n','intervention','meanBA','bootSE','permFlr','p_perm','nPairs');
for i = 1:nG
    fprintf('%-14s %8.3f %8.3f %8.3f %8.4f %6d\n', GRP{i}, AccMean(i), AccSE(i), ...
        R.PermFloorGrp(i), R.pGrpPerm(i), sum((ia==i)|(ib==i)));
end
fprintf('%-14s %8.3f %8.3f %8.3f %8.4f %6d\n','OVERALL', OverallMean, OverallSE, ...
    R.PermFloor, R.pOverallPerm, nP);
if ~isempty(R.PermScheme)
    fprintf('p-values: R.pGrpUsed / R.pOverallUsed (= R.pGrpPerm); per pair R.PairP.\n');
    fprintf('          R.pGrp is NaN by design -- no t-test version of this statistic.\n');
    fprintf('permutation scheme = %s-level labels', R.PermScheme);
    if numel(permOut) > 1
        fprintf(' | subject-level overall floor %.3f, p=%.4f (more liberal)', ...
            permOut(2).floor, permOut(2).pOverall);
    end
    fprintf('\n');
end
[~,ordP] = sort(PairBA,'descend');
fprintf('\ntop pairs:\n');
for q = 1:min(5,nP)
    j = ordP(q);
    fprintf('  %-34s %.3f (floor %.3f, p=%.4f)\n', pairNames{j}, PairBA(j), ...
        R.PairFloor(j), R.PairP(j));
end
end

% ==================== helpers ====================
function [PairBA, OOF] = all_pairs(F, g, GRP, ia, ib)
    nP = numel(ia);
    PairBA = nan(nP,1);
    keepOOF = nargout > 1;
    if keepOOF
        OOF = repmat(struct('yhat',[],'scored',[],'pos',[],'neg',[]), nP, 1);
    end
    ys = string(g);
    for q = 1:nP
        pos = (ys==GRP{ia(q)}); neg = (ys==GRP{ib(q)});
        [PairBA(q), yh, sc] = decode_pair(F, pos, neg);
        if keepOOF
            OOF(q) = struct('yhat',yh,'scored',sc,'pos',pos,'neg',neg);
        end
    end
end

function [ba, yhat, scored] = decode_pair(F, pos, neg)
    n = numel(pos);
    yhat = false(n,1); scored = false(n,1);
    for f = 1:numel(F)
        tr = F(f).tr; te = F(f).te;
        trP = tr & pos; trN = tr & neg;
        if sum(trP) < 2 || sum(trN) < 2, continue; end
        teP = te & pos; teN = te & neg;
        if ~any(teP) && ~any(teN), continue; end
        iTr = cumsum(tr); iTe = cumsum(te);
        selTr = iTr(trP | trN); ytr = trP(trP | trN);
        selTe = iTe(teP | teN);
        pred = lda2(F(f).Xtr(selTr,:), ytr, F(f).Xte(selTe,:));
        idx = find(teP | teN);
        yhat(idx) = pred; scored(idx) = true;
    end
    ba = ba_from_parts(yhat, scored, pos, neg);
end

function pred = lda2(Ftr, ytr, Fte)
% Two-class LDA with UNIFORM priors: pooled within-class covariance, threshold
% at the midpoint of the projected class means (so the larger class cannot
% swallow the smaller one). Equivalent to fitcdiscr pseudoLinear + uniform
% prior, but fast enough to sit inside a permutation loop.
    m1 = mean(Ftr(ytr,:),1); m0 = mean(Ftr(~ytr,:),1);
    Sw = cov([Ftr(ytr,:)-m1; Ftr(~ytr,:)-m0]) + 1e-6*eye(size(Ftr,2));
    wv = Sw\(m1-m0)';
    pred = (Fte*wv) > 0.5*(m0+m1)*wv;
end

function ba = ba_weighted(yhat, scored, pos, neg, w)
% Balanced accuracy with each subject weighted by its study's bootstrap count.
    mp = scored & pos & w > 0; mn = scored & neg & w > 0;
    if ~any(mp) || ~any(mn), ba = NaN; return, end
    ba = 0.5*( sum(w(mp).*yhat(mp))/sum(w(mp)) + sum(w(mn).*~yhat(mn))/sum(w(mn)) );
end

function ba = ba_from_parts(yhat, scored, pos, neg)
    mp = scored & pos; mn = scored & neg;
    if ~any(mp) || ~any(mn), ba = NaN; return, end
    ba = 0.5*(mean(yhat(mp)) + mean(~yhat(mn)));
end

function [overall, perGrp] = aggregate(PairBA, ia, ib, nG)
% Each intervention's value is the mean over the pairs it takes part in.
    overall = mean(PairBA,'omitnan');
    perGrp = nan(nG,1);
    for i = 1:nG
        v = PairBA((ia==i)|(ib==i));
        perGrp(i) = mean(v,'omitnan');
    end
end
