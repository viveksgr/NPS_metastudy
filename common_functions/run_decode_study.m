function R = run_decode_study(varargin)
% RUN_DECODE_STUDY  Basic (non-stratified) LDA decode of intervention group.
%
% The plain counterpart to run_test0_bygroup: instead of relief-banding and
% pooling per-class recall across bands, this trains ONE decoder over the whole
% sample and reports out-of-fold predictions, overall accuracy, per-group
% recall, and the per-subject correct/incorrect outcomes used for dot overlays.
%
% MODE:
%   'loso' - leave-one-study-out (honest). Study is the unit of confounding
%            (study == intervention for most arms), so it must be the fold
%            boundary. Every group currently spans at least 3 studies, so all
%            8 classes are present in training in all 37 folds and nothing is
%            unscorable. (Older, smaller snapshots of this dataset DID have
%            single-study interventions, whose class was absent from every
%            training fold and whose subjects therefore scored NaN. That is no
%            longer the case -- if you re-add a single-study arm it will be,
%            and the `scored` mask is what tracks it.)
%   'cv'   - stratified k-fold CV (the optimistic ceiling; ignores study).
%
% Uniform priors by default: with empirical priors LDA just predicts the
% biggest class (Placebo, N~611) and per-group recall becomes a readout of
% class size. Pass 'PRIOR','empirical' to override.
%
% ---------------------------------------------------------------------------
% THREE WAYS THE "IS IT ABOVE CHANCE?" QUESTION IS ANSWERED HERE
%
% 1. ANALYTIC CHANCE + t-TEST OVER STUDIES  (pGrp, pOverall)
%    The original test: collapse to one recall value per study, then one-sided
%    one-sample t-test against 1/nG. Cheap, but it assumes the analytic floor
%    is where the pipeline actually sits, and it runs on 3 bounded proportions
%    for four of the eight groups (df=2). Retained for continuity.
%
% 2. PERMUTATION FLOOR  (PermFloor*, pGrpPerm, pOverallPerm)   <- preferred
%    Re-run the ENTIRE decode with intervention labels shuffled, and take the
%    null distribution of the same study-level statistic. No normality
%    assumption, and it measures where this pipeline really sits rather than
%    where theory says it should.
%
%    WHAT GETS SHUFFLED MATTERS, and this is the whole reason there are two
%    schemes. 'PERM' selects:
%
%      'arm'      (default) permute the intervention label across ARMS, so all
%                 subjects in a study-arm keep a single shared label. This
%                 preserves the blocking of the real design: in the data, an
%                 arm's subjects ALWAYS share an intervention. The null asks
%                 "does it matter WHICH intervention this arm was?" -- which is
%                 the question, given study == intervention.
%      'subject'  permute labels across individual subjects. This manufactures
%                 studies with mixed intervention labels, a configuration the
%                 real design cannot produce, and so destroys the study-group
%                 blocking that the decoder is partly exploiting. Provided for
%                 comparison with run_test2 / run_test0_decode, which use this
%                 scheme, NOT as the headline.
%
%    DO NOT call arm-level "the conservative one" -- it is the DESIGN-RESPECTING
%    null, not reliably the higher floor. Here (8-way) arm 0.118 > subject 0.092,
%    so arm-level is stricter; in run_decode_pairwise it goes the other way
%    (arm 0.477 < subject 0.500). Prefer it because it matches how labels are
%    actually assigned, not because it is harsher.
%      'both'     compute both and report them side by side.
%
%    Arm-level permutation keeps the number of arms per group fixed. It can
%    give one study two arms with the same label; harmless for the decoder.
%
% 3. MIXED-EFFECTS LOGISTIC REGRESSION  (glmm*)
%    correct ~ 1 + (1|StudyID), binomial, on the SUBJECT-level binary outcome,
%    intercept tested against logit(1/nG). Uses all N subjects instead of nS
%    collapsed study means, models a binary outcome as binomial rather than
%    pretending study proportions are Gaussian, and still credits study as the
%    clustering unit. This is the right effect-size estimate; the permutation
%    test is the right p-value. They answer slightly different questions and
%    are meant to be read together.
%
%    NOTE ON "WITHIN SUBJECT": a subject random effect is NOT available here.
%    tbl2 carries no subject ID, and outside the multi-arm studies each subject
%    appears in exactly one row anyway, so (1|subject) would be unidentifiable.
%    Study/arm is the deepest cluster this table supports.
% ---------------------------------------------------------------------------
%
% Usage:
%   R = run_decode_study('COORDS',C5,'MODE','loso');
%   R = run_decode_study('COORDS',C5,'N_PERM',0,'GLMM',false);   % fast pass
%   R = run_decode_study('COORDS',C5,'PERM','both');
%
% The plotted quantities are STUDY-level (each study is one independent unit,
% since subjects within a study share a scanner/intervention): the bar is the
% mean across studies, the error bar its SEM, and each dot is one study. The
% pooled subject-level accuracy is retained separately for reference.
%
% Returns struct R with:
%   GRP           1xnG intervention names
%   AccMean       nGx1 per-group mean-across-studies recall (bar height)
%   AccSE         nGx1 SEM across studies (NaN if <2 studies)
%   AccCI         nGx1 95% CI half-width across studies (t-based; NaN if <2)
%   pGrp          nGx1 one-sided t-test p (study-mean > analytic chance)
%   OverallMean   scalar mean-across-studies overall accuracy (grey bar height)
%   OverallSE/CI  scalar SEM / 95% CI half-width across studies
%   pOverall      scalar one-sided t-test p
%   PermScheme    'arm' | 'subject' | 'both' | '' (none)
%   PermGrp       nPerm x nG null study-mean recalls   (primary scheme)
%   PermOverall   nPerm x 1  null study-mean accuracy  (primary scheme)
%   PermFloorGrp  nGx1 mean of the null per group   <- the line to draw
%   PermFloor     scalar mean of the null overall
%   pGrpPerm      nGx1 permutation p per group
%   pOverallPerm  scalar permutation p overall
%   pGrpUsed / pOverallUsed / pSource
%                 THE P-VALUES THE FIGURE SHOWS, plus what produced them --
%                 the permutation p when a floor was computed, the t-test p
%                 otherwise. Look here first rather than guessing between
%                 pGrp and pGrpPerm. (run_decode_pairwise uses the same three
%                 field names, where pGrp is NaN because that statistic has no
%                 t-test version.)
%   Perm2*        the same fields for the secondary scheme when PERM='both'
%   glmmOverall   struct: est/se/p/acc for the overall GLMM (logit scale + acc)
%   glmmGrp       nGx1 struct array, same per group
%   studyOverall  vector of per-study overall accuracies (Overall-bar dots)
%   studyByGroup  1xnG cell, per-study recall values for each group (dots)
%   studyByGrpN   1xnG cell, matching per-study scored N
%   Acc           nGx1 POOLED per-group recall (subject-level, reference)
%   Nrec          nGx1 number of scored subjects per group
%   OverallAcc    scalar POOLED raw accuracy over all scored subjects
%   BalancedAcc   scalar mean of pooled per-group recall (omitting NaN)
%   Chance        scalar 1/nClasses (uniform-prior analytic chance)
%   yhat,ytrue    Nx1 string per-subject predicted / true label
%   scored        Nx1 logical (subject contributed to accuracy)
%   grpIdx        Nx1 group index (1..nG) for each subject
%   MODE, COORDS, PRIOR   echoed config
%
% See also PLOTDECODEBYGROUP, RUN_TEST0_DECODE, RUN_TEST2_DIMFAIR.

p = inputParser;
addParameter(p,'MAT','datamat.mat');
% 'TBL' lets a caller hand in a table it has already built (e.g. one with extra
% derived columns) instead of a path, so no temporary .mat has to be written
% just to pass data between functions. When given, MAT is ignored.
addParameter(p,'TBL',[],@(x)isempty(x)||istable(x));
addParameter(p,'MODE','loso');
addParameter(p,'COORDS',{'C1','C2','C3'});
addParameter(p,'KFOLD',5);
addParameter(p,'PRIOR','uniform');
addParameter(p,'N_PERM',500);
addParameter(p,'PERM','arm');
addParameter(p,'GLMM',true,@islogical);
addParameter(p,'RNG_SEED',7);
parse(p,varargin{:});
cfg = p.Results;
% rng(seed,'twister'), not rng(seed): parallel workers default to a different
% generator, so a bare rng(seed) gave DIFFERENT draws in parfor than in a
% serial session with the same seed. 'twister' is the ordinary session
% default, so serial results are unchanged.
rng(cfg.RNG_SEED,'twister');
assert(any(strcmpi(cfg.PERM,{'arm','subject','both'})), ...
    'run_decode_study: PERM must be ''arm'', ''subject'' or ''both''.');

GRP = nps_group_names();
nG = numel(GRP);

if ~isempty(cfg.TBL), T = cfg.TBL; else, S = load(cfg.MAT); T = S.tbl2; end
D = T{:,GRP}; [~,gi] = max(D,[],2);
g   = categorical(gi,1:nG,GRP);
sid = removecats(categorical(T.StudyID));   % numeric w/ gaps -> ID semantics
X   = T{:,cfg.COORDS};
N   = height(T);
isLOSO = strcmpi(cfg.MODE,'loso');
chance = 1/nG;

fprintf('=== DECODE STUDY | MODE=%s | COORDS={%s} | prior=%s ===\n', ...
    upper(cfg.MODE), strjoin(cfg.COORDS,','), cfg.PRIOR);

% ---------- folds, fixed once so real and permuted passes share them ----------
studies = categories(sid);
if isLOSO
    foldTe = arrayfun(@(s) (sid==studies{s}), 1:numel(studies), 'UniformOutput',false);
else
    cvp = cvpartition(removecats(g),'KFold',cfg.KFOLD);
    foldTe = arrayfun(@(f) test(cvp,f), 1:cvp.NumTestSets, 'UniformOutput',false);
end

% ---------- observed pass ----------
[yhat, scored] = decode_pass(X, g, foldTe, cfg.PRIOR);
ytrue   = string(g);
correct = scored & (yhat==ytrue);

% pooled (subject-level) reference numbers
Acc = nan(nG,1); Nrec = zeros(nG,1);
for i = 1:nG
    mi = scored & (ytrue==GRP{i});
    Nrec(i) = sum(mi);
    if Nrec(i) > 0, Acc(i) = mean(correct(mi)); end
end
OverallAcc  = mean(correct(scored));
BalancedAcc = mean(Acc,'omitnan');

% study-level statistic (also the permutation statistic)
[OverallMean, AccMean, studyOverall, studyByGroup, studyOverallN, studyByGrpN] = ...
    study_stats(correct, scored, ytrue, sid, studies, GRP);

AccSE = nan(nG,1); AccCI = nan(nG,1); pGrp = nan(nG,1);
for i = 1:nG
    vals = studyByGroup{i};
    if numel(vals) >= 2
        se = std(vals)/sqrt(numel(vals));
        AccSE(i) = se;
        AccCI(i) = tinv(0.975,numel(vals)-1)*se;
        [~,pGrp(i)] = ttest(vals,chance,'Tail','right');
    end
end
OverallSE = NaN; OverallCI = NaN; pOverall = NaN;
if numel(studyOverall) >= 2
    OverallSE = std(studyOverall)/sqrt(numel(studyOverall));
    OverallCI = tinv(0.975,numel(studyOverall)-1)*OverallSE;
    [~,pOverall] = ttest(studyOverall,chance,'Tail','right');
end

% ---------- permutation floor ----------
% Arms are the real blocking unit: every subject in a study-arm shares one
% intervention, so the arm-level scheme permutes labels BETWEEN arms and leaves
% each arm's subjects together.
armKey = strcat(string(sid),'__',ytrue);
[~,~,armIdx] = unique(armKey);
armLab = strings(max(armIdx),1);
for a = 1:max(armIdx), armLab(a) = ytrue(find(armIdx==a,1)); end

schemes = lower(cfg.PERM);
if strcmp(schemes,'both'), schemeList = {'arm','subject'}; else, schemeList = {schemes}; end
permOut = struct('scheme',{},'grp',{},'overall',{},'floorGrp',{},'floor',{}, ...
                 'pGrp',{},'pOverall',{},'permSig',{});
for q = 1:numel(schemeList)
    sch = schemeList{q};
    if cfg.N_PERM <= 0, break; end
    fprintf('  permutation floor (%s-level labels, %d reps)...\n', sch, cfg.N_PERM);
    pG = nan(cfg.N_PERM, nG); pO = nan(cfg.N_PERM,1);
    permSig = nan(cfg.N_PERM,1);
    for r = 1:cfg.N_PERM
        switch sch
            case 'arm'
                lp = armLab(randperm(numel(armLab)));
                gp = categorical(lp(armIdx), GRP, GRP);
            case 'subject'
                gp = g(randperm(N));
        end
        % Deterministic fingerprint of THIS shuffle, so two runs meant to be
        % compared as a pair (e.g. a basis before vs after removing its relief
        % axis) can VERIFY they drew the same labels rather than assume it.
        % Divergent RNG streams are otherwise completely silent. See
        % run_basis_nullspace.
        permSig(r) = mod(sum(double(gp(:))' .* (1:N)), 2^31);
        [yh, sc] = decode_pass(X, gp, foldTe, cfg.PRIOR);
        yt = string(gp); cor = sc & (yh==yt);
        [oM, aM] = study_stats(cor, sc, yt, sid, studies, GRP);
        pO(r) = oM; pG(r,:) = aM(:)';
    end
    e = numel(permOut)+1;
    permOut(e).scheme  = sch;
    permOut(e).grp     = pG;
    permOut(e).overall = pO;
    permOut(e).floorGrp = mean(pG,1,'omitnan')';
    permOut(e).floor    = mean(pO,'omitnan');
    permOut(e).pOverall = (1+sum(pO >= OverallMean))/(cfg.N_PERM+1);
    pgp = nan(nG,1);
    for i = 1:nG
        if ~isnan(AccMean(i))
            v = pG(~isnan(pG(:,i)),i);
            if ~isempty(v), pgp(i) = (1+sum(v >= AccMean(i)))/(numel(v)+1); end
        end
    end
    permOut(e).pGrp = pgp;
    permOut(e).permSig = permSig;
end

% ---------- mixed-effects logistic on the subject-level outcome ----------
glmmOverall = nan_glmm(); glmmGrp = repmat(nan_glmm(), nG, 1);
if cfg.GLMM
    glmmOverall = fit_glmm(correct(scored), sid(scored), chance);
    for i = 1:nG
        m = scored & (ytrue==GRP{i});
        if sum(m) > 10 && numel(unique(sid(m))) >= 2
            glmmGrp(i) = fit_glmm(correct(m), sid(m), chance);
        end
    end
end

% ---------- pack ----------
R = struct();
R.GRP = GRP;
R.AccMean = AccMean; R.AccSE = AccSE; R.AccCI = AccCI; R.pGrp = pGrp;
R.OverallMean = OverallMean; R.OverallSE = OverallSE;
R.OverallCI = OverallCI; R.pOverall = pOverall;
R.studyOverall = studyOverall; R.studyByGroup = studyByGroup;
R.studyByGrpN = studyByGrpN;   R.studyOverallN = studyOverallN;
R.Acc = Acc; R.Nrec = Nrec;
R.OverallAcc = OverallAcc; R.BalancedAcc = BalancedAcc;
R.Chance = chance;
R.yhat = yhat; R.ytrue = ytrue; R.scored = scored; R.correct = correct;
R.grpIdx = double(g);
R.MODE = cfg.MODE; R.COORDS = cfg.COORDS; R.PRIOR = cfg.PRIOR;

R.PermScheme = ''; R.PermGrp = []; R.PermOverall = []; R.PermSig = [];
R.PermFloorGrp = nan(nG,1); R.PermFloor = NaN;
R.pGrpPerm = nan(nG,1); R.pOverallPerm = NaN;
if ~isempty(permOut)
    R.PermScheme   = permOut(1).scheme;
    R.PermSig      = permOut(1).permSig;   % shuffle fingerprints, for pairing
    R.PermGrp      = permOut(1).grp;
    R.PermOverall  = permOut(1).overall;
    R.PermFloorGrp = permOut(1).floorGrp;
    R.PermFloor    = permOut(1).floor;
    R.pGrpPerm     = permOut(1).pGrp;
    R.pOverallPerm = permOut(1).pOverall;
    if numel(permOut) > 1
        R.Perm2Scheme = permOut(2).scheme;
        R.Perm2FloorGrp = permOut(2).floorGrp; R.Perm2Floor = permOut(2).floor;
        R.Perm2pGrp = permOut(2).pGrp; R.Perm2pOverall = permOut(2).pOverall;
    end
end
R.glmmOverall = glmmOverall; R.glmmGrp = glmmGrp;
% Same convention as run_decode_pairwise: the p-values the figure shows live
% here regardless of which test produced them, so a caller never has to know
% whether a permutation floor was computed.
if ~isempty(R.PermScheme)
    R.pSource      = sprintf('permutation (%s-level labels, %d reps)', ...
                             R.PermScheme, cfg.N_PERM);
    R.pGrpUsed     = R.pGrpPerm;
    R.pOverallUsed = R.pOverallPerm;
else
    R.pSource      = 'one-sided t-test over per-study values vs analytic chance';
    R.pGrpUsed     = pGrp;
    R.pOverallUsed = pOverall;
end
R.cfg = cfg;

% ---------- report ----------
fprintf('\n%-14s %8s %8s %8s %8s %8s %6s %8s\n', ...
    'group','studyM','CI95','p_ttest','permFlr','p_perm','nStud','pooled');
for i = 1:nG
    fprintf('%-14s %8.3f %8.3f %8.4f %8.3f %8.4f %6d %8.3f\n', ...
        GRP{i}, AccMean(i), AccCI(i), pGrp(i), R.PermFloorGrp(i), ...
        R.pGrpPerm(i), numel(studyByGroup{i}), Acc(i));
end
fprintf('%-14s %8.3f %8.3f %8.4f %8.3f %8.4f %6d %8.3f\n', ...
    'OVERALL', OverallMean, OverallCI, pOverall, R.PermFloor, ...
    R.pOverallPerm, numel(studyOverall), OverallAcc);
fprintf('analytic chance = %.3f', chance);
if ~isempty(R.PermScheme)
    fprintf(' | permutation scheme = %s-level labels', R.PermScheme);
end
fprintf('\n');
if numel(permOut) > 1
    fprintf('secondary scheme (%s-level): overall floor %.3f, p=%.4f  ', ...
        R.Perm2Scheme, R.Perm2Floor, R.Perm2pOverall);
    fprintf('[expected to be more liberal than %s-level]\n', R.PermScheme);
end
if cfg.GLMM && ~isnan(glmmOverall.p)
    fprintf('GLMM correct ~ 1 + (1|StudyID): acc=%.3f [%.3f, %.3f], p=%.2e (vs %.3f)\n', ...
        glmmOverall.acc, glmmOverall.lo, glmmOverall.hi, glmmOverall.p, chance);
end
end

% ==================== helpers ====================
function [yhat, scored] = decode_pass(X, g, foldTe, prior)
% One full out-of-fold decode. A subject is scored only if its true class was
% present in that fold's training set (otherwise the class is unlearnable and
% counting it as an error would be a free penalty).
    n = numel(g);
    yhat = strings(n,1); scored = false(n,1);
    ytrue = string(g);
    for f = 1:numel(foldTe)
        te = foldTe{f}(:); tr = ~te;
        gtr = removecats(g(tr));
        if numel(categories(gtr)) < 2, continue; end
        mu = mean(X(tr,:),1); sg = std(X(tr,:),0,1); sg(sg==0) = 1;
        mdl = fitcdiscr((X(tr,:)-mu)./sg, gtr, ...
                        'DiscrimType','pseudoLinear','Prior',prior);
        pred = string(predict(mdl,(X(te,:)-mu)./sg));
        idx  = find(te); trCls = string(categories(gtr));
        ok   = ismember(ytrue(idx), trCls);
        yhat(idx(ok)) = pred(ok); scored(idx(ok)) = true;
    end
end

function [OverallMean, AccMean, studyOverall, studyByGroup, studyOverallN, studyByGrpN] = ...
    study_stats(correct, scored, ytrue, sid, studies, GRP)
% Collapse to one value per study (the independent unit), then average.
    nG = numel(GRP); nS = numel(studies);
    studyOverall = []; studyOverallN = [];
    for s = 1:nS
        m = scored & (sid==studies{s});
        if any(m)
            studyOverall(end+1,1) = mean(correct(m));   %#ok<AGROW>
            studyOverallN(end+1,1) = sum(m);            %#ok<AGROW>
        end
    end
    OverallMean = mean(studyOverall);
    studyByGroup = cell(1,nG); studyByGrpN = cell(1,nG);
    AccMean = nan(nG,1);
    for i = 1:nG
        vals = []; ns = [];
        for s = 1:nS
            m = scored & (sid==studies{s}) & (ytrue==GRP{i});
            if any(m), vals(end+1,1) = mean(correct(m)); ns(end+1,1) = sum(m); end %#ok<AGROW>
        end
        studyByGroup{i} = vals; studyByGrpN{i} = ns;
        if ~isempty(vals), AccMean(i) = mean(vals); end
    end
end

function s = nan_glmm()
    s = struct('est',NaN,'se',NaN,'p',NaN,'acc',NaN,'lo',NaN,'hi',NaN);
end

function out = fit_glmm(correctVec, sidVec, chance)
% Binomial GLMM with a study random intercept, intercept tested one-sided
% against logit(chance). Reported back on the accuracy scale.
    out = nan_glmm();
    try
        tb = table(double(correctVec(:)), removecats(categorical(sidVec(:))), ...
            'VariableNames',{'correct','StudyID'});
        gl = fitglme(tb,'correct ~ 1 + (1|StudyID)', ...
            'Distribution','binomial','Link','logit');
        est = gl.Coefficients.Estimate(1); se = gl.Coefficients.SE(1);
        h0  = log(chance/(1-chance));
        z   = (est-h0)/se;
        out.est = est; out.se = se;
        out.p   = 1-normcdf(z);                 % one-sided: above chance
        sig = @(v) 1./(1+exp(-v));
        out.acc = sig(est); out.lo = sig(est-1.96*se); out.hi = sig(est+1.96*se);
    catch ME
        warning('run_decode_study:glmm','GLMM did not fit (%s)', ME.message);
    end
end
