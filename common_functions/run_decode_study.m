function R = run_decode_study(varargin)
% RUN_DECODE_STUDY  Basic (non-stratified) LDA decode of intervention group.
%
% The plain counterpart to run_test0_bygroup: instead of relief-banding and
% pooling per-class recall across bands, this trains ONE decoder over the whole
% sample and reports out-of-fold predictions, overall accuracy, per-group
% recall, and the per-subject correct/incorrect outcomes used for dot overlays.
%
% MODE:
%   'loso' - leave-one-study-out (honest). NB: because study == intervention
%            for most groups, a single-study intervention has its class removed
%            from every training fold, so its subjects are UNSCORABLE (recall
%            NaN). LOSO here is effectively a scanner/study decode.
%   'cv'   - stratified k-fold CV (the optimistic ceiling; every class present
%            in training, so every group is scorable).
%
% Uniform priors by default: with empirical priors LDA just predicts the
% biggest class (Placebo, N~611) and per-group recall becomes a readout of
% class size. Pass 'PRIOR','empirical' to override.
%
% Usage:
%   R = run_decode_study('COORDS',C5,'MODE','loso');
%   R = run_decode_study('COORDS',C5,'MODE','cv','KFOLD',5);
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
%   pGrp          nGx1 one-sided t-test p (study-mean > chance)
%   OverallMean   scalar mean-across-studies overall accuracy (grey bar height)
%   OverallSE     scalar SEM across studies
%   OverallCI     scalar 95% CI half-width across studies
%   pOverall      scalar one-sided t-test p (study-mean > chance)
%   studyOverall  vector of per-study overall accuracies (Overall-bar dots)
%   studyByGroup  1xnG cell, per-study recall values for each group (dots)
%   studyByGrpN   1xnG cell, matching per-study scored N (dot sizing/weighting)
%   Acc           nGx1 POOLED per-group recall (subject-level, reference)
%   Nrec          nGx1 number of scored subjects per group
%   OverallAcc    scalar POOLED raw accuracy over all scored subjects
%   BalancedAcc   scalar mean of pooled per-group recall (omitting NaN)
%   Chance        scalar 1/nClasses (uniform-prior chance)
%   yhat,ytrue    Nx1 string per-subject predicted / true label
%   scored        Nx1 logical (subject contributed to accuracy)
%   grpIdx        Nx1 group index (1..nG) for each subject
%   MODE, COORDS, PRIOR   echoed config

p = inputParser;
addParameter(p,'MAT','datamat.mat');
addParameter(p,'MODE','loso');
addParameter(p,'COORDS',{'C1','C2','C3'});
addParameter(p,'KFOLD',5);
addParameter(p,'PRIOR','uniform');
addParameter(p,'RNG_SEED',7);
parse(p,varargin{:});
cfg = p.Results;
rng(cfg.RNG_SEED);

GRP = {'Cognitive','Conditioning','Control','Mindfulness', ...
       'Placebo','Placebo_C','Remifentanil','Social'};
nG = numel(GRP);

S = load(cfg.MAT); T = S.tbl2;
D = T{:,GRP}; [~,gi] = max(D,[],2);
g   = categorical(gi,1:nG,GRP);
sid = categorical(T.StudyID);          % numeric w/ gaps -> force ID semantics
X   = T{:,cfg.COORDS};
N   = height(T);
isLOSO = strcmpi(cfg.MODE,'loso');

fprintf('=== DECODE STUDY | MODE=%s | COORDS={%s} | prior=%s ===\n', ...
    upper(cfg.MODE), strjoin(cfg.COORDS,','), cfg.PRIOR);

% ---------- out-of-fold predictions ----------
yhat   = strings(N,1);
scored = false(N,1);
ytrue  = string(g);

if isLOSO
    studies = categories(removecats(sid));
    for s = 1:numel(studies)
        te = (sid==studies{s}); tr = ~te;
        gtr = removecats(g(tr));
        if numel(categories(gtr)) < 2, continue; end
        mu = mean(X(tr,:),1); sg = std(X(tr,:),0,1); sg(sg==0)=1;
        mdl = fitcdiscr((X(tr,:)-mu)./sg, gtr, ...
                        'DiscrimType','pseudoLinear','Prior',cfg.PRIOR);
        pred  = string(predict(mdl,(X(te,:)-mu)./sg));
        teIdx = find(te); trCls = string(categories(gtr));
        for j = 1:numel(teIdx)
            k = teIdx(j);
            if ismember(ytrue(k), trCls)   % class must be learnable from training
                yhat(k) = pred(j); scored(k) = true;
            end
        end
    end
else
    gc = removecats(g);
    c  = cvpartition(gc,'KFold',cfg.KFOLD);
    for f = 1:cfg.KFOLD
        tr = training(c,f); te = test(c,f);
        mu = mean(X(tr,:),1); sg = std(X(tr,:),0,1); sg(sg==0)=1;
        mdl = fitcdiscr((X(tr,:)-mu)./sg, removecats(gc(tr)), ...
                        'DiscrimType','pseudoLinear','Prior',cfg.PRIOR);
        yhat(te)   = string(predict(mdl,(X(te,:)-mu)./sg));
        scored(te) = true;
    end
end

% ---------- aggregate ----------
correct = scored & (yhat==ytrue);

% pooled (subject-level) reference numbers
Acc  = nan(nG,1); Nrec = zeros(nG,1);
for i = 1:nG
    mi = scored & (ytrue==GRP{i});
    Nrec(i) = sum(mi);
    if Nrec(i) > 0, Acc(i) = mean(correct(mi)); end
end
OverallAcc  = mean(correct(scored));
BalancedAcc = mean(Acc,'omitnan');

% study-level: one value per study (the independent unit)
sidC = removecats(sid); studies = categories(sidC);
studyOverall = []; studyOverallN = [];
for s = 1:numel(studies)
    m = scored & (sidC==studies{s});
    if any(m), studyOverall(end+1,1) = mean(correct(m)); studyOverallN(end+1,1) = sum(m); end %#ok<AGROW>
end
chance = 1/nG;
studyByGroup = cell(1,nG); studyByGrpN = cell(1,nG);
AccMean = nan(nG,1); AccSE = nan(nG,1); AccCI = nan(nG,1); pGrp = nan(nG,1);
for i = 1:nG
    vals = []; ns = [];
    for s = 1:numel(studies)
        m = scored & (sidC==studies{s}) & (ytrue==GRP{i});
        if any(m), vals(end+1,1) = mean(correct(m)); ns(end+1,1) = sum(m); end %#ok<AGROW>
    end
    studyByGroup{i} = vals; studyByGrpN{i} = ns;
    if ~isempty(vals), AccMean(i) = mean(vals); end
    if numel(vals) >= 2
        se = std(vals)/sqrt(numel(vals));
        AccSE(i) = se;
        AccCI(i) = tinv(0.975,numel(vals)-1)*se;          % 95% CI half-width
        [~,pGrp(i)] = ttest(vals,chance,'Tail','right');  % study-mean > chance
    end
end
OverallMean = mean(studyOverall); OverallSE = NaN; OverallCI = NaN; pOverall = NaN;
if numel(studyOverall) >= 2
    OverallSE = std(studyOverall)/sqrt(numel(studyOverall));
    OverallCI = tinv(0.975,numel(studyOverall)-1)*OverallSE;
    [~,pOverall] = ttest(studyOverall,chance,'Tail','right');
end

R = struct();
R.GRP = GRP;
R.AccMean = AccMean; R.AccSE = AccSE; R.AccCI = AccCI; R.pGrp = pGrp;
R.OverallMean = OverallMean; R.OverallSE = OverallSE;
R.OverallCI = OverallCI; R.pOverall = pOverall;
R.studyOverall = studyOverall; R.studyByGroup = {studyByGroup{:}}; %#ok<CCAT1>
R.studyByGrpN = {studyByGrpN{:}}; R.studyOverallN = studyOverallN; %#ok<CCAT1>
R.Acc = Acc; R.Nrec = Nrec;
R.OverallAcc = OverallAcc; R.BalancedAcc = BalancedAcc;
R.Chance = 1/nG;
R.yhat = yhat; R.ytrue = ytrue; R.scored = scored; R.correct = correct;
R.grpIdx = double(g);
R.MODE = cfg.MODE; R.COORDS = cfg.COORDS; R.PRIOR = cfg.PRIOR;

fprintf('\n%-14s %8s %8s %8s %6s %8s\n','group','studyM','CI95','p>chance','nStud','pooled');
for i = 1:nG
    fprintf('%-14s %8.3f %8.3f %8.4f %6d %8.3f\n', ...
        GRP{i}, R.AccMean(i), R.AccCI(i), R.pGrp(i), numel(studyByGroup{i}), R.Acc(i));
end
fprintf('\noverall: study-mean=%.3f (CI95 %.3f, p=%.4f, %d studies) | pooled=%.3f | chance=%.3f\n', ...
    OverallMean, OverallCI, pOverall, numel(studyOverall), OverallAcc, R.Chance);
end
