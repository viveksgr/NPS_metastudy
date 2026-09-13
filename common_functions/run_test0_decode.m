function R = run_test0_decode(varargin)
% RUN_TEST0_DECODE  Relief-matched intervention decode, one pass -> two views.
%
% Bins subjects into equal-count relief bands and decodes intervention identity
% WITHIN each band (relief-matched), so above-chance decoding cannot be a relief
% confound. A single out-of-fold decode feeds both figures:
%
%   R.byBand   - bin-by-bin balanced accuracy (one row per relief band)
%   R.byGroup  - per-intervention recall (one row per intervention)
%
% Both are reported STUDY-level: the bar is the mean across held-out studies,
% with SEM and one value per study (for dots). Significance is a study/arm-level
% label PERMUTATION test (see below); a dashed line marks chance (1/nClasses per
% band, 1/nGroups per intervention).
%
% MODE:
%   'loso'        - leave-one-study-out (honest; train-only standardization)
%   'cv' / 'rcv'  - stratified k-fold random CV (optimistic ceiling)
%
% PERMUTATION NULL (N_PERM>0): the standard label-permutation test. Within each
% relief band the intervention labels are shuffled across subjects and the whole
% decode is re-run; the observed study-mean is compared to the distribution of
% shuffled study-means. Run in two versions:
%   'cv'   - the main result (basic permutation test, accessible read).
%   'loso' - the same test under the more conservative leave-one-study-out
%            cross-validation, as a control.
% N_PERM=0 falls back to a one-sided t-test of the per-study values vs chance.
%
% Usage:
%   R = run_test0_decode('MODE','cv','COORDS',C5,'N_PERM',500);    % main
%   R = run_test0_decode('MODE','loso','COORDS',C5,'N_PERM',500);  % control

p = inputParser;
addParameter(p,'MAT','datamat.mat');
addParameter(p,'MODE','loso');
addParameter(p,'COORDS',{'C1','C2','C3'});
addParameter(p,'N_BINS',7);
addParameter(p,'KFOLD',5);
addParameter(p,'N_PERM',500);
addParameter(p,'MIN_CLASS_PER_BIN',5);   % class must have >=this in band to be a target
% Class frequencies reflect which studies were collected, not a base rate;
% empirical priors -> LDA predicts the biggest class. Default to uniform.
addParameter(p,'PRIOR','uniform');
addParameter(p,'RNG_SEED',7);
parse(p,varargin{:});
cfg = p.Results;
rng(cfg.RNG_SEED);
isLOSO = strcmpi(cfg.MODE,'loso');

GRP = {'Cognitive','Conditioning','Control','Mindfulness', ...
       'Placebo','Placebo_C','Remifentanil','Social'};
nG = numel(GRP);

S = load(cfg.MAT); T = S.tbl2;
% This analysis models relief, so it runs on the arms that have ratings.
% The imaging-only arm(s) stay in tbl2 for the neural analyses; dropping them
% here is explicit because fitcdiscr and the CV splits below do not skip NaN.
[~, T] = has_behavior(T);
relief = analgesia_from_table(T);
D = T{:,GRP}; [~,gi] = max(D,[],2);
g   = categorical(gi,1:nG,GRP);
sid = removecats(categorical(T.StudyID));   % numeric w/ gaps -> force ID semantics
X   = T{:,cfg.COORDS};

edges = quantile(relief, linspace(0,1,cfg.N_BINS+1));
edges(1) = -inf; edges(end) = inf;
bin = discretize(relief, edges);

fprintf('=== TEST 0 DECODE | MODE=%s | COORDS={%s} | %d bands | prior=%s | N_PERM=%d ===\n', ...
    upper(cfg.MODE), strjoin(cfg.COORDS,','), cfg.N_BINS, cfg.PRIOR, cfg.N_PERM);

studies = categories(sid);
sidStr  = string(sid);
N = numel(g);

% ---------- observed ----------
Sobs = summarize(X, g, sid, bin, relief, cfg, isLOSO, GRP, studies);

% overall (unbanded, NOT relief-matched) decode over all subjects at once
[yhO, scO] = cell_predict(X, g, sid, cfg, isLOSO);
ovStudy = studywise_ba(string(g), yhO, sidStr, scO, studies);
ov.studymean = mean(ovStudy);
ov.SE        = std(ovStudy)/sqrt(max(numel(ovStudy),1));
ov.nStud     = numel(ovStudy);
ov.perStudy  = ovStudy;
ov.acc       = balacc(string(g(scO)), yhO(scO));
ov.Chance    = 1/nG;

% ---------- permutation null (standard within-band label shuffle) ----------
nb = cfg.N_BINS;
zBand = nan(nb,1);
if cfg.N_PERM > 0
    nullBand = nan(cfg.N_PERM, nb);
    nullGrp  = nan(cfg.N_PERM, nG);
    nullO    = nan(cfg.N_PERM, 1);
    for r = 1:cfg.N_PERM
        gp = g;                                            % shuffle labels within band
        for b = 1:nb
            m = find(bin==b); gp(m) = g(m(randperm(numel(m))));
        end
        Sp = summarize(X, gp, sid, bin, relief, cfg, isLOSO, GRP, studies);
        nullBand(r,:) = Sp.bandSM(:)';
        nullGrp(r,:)  = Sp.grpSM(:)';
        % overall null: plain global label shuffle (unbanded, un-matched)
        gpO = g(randperm(N));
        [yh, sc] = cell_predict(X, gpO, sid, cfg, isLOSO);
        nullO(r) = mean(studywise_ba(string(gpO), yh, sidStr, sc, studies));
    end
    pBand = arrayfun(@(b) perm_p(Sobs.bandSM(b), nullBand(:,b)), (1:nb)');
    pGrp  = arrayfun(@(i) perm_p(Sobs.grpSM(i),  nullGrp(:,i)),  (1:nG)');
    nullBandMean = mean(nullBand,1,'omitnan')';
    nullBandStd  = std(nullBand,0,1,'omitnan')';
    nullGrpMean  = mean(nullGrp,1,'omitnan')';
    zBand = (Sobs.bandSM - nullBandMean) ./ max(nullBandStd, eps);
    ov.null_mean = mean(nullO,'omitnan');
    ov.null_std  = std(nullO,'omitnan');
    ov.z = (ov.studymean - ov.null_mean) / max(ov.null_std, eps);
    ov.p = perm_p(ov.studymean, nullO);
else
    % fallback: one-sided t-test of per-study values vs chance (no z-scores)
    pBand = nan(nb,1); pGrp = nan(nG,1);
    nullBandMean = nan(nb,1); nullBandStd = nan(nb,1); nullGrpMean = nan(nG,1);
    for b = 1:nb
        v = Sobs.perStudy{b};
        if numel(v) >= 2, [~,pBand(b)] = ttest(v, Sobs.ChanceB(b),'Tail','right'); end
    end
    for i = 1:nG
        v = Sobs.StudyVals{i};
        if numel(v) >= 2, [~,pGrp(i)] = ttest(v, Sobs.chanceG,'Tail','right'); end
    end
    ov.null_mean = NaN; ov.null_std = NaN; ov.z = NaN;
    if numel(ovStudy) >= 2, [~,ov.p] = ttest(ovStudy, ov.Chance,'Tail','right'); else, ov.p = NaN; end
end

% ---------- assemble output tables ----------
R.byBand = table((1:nb)', Sobs.reliefMid, Sobs.nClasses, Sobs.ChanceB, ...
    Sobs.BA_studymean, Sobs.BA_se, Sobs.perStudy, Sobs.BA_pooled, ...
    nullBandMean, nullBandStd, zBand, pBand, 'VariableNames', {'band','reliefMid', ...
    'nClasses','Chance','BA_studymean','BA_se','perStudy','BA_pooled', ...
    'null_mean','null_std','z','p'});
R.overall = ov;
R.byGroup = table(GRP(:), Sobs.AccMean, Sobs.AccSE, Sobs.StudyVals, pGrp, ...
    repmat(Sobs.chanceG,nG,1), Sobs.Acc, Sobs.nStud, nullGrpMean, ...
    'VariableNames', {'Group','AccMean','AccSE','StudyVals','pGrp','Chance', ...
    'Acc','nStudies','null_mean'});
R.cfg = cfg;

% ---------- console summary ----------
fprintf('\noverall (all levels): studyM=%.3f  null=%.3f  z=%.2f  p=%.4f  (%d studies)\n', ...
    ov.studymean, ov.null_mean, ov.z, ov.p, ov.nStud);
fprintf('\n-- by band --\n%4s %8s %6s %8s %8s %8s %6s %8s\n', ...
    'band','relief','nCls','studyM','SE','null','z','p');
for b = 1:nb
    fprintf('%4d %8.2f %6d %8.3f %8.3f %8.3f %6.2f %8.4f\n', b, Sobs.reliefMid(b), ...
        Sobs.nClasses(b), Sobs.BA_studymean(b), Sobs.BA_se(b), nullBandMean(b), zBand(b), pBand(b));
end
fprintf('\n-- by intervention --\n%-14s %8s %8s %8s %8s %6s\n', ...
    'group','studyM','SE','null','p','nStud');
for i = 1:nG
    fprintf('%-14s %8.3f %8.3f %8.3f %8.4f %6d\n', GRP{i}, Sobs.AccMean(i), ...
        Sobs.AccSE(i), nullGrpMean(i), pGrp(i), Sobs.nStud(i));
end
fprintf('\nmean band studyM=%.3f | mean group studyM=%.3f | chance(group)=%.3f\n', ...
    mean(Sobs.BA_studymean,'omitnan'), mean(Sobs.AccMean,'omitnan'), Sobs.chanceG);
end

% ============================ summarize ============================
function S = summarize(X, g, sid, bin, relief, cfg, isLOSO, GRP, studies)
% one full banded decode + study-level aggregation, for a given label vector g
    nG = numel(GRP); nb = cfg.N_BINS; N = numel(g);
    yhatAll = strings(N,1); scoredAll = false(N,1);
    for b = 1:nb
        m = find(bin==b);
        [yh, sc] = cell_predict(X(m,:), g(m), sid(m), cfg, isLOSO);
        yhatAll(m) = yh; scoredAll(m) = sc;
    end
    ytrueAll = string(g); sidStr = string(sid);

    % by band
    S.reliefMid=nan(nb,1); S.nClasses=nan(nb,1); S.ChanceB=nan(nb,1);
    S.BA_studymean=nan(nb,1); S.BA_se=nan(nb,1); S.BA_pooled=nan(nb,1);
    S.perStudy=cell(nb,1);
    for b = 1:nb
        mb = (bin==b);
        S.reliefMid(b) = median(relief(mb));
        gband = removecats(g(mb)); clsB = categories(gband);
        tgt = clsB(cellfun(@(c) sum(gband==c) >= cfg.MIN_CLASS_PER_BIN, clsB));
        S.nClasses(b) = numel(tgt); S.ChanceB(b) = 1/max(numel(tgt),1);
        scb = scoredAll & mb;
        if ~any(scb), continue; end
        S.BA_pooled(b) = balacc(ytrueAll(scb), yhatAll(scb));
        ps = studywise_ba(ytrueAll, yhatAll, sidStr, scb, studies);
        S.perStudy{b} = ps;
        if ~isempty(ps), S.BA_studymean(b) = mean(ps); end
        if numel(ps) >= 2, S.BA_se(b) = std(ps)/sqrt(numel(ps)); end
    end

    % by intervention
    S.StudyVals=cell(nG,1); S.AccMean=nan(nG,1); S.AccSE=nan(nG,1);
    S.Acc=nan(nG,1); S.nStud=zeros(nG,1); S.chanceG = 1/nG;
    for i = 1:nG
        vals = [];
        for s = 1:numel(studies)
            mi = scoredAll & (ytrueAll==GRP{i}) & (sidStr==studies{s});
            if any(mi), vals(end+1,1) = mean(yhatAll(mi)==GRP{i}); end %#ok<AGROW>
        end
        S.StudyVals{i} = vals; S.nStud(i) = numel(vals);
        mAll = scoredAll & (ytrueAll==GRP{i});
        if any(mAll), S.Acc(i) = mean(yhatAll(mAll)==GRP{i}); end
        if ~isempty(vals), S.AccMean(i) = mean(vals); end
        if numel(vals) >= 2, S.AccSE(i) = std(vals)/sqrt(numel(vals)); end
    end

    S.bandSM = S.BA_studymean; S.grpSM = S.AccMean;   % test statistics
end

% ============================ helpers ============================
function pv = perm_p(obs, nullvec)
    v = nullvec(~isnan(nullvec));
    if isnan(obs) || isempty(v), pv = NaN; return; end
    pv = (1 + sum(v >= obs)) / (numel(v) + 1);
end

function ba = balacc(ytrue, yhat)
% balanced accuracy = mean per-class recall over classes present
    cls = unique(ytrue); rec = zeros(numel(cls),1);
    for i = 1:numel(cls)
        mi = (ytrue==cls(i)); rec(i) = mean(yhat(mi)==cls(i));
    end
    ba = mean(rec);
end

function ps = studywise_ba(ytrueAll, yhatAll, sidStr, mask, studies)
% one balanced-accuracy value per held-out study that has scored subjects here
    ps = [];
    for s = 1:numel(studies)
        ms = mask & (sidStr==studies{s});
        if ~any(ms), continue; end
        ps(end+1,1) = balacc(ytrueAll(ms), yhatAll(ms)); %#ok<AGROW>
    end
end

function [yhat, scored] = cell_predict(Xb, gb, sb, cfg, isLOSO)
% out-of-fold prediction within one relief band; returns per-subject yhat and
% scored mask over the INPUT rows (thin classes dropped -> left unscored)
    n0 = numel(gb);
    yhat = strings(n0,1); scored = false(n0,1);
    gb = removecats(categorical(gb));
    cls = categories(gb); keep = true(n0,1);
    for i = 1:numel(cls)
        if sum(gb==cls{i}) < cfg.MIN_CLASS_PER_BIN, keep(gb==cls{i}) = false; end
    end
    idxKeep = find(keep);
    gk = removecats(gb(keep)); Xk = Xb(keep,:); sk = removecats(categorical(sb(keep)));
    if numel(categories(gk)) < 2 || numel(gk) < 2*cfg.KFOLD, return; end
    if isLOSO
        [yk, sck] = loso_oof(Xk, gk, sk, cfg.PRIOR);
    else
        [yk, sck] = cv_oof(Xk, gk, cfg.KFOLD, cfg.PRIOR);
    end
    yhat(idxKeep) = yk; scored(idxKeep) = sck;
end

function [yhat, scored] = cv_oof(X, y, k, prior)
% stratified k-fold, train-only standardization per fold
    y = removecats(categorical(y));
    c = cvpartition(y,'KFold',k);
    yhat = strings(numel(y),1); scored = true(numel(y),1); ytrue = string(y);
    for f = 1:k
        tr = training(c,f); te = test(c,f);
        gtr = removecats(y(tr)); trCls = string(categories(gtr));
        mu = mean(X(tr,:),1); sg = std(X(tr,:),0,1); sg(sg==0)=1;
        mdl = fitcdiscr((X(tr,:)-mu)./sg, gtr, 'DiscrimType','pseudoLinear','Prior',prior);
        pred = string(predict(mdl, (X(te,:)-mu)./sg));
        teIdx = find(te);
        for j = 1:numel(teIdx)
            kk = teIdx(j);
            if ismember(ytrue(kk), trCls), yhat(kk) = pred(j);
            else,                          scored(kk) = false;
            end
        end
    end
end

function [yhat, scored] = loso_oof(X, y, sid, prior)
% leave-one-study-out; train-only standardization per fold; score only if the
% subject's true class was learnable from the training studies
    y = removecats(categorical(y)); sid = removecats(categorical(sid));
    studies = categories(sid);
    yhat = strings(numel(y),1); scored = false(numel(y),1); ytrue = string(y);
    for s = 1:numel(studies)
        te = (sid==studies{s}); tr = ~te; gtr = removecats(y(tr));
        if numel(categories(gtr)) < 2, continue; end
        mu = mean(X(tr,:),1); sg = std(X(tr,:),0,1); sg(sg==0)=1;
        mdl = fitcdiscr((X(tr,:)-mu)./sg, gtr, 'DiscrimType','pseudoLinear','Prior',prior);
        pred = string(predict(mdl, (X(te,:)-mu)./sg));
        teIdx = find(te); trCls = string(categories(gtr));
        for j = 1:numel(teIdx)
            kk = teIdx(j);
            if ismember(ytrue(kk), trCls), yhat(kk) = pred(j); scored(kk) = true; end
        end
    end
end
