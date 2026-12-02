function R = run_ic_contrast_pr(varargin)
% RUN_IC_CONTRAST_PR  How many components does each pairwise decoder use?
%
% The companion, and the transpose, of run_ic_specificity. Both read the same
% object -- the components x pairs matrix of signed effect sizes d, which is
% the pairwise LDA's structure-coefficient / Haufe pattern up to a constant --
% but they collapse it along opposite axes:
%
%   run_ic_specificity   PR ACROSS CLASSES, per component
%                        "how many interventions does this component separate?"
%                        -> component specificity, range 1..nClass
%
%   this function        PR ACROSS COMPONENTS, per pair
%                        "how many components does this contrast rely on?"
%                        -> contrast dimensionality, range 1..nComponent
%
% WHY d IS THE STRUCTURE COEFFICIENT. The classical way to read a discriminant
% is structure coefficients, corr(x_j, discriminant score); the neuroimaging
% way is the Haufe pattern A = Sigma_x * w. They are the same object, since
% cov(x, Xw) = Sigma_x*w. With the components z-scored, corr(x_j,score) =
% A_j / sd(score) -- a per-pair CONSTANT -- so the structure-coefficient vector
% is proportional to A, and PR is scale-free, so the PR is identical either
% way. Measured directly on this dataset the agreement is r = 0.998 (A vs
% structure coefficients) and r = 0.999 (A vs univariate d). The raw LDA filter
% w is the one object that does NOT agree (r = 0.937, down to 0.77 on some
% pairs) and must not be substituted.
%
% So no decoder has to be refitted to get this: d carries it.
%
%   PR = (sum_j |d_j|)^2 / sum_j d_j^2
%
% PR near 1 means the contrast rides on a single component; PR near nC means it
% is spread evenly over all of them. Each pair is tested TWO-TAILED against its
% OWN arm-level shuffle null, because a noisier contrast has a noisier profile
% which inflates PR toward uniform on its own.
%
% AGGREGATED PER CLASS, each intervention's value is the mean PR over the 7
% pairs it takes part in: "how many components does telling this intervention
% apart involve?"
%
% Usage
%   R = run_ic_contrast_pr();
%   plotICContrastPR(R, 'Contrast dimensionality');
%
% Options
%   'MAT','COORDS','LABELS','N_PERM'(5000),'PERM'('arm'),'Q'(0.05),'RNG_SEED'
%
% Returns
%   .PRpair .pPRpair          nPair x 1 PR over components, and two-tailed p
%   .PRpairNull025/975        that pair's own null bounds
%   .PRclass .pPRclass        nG x 1 class aggregate and its p
%   .PRclassNull025/975
%   .Dpair                    nC x nPair signed d (the structure coefficients)
%   .pairNames .PairI .PairJ .coords .labels .GRP .Table
%
% See also RUN_IC_SPECIFICITY, RUN_IC_PATTERNS, PLOTICCONTRASTPR.

p = inputParser;
addParameter(p,'MAT','datamat.mat');
addParameter(p,'COORDS',{});
addParameter(p,'LABELS',{});
addParameter(p,'N_PERM',5000);
addParameter(p,'PERM','arm');
addParameter(p,'Q',0.05);
addParameter(p,'RNG_SEED',7);
parse(p,varargin{:}); cfg = p.Results; rng(cfg.RNG_SEED);

GRP = nps_group_names(); nG = numel(GRP);
S = load(cfg.MAT); T = S.tbl2;
if isempty(cfg.COORDS), [cfg.COORDS, defLab] = ica_kept_coords(T);
    if isempty(cfg.LABELS), cfg.LABELS = defLab; end
end
C = cfg.COORDS; nC = numel(C);
labels = cfg.LABELS; if isempty(labels), labels = repmat({''},1,nC); end

D = T{:,GRP}; [~,gi] = max(D,[],2);
g = categorical(gi,1:nG,GRP); ytrue = string(g);
sid = removecats(categorical(T.StudyID));
Z = zscore(T{:,C}); N = height(T);

[ia,ib] = find(triu(ones(nG),1)); nP = numel(ia);
pairNames = arrayfun(@(a,b) sprintf('%s vs %s',GRP{a},GRP{b}), ia, ib, ...
    'UniformOutput',false);

fprintf('=== CONTRAST DIMENSIONALITY: components used per pairwise decoder ===\n');
fprintf('%d components x %d pairs | PR runs 1..%d\n\n', nC, nP, nC);

pr_ = @(A) (sum(abs(A),1).^2) ./ max(sum(A.^2,1), eps);   % down the columns

Dpair   = pair_d(Z, ytrue, GRP, ia, ib);
PRpair  = pr_(Dpair)';
PRclass = to_class(PRpair, ia, ib, nG);

% ---- arm-level permutation, two-tailed ----
armKey = strcat(string(sid),'__',ytrue);
[~,~,armIdx] = unique(armKey);
armLab = strings(max(armIdx),1);
for q = 1:max(armIdx), armLab(q) = ytrue(find(armIdx==q,1)); end

nullP = nan(cfg.N_PERM,nP); nullC = nan(cfg.N_PERM,nG);
fprintf('  permutation null (%s-level labels, %d reps)...\n', lower(cfg.PERM), cfg.N_PERM);
for r = 1:cfg.N_PERM
    if strcmpi(cfg.PERM,'arm')
        lp = armLab(randperm(numel(armLab))); yp = lp(armIdx);
    else
        yp = ytrue(randperm(N));
    end
    v = pr_(pair_d(Z, yp, GRP, ia, ib))';
    nullP(r,:) = v';
    nullC(r,:) = to_class(v, ia, ib, nG)';
end
[pPRpair,  lo1, hi1] = twotail(nullP, PRpair);
[pPRclass, lo2, hi2] = twotail(nullC, PRclass);

R = struct('PRpair',PRpair,'pPRpair',pPRpair,'PRpairNull025',lo1,'PRpairNull975',hi1, ...
    'PRclass',PRclass,'pPRclass',pPRclass,'PRclassNull025',lo2,'PRclassNull975',hi2, ...
    'Dpair',Dpair,'pairNames',{pairNames},'PairI',ia,'PairJ',ib, ...
    'coords',{C},'labels',{labels},'GRP',{GRP},'nC',nC,'cfg',cfg, ...
    'nullPair',nullP,'nullClass',nullC);

R.Table = table(pairNames, PRpair, lo1, hi1, pPRpair, ...
    'VariableNames',{'Pair','PR_components','null025','null975','p_2tail'});
R.TableClass = table(GRP(:), PRclass, lo2, hi2, pPRclass, ...
    'VariableNames',{'Class','PR_components','null025','null975','p_2tail'});

% ---- report ----
fprintf('\nPER CLASS -- mean components used across that class''s %d pairs\n', nG-1);
fprintf('%-14s %7s %16s %9s\n','class','PR','null 2.5-97.5','p_2tail');
[~,o] = sort(PRclass,'ascend');
for z = 1:nG
    k = o(z);
    fprintf('%-14s %7.2f   [%.2f, %.2f] %9.4f\n', GRP{k}, PRclass(k), lo2(k), hi2(k), pPRclass(k));
end
fprintf('\nMOST FOCAL pairs (lowest PR = fewest components):\n');
[~,op] = sort(PRpair,'ascend');
for z = 1:5
    q = op(z);
    [~,jm] = max(abs(Dpair(:,q)));
    fprintf('  %-34s PR=%.2f [%.2f,%.2f] p=%.4f   top: %s %s\n', pairNames{q}, ...
        PRpair(q), lo1(q), hi1(q), pPRpair(q), C{jm}, labels{jm});
end
fprintf('\nMOST DISTRIBUTED pairs (highest PR):\n');
for z = nP:-1:nP-4
    q = op(z);
    fprintf('  %-34s PR=%.2f [%.2f,%.2f] p=%.4f\n', pairNames{q}, ...
        PRpair(q), lo1(q), hi1(q), pPRpair(q));
end
fprintf('\nnull PR sits near %.2f of a possible %d; LOW PR = focal contrast.\n', ...
    mean(nullC(:),'omitnan'), nC);
end

% ==================== helpers ====================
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

function M = to_class(vPair, ia, ib, nG)
% PR is unsigned, so a class's value is the plain mean over its pairs (no sign
% flip -- unlike the signed d profiles in run_ic_patterns).
    M = nan(nG,1);
    for k = 1:nG, M(k) = mean(vPair((ia==k)|(ib==k)),'omitnan'); end
end

function [p2, lo, hi] = twotail(nullM, obs)
    n = numel(obs); p2 = nan(n,1); lo = nan(n,1); hi = nan(n,1);
    for j = 1:n
        v = nullM(~isnan(nullM(:,j)),j);
        pH = (1+sum(v >= obs(j)))/(numel(v)+1);
        pL = (1+sum(v <= obs(j)))/(numel(v)+1);
        p2(j) = min(1, 2*min(pH,pL));
        lo(j) = prctile(v,2.5); hi(j) = prctile(v,97.5);
    end
end
