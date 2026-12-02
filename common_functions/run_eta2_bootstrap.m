function R = run_eta2_bootstrap(Q, cfg, varargin)
% RUN_ETA2_BOOTSTRAP  How much variance does study / intervention class explain?
%
%   R = run_eta2_bootstrap(Q, cfg)
%   R = run_eta2_bootstrap(Q, cfg, 'NBoot',5000,'NPerm',5000,'Metric','gm')
%
% A one-way variance decomposition -- the share of variance explained by group
% membership -- computed at each preprocessing stage, twice:
%
%   .study   one observation per SUBJECT (its GM mean), grouped by ARM
%            (43 levels, n = 1758). "Do studies sit at different levels?"
%   .class   one observation per ARM (its mean across subjects), grouped by
%            CLASS (8 levels, n = 43). "Do intervention classes differ?"
%
% The class question MUST average to arm level first: study and intervention are
% nearly collinear (37 papers / 43 arms), so using subjects would treat one
% 461-subject arm as 461 independent pieces of evidence about its class.
%
% ----- TWO EFFECT SIZES, AND WHICH ONE TO REPORT -------------------------
% eta2   = SS_between / SS_total. Describes THIS SAMPLE exactly, but is a
%          biased estimate of the population value: SS_between contains
%          sampling noise, so even with identical true group means
%          E[eta2] = (k-1)/(N-1) > 0. That is .nullMean, the dashed line in
%          plotEta2Bars.
% omega2 = (SS_between - (k-1)*MS_within) / (SS_total + MS_within). Estimates
%          the POPULATION share by subtracting the expected noise. E[omega2]
%          ~ 0 under the null, and it may come out slightly NEGATIVE, which is
%          meaningful (groups less spread than chance), not an error.
%
% eta2 is to omega2 as R2 is to adjusted R2. REPORT OMEGA2 -- the claim is
% about preprocessing in general, not about these particular 1758 subjects.
% The bias matters little for .study ((k-1)/(N-1) = 0.024) and a great deal for
% .class (0.167 at k = 8, N = 43).
%
% ----- THREE INTERVALS, AND WHICH ONE TO REPORT --------------------------
% .ci       PERCENTILE bootstrap on eta2. KEPT FOR BACK-COMPATIBILITY ONLY --
%           do not plot it. Resampling subjects within an arm gives every
%           replicate a FRESH unit of sampling noise on each arm mean, which
%           inflates SS_between, so the bootstrap distribution sits ABOVE the
%           point estimate (observed bias +0.023 to +0.030, i.e. about one
%           nullMean). The percentile method assumes the distribution is
%           centred on the estimate; for a bounded upward-biased statistic it
%           never is, so the interval is shifted up and its LOWER bound can sit
%           above the point estimate. That is what made the old error bars look
%           like they floated above the bars.
% .ciBasic  BASIC / PIVOTAL bootstrap on eta2: [2*eta2 - q_hi, 2*eta2 - q_lo].
%           Reflecting about the estimate cancels the shift. Use this when the
%           homoscedasticity assumption below is violated.
% .ciExact  Exact interval from inverting the NONCENTRAL F (Steiger 2004),
%           mapping the noncentrality lambda -> lambda/(lambda+N). That ratio
%           IS the population variance share, so .ciExact is an interval for
%           OMEGA2, not for the sample eta2 -- pair it with .omega2. It assumes
%           equal within-group variance, which the RAW stage violates by six
%           orders of magnitude (min/max within-arm variance ratio 4.1e6); use
%           .ciBasic for that stage.
%
% Also attached: a PERMUTATION NULL for eta2, and PAIRED bootstrap CIs on the
% stage-to-stage decreases in omega2 (all stages come from the same subjects,
% so their estimates are dependent and the difference must be taken within a
% replicate).
%
% Resampling unit matches the ANOVA unit: subjects within arm for .study, arms
% within class for .class.
%
% Inputs
%   Q    1 x nPipe struct array from qc_pipeline_metrics
%   cfg  from nps_study_config (uses .Group_labels, .nInterv)
%
% Options
%   'Metric'  qc field to analyse (default 'gm')
%   'NBoot'   bootstrap replicates (default 2000)
%   'NPerm'   permutation replicates for the nulls (default 2000)
%   'Alpha'   CI level (default 0.05 -> 95% interval)
%   'Names'   stage names
%   'Seed'    RNG seed (default 7; uses a private stream)
%   'Verbose' default true
%
% Output R
%   .study / .class, each with
%       .eta2, .omega2      1 x nPipe point estimates
%       .ci                 2 x nPipe PERCENTILE CI on eta2 (biased, legacy)
%       .ciBasic            2 x nPipe pivotal CI on eta2
%       .ciExact            2 x nPipe noncentral-F CI, pairs with .omega2
%       .boot, .bootOmega   NBoot x nPipe replicates
%       .nullEta2           NPerm x nPipe permutation null eta2
%       .pPerm              1 x nPipe permutation p (eta2 > null)
%       .nullMean           expected eta2 under the null, (k-1)/(N-1)
%       .df1 .df2           ANOVA degrees of freedom
%       .delta              pairwise decreases in OMEGA2: from/to, dOmega2, CI, p
%   .nBoot .nPerm .metric .names .nSubj .nArm .nClass
%
% See also QC_PIPELINE_METRICS, RUN_QC_MEAN_STATS, PLOTETA2BARS.

p = inputParser;
addParameter(p,'Metric','gm',@(x)ischar(x)||isstring(x));
addParameter(p,'NBoot',2000,@(x)isnumeric(x)&&isscalar(x)&&x>=100);
addParameter(p,'NPerm',2000,@(x)isnumeric(x)&&isscalar(x)&&x>=100);
addParameter(p,'Alpha',0.05,@(x)isnumeric(x)&&isscalar(x)&&x>0&&x<1);
addParameter(p,'Names',{'raw','L2-rescaled','WM/CSF-normalized'},@iscellstr);
addParameter(p,'Seed',7,@(x)isnumeric(x)&&isscalar(x));
addParameter(p,'Verbose',true,@islogical);
parse(p,varargin{:});
met = char(p.Results.Metric); nB = p.Results.NBoot; nPm = p.Results.NPerm;
al = p.Results.Alpha; vb = p.Results.Verbose;
rs = RandStream('twister','Seed',p.Results.Seed);   % private, leaves global RNG alone

nP = numel(Q);
names = p.Results.Names;
if numel(names) < nP
    names = arrayfun(@(i)sprintf('pipe%d',i),1:nP,'UniformOutput',false);
end
names = names(1:nP);

% ---- stack the per-subject readout: rows = subjects, cols = stages ----
% All stages share subjects and order (same voxel cells, same arms), asserted.
nA = cfg.nInterv;
assert(isfield(Q(1),met), 'run_eta2_bootstrap: no metric "%s"', met);
nTot = sum(cellfun(@numel, Q(1).(met)));
Y = nan(nTot, nP); armOf = nan(nTot, 1);
for r = 1:nP
    assert(isfield(Q(r),met), 'run_eta2_bootstrap: no metric "%s"', met);
    g = Q(r).(met); g = g(:)';
    assert(numel(g)==nA, 'run_eta2_bootstrap: stage %d has %d arms, expected %d', ...
        r, numel(g), nA);
    assert(sum(cellfun(@numel,g))==nTot, ...
        ['run_eta2_bootstrap: stage %d has %d subject rows but stage 1 has %d. ' ...
         'The paired bootstrap requires identical rows.'], ...
        r, sum(cellfun(@numel,g)), nTot);
    col = nan(nTot,1); a = nan(nTot,1); c = 0;
    for i = 1:nA
        v = g{i}(:); k = numel(v);
        col(c+1:c+k) = v; a(c+1:c+k) = i; c = c + k;
    end
    if r==1, armOf = a; end
    assert(isequal(a, armOf), ...
        ['run_eta2_bootstrap: stage %d has a different arm layout than stage 1. ' ...
         'The paired bootstrap requires identical rows.'], r);
    Y(:,r) = col;
end
ok = all(isfinite(Y),2);
Y = Y(ok,:); armOf = armOf(ok);
N = size(Y,1);

clsOf = findgroups(categorical(cellstr(string(cfg.Group_labels(:)))));
clsOf = clsOf(:);

% =====================================================================
% Q1: STUDY -- subject-level eta2, resampling subjects within arm
% =====================================================================
armIdx = accumarray(armOf, (1:N)', [nA 1], @(ix){ix});
kS = numel(unique(armOf));              % arms that actually carry data
[e0, o0] = deal(nan(1,nP));
for r = 1:nP, [e0(r), o0(r)] = eta2_omega2(Y(:,r), armOf, nA); end

bootS = nan(nB, nP); bootSo = nan(nB, nP);
for b = 1:nB
    ix = resample_within(armIdx, rs);
    aa = armOf(ix);
    for r = 1:nP
        [bootS(b,r), bootSo(b,r)] = eta2_omega2(Y(ix,r), aa, nA);
    end
end

nullS = nan(nPm, nP);
for b = 1:nPm
    aa = armOf(randperm(rs, N));        % break the arm structure entirely
    for r = 1:nP, nullS(b,r) = eta2_omega2(Y(:,r), aa, nA); end
end

R.study = pack(e0, o0, bootS, bootSo, nullS, al, (kS-1)/(N-1), names, kS-1, N-kS);

% =====================================================================
% Q2: CLASS -- arm-level eta2, resampling ARMS within class
% =====================================================================
M = nan(nA, nP);                        % arm means, per stage
for r = 1:nP
    M(:,r) = accumarray(armOf, Y(:,r), [nA 1], @mean);
end
nC = numel(unique(clsOf));
clsIdx = accumarray(clsOf, (1:nA)', [nC 1], @(ix){ix});
[e0c, o0c] = deal(nan(1,nP));
for r = 1:nP, [e0c(r), o0c(r)] = eta2_omega2(M(:,r), clsOf, nC); end

bootC = nan(nB, nP); bootCo = nan(nB, nP);
for b = 1:nB
    ix = resample_within(clsIdx, rs);
    cc = clsOf(ix);
    for r = 1:nP
        [bootC(b,r), bootCo(b,r)] = eta2_omega2(M(ix,r), cc, nC);
    end
end

nullC = nan(nPm, nP);
for b = 1:nPm
    cc = clsOf(randperm(rs, nA));       % shuffle class labels across arms
    for r = 1:nP, nullC(b,r) = eta2_omega2(M(:,r), cc, nC); end
end

R.class = pack(e0c, o0c, bootC, bootCo, nullC, al, (nC-1)/(nA-1), names, nC-1, nA-nC);

R.nBoot = nB; R.nPerm = nPm; R.metric = met; R.names = names;
R.nSubj = N; R.nArm = nA; R.nClass = nC;

if vb, report(R); end
end

% =========================================================================
function [e, om] = eta2_omega2(y, grp, k)
% One-way variance decomposition, closed form (no anova1 call: this runs
% thousands of times). eta2 = SSB/SST; omega2 removes the (k-1)*MSW bias.
n   = accumarray(grp, 1, [k 1]);
sm  = accumarray(grp, y, [k 1]);
use = n > 0;
gm  = sum(sm(use)) / sum(n(use));
mg  = sm(use) ./ n(use);
ssb = sum(n(use) .* (mg - gm).^2);
sst = sum((y - gm).^2);
e   = ssb / sst;
if nargout > 1
    kk  = sum(use); df2 = numel(y) - kk;
    if df2 > 0
        msw = (sst - ssb) / df2;
        om  = (ssb - (kk-1)*msw) / (sst + msw);
    else
        om = NaN;
    end
end
end

function ix = resample_within(groupIdx, rs)
% Resample WITH REPLACEMENT inside each group, keeping group sizes fixed.
ix = cell(numel(groupIdx),1);
for g = 1:numel(groupIdx)
    src = groupIdx{g};
    if isempty(src), ix{g} = src; continue; end
    ix{g} = src(randi(rs, numel(src), numel(src), 1));
end
ix = vertcat(ix{:});
end

function ci = eta2_ci_ncf(e, df1, df2, alpha)
% Exact CI for the POPULATION variance share, by inverting the noncentral F
% (Steiger 2004). Find the noncentralities that place the observed F at the
% alpha/2 and 1-alpha/2 tails, then map lambda -> lambda/(lambda+N). Pair the
% result with omega2: lambda/(lambda+N) is the population quantity omega2
% estimates, NOT the sample eta2.
ci = [NaN NaN];
if ~isfinite(e) || e <= 0, ci = [0 0]; return; end
if e >= 1, ci = [1 1]; return; end
F = (e/df1) / ((1-e)/df2);
N = df1 + df2 + 1;
try
    lamU = fzero(@(L) ncfcdf(F, df1, df2, max(L,0)) - alpha/2, [0 1e7]);
    if ncfcdf(F, df1, df2, 0) < 1 - alpha/2
        lamL = 0;                        % F is not large enough; bound is 0
    else
        lamL = fzero(@(L) ncfcdf(F, df1, df2, max(L,0)) - (1-alpha/2), [0 1e7]);
    end
    ci = [lamL/(lamL+N), lamU/(lamU+N)];
catch
    % leave NaN -- plotEta2Bars falls back to the pivotal interval
end
end

function S = pack(e0, om0, boot, bootOm, null, al, nullMean, names, df1, df2)
nP = numel(e0);
S.eta2 = e0; S.omega2 = om0;
S.boot = boot; S.bootOmega = bootOm; S.nullEta2 = null;
S.df1 = df1; S.df2 = df2;

% prctile on an nBoot x nPipe matrix already returns 2 x nPipe (percentiles down
% the rows). Transposing and reshaping it re-linearized column-major and
% interleaved the bounds across stages, which showed up as CIs whose upper bound
% sat below the lower.
q = prctile(boot, 100*[al/2, 1-al/2]);
S.ci = q;                                        % legacy percentile, biased up
assert(all(S.ci(2,:) >= S.ci(1,:)), 'pack: CI bounds came out inverted');

% Pivotal/basic: reflect the bootstrap about the point estimate, which cancels
% the upward shift the percentile method inherits. Floor at 0 -- a variance
% share cannot be negative, and the reflection can push the lower bound under.
S.ciBasic = [max(0, 2*e0 - q(2,:)); min(1, 2*e0 - q(1,:))];

% Exact, for omega2
S.ciExact = nan(2, nP);
for r = 1:nP
    S.ciExact(:,r) = eta2_ci_ncf(e0(r), df1, df2, al)';
end

S.nullMean = nullMean;
S.pPerm = nan(1,nP);
for r = 1:nP
    S.pPerm(r) = (1 + sum(null(:,r) >= e0(r))) / (1 + size(null,1));
end

% pairwise decreases in OMEGA2, paired across stages within each replicate
nPair = nP*(nP-1)/2;
from = nan(nPair,1); to = from; d = from; lo = from; hi = from; pv = from;
c = 0;
for a = 1:nP-1
    for b = a+1:nP
        c = c + 1;
        dd = bootOm(:,a) - bootOm(:,b);
        from(c) = a; to(c) = b;
        d(c)  = om0(a) - om0(b);
        qq = prctile(dd, 100*[al/2, 1-al/2]);
        lo(c) = qq(1); hi(c) = qq(2);
        % two-sided bootstrap p: how often the difference crosses zero
        pv(c) = 2*min(mean(dd<=0), mean(dd>=0));
    end
end
S.delta = table(string(names(from))', string(names(to))', d, lo, hi, ...
    max(pv, 1/size(boot,1)), ...
    'VariableNames', {'from','to','dOmega2','ciLo','ciHi','p'});
end

function report(R)
sec = {'study','class'};
ttl = {sprintf('STUDY (subject-level, %d arms, resampling subjects within arm)', R.nArm), ...
       sprintf('CLASS (arm-level, n=%d arms, %d classes, resampling arms within class)', R.nArm, R.nClass)};
for s = 1:2
    S = R.(sec{s});
    fprintf('\n===== variance share for %s =====\n', ttl{s});
    fprintf('F(%d,%d); eta2 null expectation = %.3f  (= (k-1)/(N-1); NOT zero -- omega2 removes it)\n', ...
        S.df1, S.df2, S.nullMean);
    fprintf('%-20s %8s %9s %18s %18s %10s\n', ...
        'stage','eta2','omega2','95% CI (exact)','95% CI (pivotal)','p (perm)');
    for r = 1:numel(S.eta2)
        fprintf('%-20s %8.4f %9.4f   [%6.4f %6.4f]   [%6.4f %6.4f] %10.4g\n', ...
            R.names{r}, S.eta2(r), S.omega2(r), ...
            S.ciExact(1,r), S.ciExact(2,r), ...
            S.ciBasic(1,r), S.ciBasic(2,r), S.pPerm(r));
    end
    fprintf('paired decreases in omega2 (same resample evaluated at both stages):\n');
    D = S.delta;
    for i = 1:height(D)
        star = ''; if D.p(i) < .05, star = ' *'; end
        fprintf('  %-18s -> %-18s  d = %+.3f  [%+.3f %+.3f]  p = %.4f%s\n', ...
            D.from(i), D.to(i), D.dOmega2(i), D.ciLo(i), D.ciHi(i), D.p(i), star);
    end
end
end
