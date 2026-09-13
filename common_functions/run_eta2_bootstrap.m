function R = run_eta2_bootstrap(Q, cfg, varargin)
% RUN_ETA2_BOOTSTRAP  How much variance does study / intervention class explain?
%
%   R = run_eta2_bootstrap(Q, cfg)
%   R = run_eta2_bootstrap(Q, cfg, 'NBoot',5000,'NPerm',5000,'Metric','gm')
%
% eta2 = SS_between / SS_total from a one-way ANOVA -- the share of variance
% explained by group membership -- computed at each preprocessing stage, twice:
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
% Two references are attached because eta2 alone misleads here:
%   - a PERMUTATION NULL, because eta2 is biased up by (k-1)/(n-1): 0.024 for
%     study, but 0.167 for class. A class eta2 of 0.18 is essentially noise.
%     omega2 (the analytic bias correction) is returned alongside.
%   - PAIRED bootstrap CIs on the stage-to-stage decreases, since all stages are
%     computed from the same subjects and their estimates are dependent.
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
%   'Alpha'   CI level (default 0.05 -> 95% percentile CI)
%   'Names'   stage names
%   'Seed'    RNG seed (default 7; uses a private stream)
%   'Verbose' default true
%
% Output R
%   .study / .class, each with
%       .eta2, .omega2      1 x nPipe point estimates
%       .ci                 2 x nPipe percentile CI on eta2
%       .boot               NBoot x nPipe replicate eta2
%       .nullEta2           NPerm x nPipe permutation null eta2
%       .pPerm              1 x nPipe permutation p (eta2 > null)
%       .nullMean           expected eta2 under the null, (k-1)/(n-1)
%       .delta              pairwise decreases: table of from/to, dEta2, CI, p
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
[e0, o0] = deal(nan(1,nP));
for r = 1:nP, [e0(r), o0(r)] = eta2_omega2(Y(:,r), armOf, nA); end

bootS = nan(nB, nP);
for b = 1:nB
    ix = resample_within(armIdx, rs);
    aa = armOf(ix);
    for r = 1:nP, bootS(b,r) = eta2_omega2(Y(ix,r), aa, nA); end
end

nullS = nan(nPm, nP);
for b = 1:nPm
    aa = armOf(randperm(rs, N));        % break the arm structure entirely
    for r = 1:nP, nullS(b,r) = eta2_omega2(Y(:,r), aa, nA); end
end

R.study = pack(e0, o0, bootS, nullS, al, (nA-1)/(N-1), names);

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

bootC = nan(nB, nP);
for b = 1:nB
    ix = resample_within(clsIdx, rs);
    cc = clsOf(ix);
    for r = 1:nP, bootC(b,r) = eta2_omega2(M(ix,r), cc, nC); end
end

nullC = nan(nPm, nP);
for b = 1:nPm
    cc = clsOf(randperm(rs, nA));       % shuffle class labels across arms
    for r = 1:nP, nullC(b,r) = eta2_omega2(M(:,r), cc, nC); end
end

R.class = pack(e0c, o0c, bootC, nullC, al, (nC-1)/(nA-1), names);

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

function S = pack(e0, om0, boot, null, al, nullMean, names)
nP = numel(e0);
S.eta2 = e0; S.omega2 = om0; S.boot = boot; S.nullEta2 = null;
% prctile on an nBoot x nPipe matrix already returns 2 x nPipe (percentiles down
% the rows). Transposing and reshaping it re-linearized column-major and
% interleaved the bounds across stages, which showed up as CIs whose upper bound
% sat below the lower.
S.ci = prctile(boot, 100*[al/2, 1-al/2]);
assert(all(S.ci(2,:) >= S.ci(1,:)), 'pack: CI bounds came out inverted');
S.nullMean = nullMean;
S.pPerm = nan(1,nP);
for r = 1:nP
    S.pPerm(r) = (1 + sum(null(:,r) >= e0(r))) / (1 + size(null,1));
end
% pairwise decreases, paired across stages within each replicate
nPair = nP*(nP-1)/2;
from = nan(nPair,1); to = from; d = from; lo = from; hi = from; pv = from;
c = 0;
for a = 1:nP-1
    for b = a+1:nP
        c = c + 1;
        dd = boot(:,a) - boot(:,b);
        from(c) = a; to(c) = b;
        d(c)  = e0(a) - e0(b);
        q = prctile(dd, 100*[al/2, 1-al/2]);
        lo(c) = q(1); hi(c) = q(2);
        % two-sided bootstrap p: how often the difference crosses zero
        pv(c) = 2*min(mean(dd<=0), mean(dd>=0));
    end
end
S.delta = table(string(names(from))', string(names(to))', d, lo, hi, ...
    max(pv, 1/size(boot,1)), ...
    'VariableNames', {'from','to','dEta2','ciLo','ciHi','p'});
end

function report(R)
sec = {'study','class'};
ttl = {sprintf('STUDY (subject-level, %d arms, resampling subjects within arm)', R.nArm), ...
       sprintf('CLASS (arm-level, n=%d arms, %d classes, resampling arms within class)', R.nArm, R.nClass)};
for s = 1:2
    S = R.(sec{s});
    fprintf('\n===== eta2 for %s =====\n', ttl{s});
    fprintf('null expectation E[eta2] = %.3f   (= (k-1)/(N-1); NOT zero)\n', S.nullMean);
    fprintf('%-20s %8s %16s %9s %10s %10s\n', ...
        'stage','eta2','95% CI','omega2','null mean','p (perm)');
    for r = 1:numel(S.eta2)
        fprintf('%-20s %8.3f  [%.3f %.3f] %9.3f %10.3f %10.4f\n', R.names{r}, ...
            S.eta2(r), S.ci(1,r), S.ci(2,r), S.omega2(r), ...
            mean(S.nullEta2(:,r)), S.pPerm(r));
    end
    fprintf('paired decreases (same resample evaluated at both stages):\n');
    D = S.delta;
    for i = 1:height(D)
        star = ''; if D.p(i) < .05, star = ' *'; end
        fprintf('  %-18s -> %-18s  d = %+.3f  [%+.3f %+.3f]  p = %.4f%s\n', ...
            D.from(i), D.to(i), D.dEta2(i), D.ciLo(i), D.ciHi(i), D.p(i), star);
    end
end
end
