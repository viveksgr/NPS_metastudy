function O = class_stats(M, W, gIdx, nC, minA, TOT, wantDF)
% CLASS_STATS  Per-class contrast statistics for one labelling. Shared kernel.
%
%   O = class_stats(M, W, gIdx, nC, minA, TOT, wantDF)
%
% Factored out of run_class_glm so the permutation paths (run_class_glm's own
% max-statistic null and class_glm_count_null's suprathreshold-count null) apply
% the IDENTICAL computation to shuffled labels as to the observed ones. When this
% lived as a local function, any count-based null would have had to duplicate it,
% and a drift between the two would invalidate the calibration silently.
%
% Inputs
%   M       nVox x nArm arm-mean maps
%   W       nVox x nArm 0/1 coverage mask (already intersected with any
%           analysis mask -- rows outside it must be all-zero)
%   gIdx    1 x nArm class index per arm (permute THIS for a null)
%   nC      number of classes
%   minA    minimum covering arms per side for a voxel to be tested
%   TOT     struct of masked totals over ALL arms: .N, .S1, .S2. Precomputed
%           once by the caller; the complement of each class is obtained by
%           subtraction, which is what makes the permutations affordable.
%   wantDF  compute Welch-Satterthwaite df (skip it in permutations that only
%           need the statistics)
%
% Output O: .t .df .diff .nIn .nOut .F .df1 .df2
%
% See also RUN_CLASS_GLM, CLASS_GLM_COUNT_NULL.

nV = size(M,1);
[t, diff_, nIn, nOut] = deal(nan(nV, nC));
dfv = [];
if wantDF, dfv = nan(nV, nC); end

% per-class masked counts and sums, reused by both the contrasts and the F
n = zeros(nV,nC); s1 = zeros(nV,nC); s2 = zeros(nV,nC);
for c = 1:nC
    ix = (gIdx == c);
    Wc = W(:,ix); Mc = M(:,ix);
    n(:,c)  = sum(Wc, 2);
    s1(:,c) = sum(Mc .* Wc, 2);
    s2(:,c) = sum((Mc.^2) .* Wc, 2);
end

for c = 1:nC
    n1 = n(:,c);          n0 = TOT.N  - n1;
    a1 = s1(:,c);         a0 = TOT.S1 - a1;
    b1 = s2(:,c);         b0 = TOT.S2 - b1;

    m1 = a1 ./ n1;                    m0 = a0 ./ n0;
    v1 = (b1 - n1.*m1.^2) ./ max(n1-1,1);
    v0 = (b0 - n0.*m0.^2) ./ max(n0-1,1);
    v1(n1 < 2) = NaN; v0(n0 < 2) = NaN;
    v1(v1 < 0) = 0;   v0(v0 < 0) = 0;      % catastrophic-cancellation guard

    e1 = v1./n1; e0 = v0./n0; se2 = e1 + e0;
    ok = n1 >= minA & n0 >= minA & se2 > 0 & isfinite(se2);

    tt = nan(nV,1);
    tt(ok) = (m1(ok) - m0(ok)) ./ sqrt(se2(ok));
    t(:,c) = tt;
    dd = nan(nV,1); dd(ok) = m1(ok) - m0(ok);
    diff_(:,c) = dd;                        % NaN where untested, so the
    nIn(:,c) = n1; nOut(:,c) = n0;          % permutation maxima ignore it
    if wantDF
        d = nan(nV,1);
        d(ok) = (e1(ok)+e0(ok)).^2 ./ (e1(ok).^2./(n1(ok)-1) + e0(ok).^2./(n0(ok)-1));
        dfv(:,c) = d;   %#ok<AGROW>  (preallocated above when wantDF)
    end
end

% ---- omnibus one-way F across classes ----
use = n > 0;
kk  = sum(use, 2);
N   = TOT.N;
gm  = TOT.S1 ./ N;
mg  = s1 ./ n;                              % NaN/Inf where n==0, masked by use
ssb = sum(n .* (mg - gm).^2 .* use, 2, 'omitnan');
sst = TOT.S2 - N .* gm.^2;
ssw = sst - ssb;
df1 = kk - 1; df2 = N - kk;
F = nan(nV,1);
okF = df1 > 0 & df2 > 0 & ssw > 0 & kk == nC & all(n >= minA | n == 0, 2);
F(okF) = (ssb(okF)./df1(okF)) ./ (ssw(okF)./df2(okF));

O = struct('t',t,'df',dfv,'diff',diff_,'nIn',nIn,'nOut',nOut, ...
    'F',F,'df1',df1,'df2',df2);
end

