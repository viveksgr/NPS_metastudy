function R = run_class_glm(armMean, cfg, varargin)
% RUN_CLASS_GLM  Which voxels separate one intervention class from the others?
%
%   R = run_class_glm(armMean, cfg)
%   R = run_class_glm(armMean, cfg, 'ArmMask', COV.armMask, 'Mask', COV.gmIdx)
%   R = run_class_glm(armMean, cfg, 'NPerm', 0)          % skip the permutation
%
% Second level of a two-stage (summary-statistic) random-effects GLM. Stage 1 is
% the per-arm mean contrast map; this is stage 2: at every voxel, class c's arms
% versus all other arms, as a Welch two-sample t, plus a one-way F across all 8
% classes (the voxelwise analogue of the class eta2).
%
% WHY ARMS AND NOT SUBJECTS. Class varies only BETWEEN arms, so a subject-level
% test borrows 1758 df for what are 43 independent units. That is not a
% hypothetical: the same model on the global GM mean returned p < 0.001 with
% df2 = 1758, and permuting class labels across arms put the real p at 0.139.
% Averaging within arm first and testing across arms IS the random-effects
% model -- it is the standard summary-statistic implementation of it, and it
% gets the right denominator for free where fitlme gets it wrong (and would take
% ~4 h per contrast at 330k voxels).
%
% WHY ARMS AND NOT STUDIES. 5 of the 6 multi-arm studies span more than one
% class (Atlas_2012 is Remifentanil + Placebo, Bingel_2011 is Remifentanil +
% Placebo+C, ...), so averaging to the study would dissolve the very contrast
% being tested. Those 5 are actually the helpful case -- within-study
% comparisons that control study effects outright. Only MPA2 contributes two
% arms to ONE class (both Mindfulness), so Mindfulness's effective n is nearer 3
% than 4; the permutation treats arms as exchangeable and is mildly
% anticonservative for that class alone.
%
% COVERAGE MASKING IS NOT OPTIONAL. At a voxel an arm never imaged, data_cell2
% holds the WM/CSF shift constant, not a contrast: across-subject SD collapses
% (0.04-0.19 vs 0.73-0.86 where covered) but the arm MEAN is nonzero and
% arm-specific. Coverage correlates with class, so leaving those in manufactures
% class differences at field-of-view edges out of pure preprocessing. Pass
% 'ArmMask' and each voxel's test uses only the arms that actually saw it.
%
% POWER IS LOW AND THAT IS THE HONEST PRICE. Class sizes in ARMS are 3 to 11
% (Remifentanil 3, Control 3, Social 3, Conditioning 4, Mindfulness 4,
% Cognitive 7, Placebo 8, Placebo+C 11). Placebo's 665 subjects are 8 pieces of
% evidence, not 665. Expect largely null maps; treat these as qualitative.
%
% Arms are weighted EQUALLY, not by subject count -- consistent with the class
% eta2, and the question is about arms as replicates.
%
% Inputs
%   armMean  nVox x nArm per-arm mean contrast (stage 1)
%   cfg      from nps_study_config (uses .Group_labels, .nInterv)
%
% Options
%   'ArmMask'  nVox x nArm logical coverage mask (default: all true)
%   'Mask'     nVox x 1 logical, voxels to analyse at all (default: all)
%   'MinArms'  a voxel is tested only where BOTH sides have at least this many
%              covering arms (default 3)
%   'NPerm'    permutations for the max-|t| FWE threshold (default 1000; 0 skips)
%   'Alpha'    FDR / FWE level (default 0.05)
%   'Seed'     RNG seed (default 11; private stream)
%   'Verbose'  default true
%
% Output R
%   .t        nVox x nClass Welch t (class vs rest), NaN where untested
%   .df       nVox x nClass Welch-Satterthwaite df
%   .p        nVox x nClass two-sided parametric p
%   .pFDR     nVox x nClass BH-adjusted p, within each class map
%   .tCrit    1 x 1 permutation max-|t| FWE threshold over all voxels+classes
%   .F .pF    nVox x 1 omnibus one-way F across classes, and its p
%   .diff     nVox x nClass mean(class) - mean(rest)
%   .nIn .nOut  nVox x nClass covering-arm counts per side
%   .tested   nVox x nClass logical
%   .classNames .nArmPerClass .alpha .nPerm
%
% See also BUILD_COVERAGE_MAP, RUN_ETA2_BOOTSTRAP, PLOT_CLASS_GLM_MAPS.

p = inputParser;
addParameter(p,'ArmMask',[],@(x)isempty(x)||islogical(x)||isnumeric(x));
addParameter(p,'Mask',[],@(x)isempty(x)||islogical(x)||isnumeric(x));
addParameter(p,'MinArms',3,@(x)isnumeric(x)&&isscalar(x)&&x>=2);
addParameter(p,'NPerm',1000,@(x)isnumeric(x)&&isscalar(x)&&x>=0);
addParameter(p,'Alpha',0.05,@(x)isnumeric(x)&&isscalar(x)&&x>0&&x<1);
addParameter(p,'Seed',11,@(x)isnumeric(x)&&isscalar(x));
addParameter(p,'Verbose',true,@islogical);
parse(p,varargin{:});
vb = p.Results.Verbose; minA = p.Results.MinArms; al = p.Results.Alpha;

M  = double(armMean);
[nV, nA] = size(M);
assert(nA == cfg.nInterv, 'run_class_glm: armMean has %d arms, expected %d', ...
    nA, cfg.nInterv);

W = p.Results.ArmMask;
if isempty(W), W = true(nV, nA); end
assert(isequal(size(W), [nV nA]), ...
    'run_class_glm: ArmMask is %s, expected %s', mat2str(size(W)), mat2str([nV nA]));
W = double(logical(W));

keep = p.Results.Mask;
if isempty(keep), keep = true(nV,1); end
keep = logical(keep(:));
W(~keep, :) = 0;                     % outside the mask nothing is tested

[gIdx, gNames] = findgroups(categorical(cellstr(string(cfg.Group_labels(:)))));
gNames = cellstr(gNames); nC = numel(gNames);
nArmPerClass = accumarray(gIdx(:), 1, [nC 1])';

% Guard the degenerate-but-silent case: a class with fewer arms than MinArms can
% never be tested anywhere, and would otherwise come back as an all-NaN map with
% no explanation.
thin = find(nArmPerClass < minA);
if ~isempty(thin)
    warning('run_class_glm:thinClass', ...
        'class(es) %s have < MinArms (%d) arms and will be untested everywhere', ...
        strjoin(gNames(thin), ', '), minA);
end

% ---- masked totals, computed ONCE ----
% Every "class vs rest" split needs the complement's stats, and recomputing them
% over ~40 columns per class per permutation was the entire cost of this
% function. They are derivable by subtraction from the totals, so each class
% only ever touches its own 3-11 columns.
TOT = struct();
TOT.N  = sum(W, 2);
TOT.S1 = sum(M .* W, 2);
TOT.S2 = sum((M.^2) .* W, 2);

% ---- observed statistics ----
O = class_stats(M, W, gIdx(:)', nC, minA, TOT, true);
t = O.t; dfv = O.df; diff_ = O.diff; nIn = O.nIn; nOut = O.nOut;
F = O.F; tested = isfinite(t);

% ---- p, and BH within each class map ----
pv = nan(nV, nC);
pv(tested) = 2 * tcdf(-abs(t(tested)), dfv(tested));
pFDR = nan(nV, nC);
for c = 1:nC
    ix = find(tested(:,c));
    if isempty(ix), continue; end
    pFDR(ix,c) = bh_adjust(pv(ix,c));
end
okF = isfinite(F);
pF = nan(nV,1);
pF(okF) = 1 - fcdf(F(okF), O.df1(okF), O.df2(okF));

% ---- permutation nulls ----
% THREE statistics, because |t| turns out to be unusable here. With 3-arm
% classes the within-class SD can collapse 10-100x below typical by chance, and
% |t| explodes: the null max-|t| has MEDIAN 14.7, so a threshold that controls
% FWE sits above 20 and nothing real can reach it. The mean DIFFERENCE has no
% such failure mode and is in interpretable contrast units, so it is what the
% maps are thresholded on. The omnibus F pools within-class variance across all
% 8 classes (35 df) and is well behaved, but is calibrated here too rather than
% trusted parametrically.
tCrit = NaN; dCrit = NaN; fCrit = NaN;
nullMax = []; nullMaxD = []; nullMaxF = [];
nPerm = p.Results.NPerm;
if nPerm > 0
    rs = RandStream('twister','Seed',p.Results.Seed);
    nullMax = nan(nPerm,1); nullMaxD = nan(nPerm,1); nullMaxF = nan(nPerm,1);
    tp = tic;
    for b = 1:nPerm
        P = class_stats(M, W, gIdx(randperm(rs, nA))', nC, minA, TOT, false);
        nullMax(b)  = max(abs(P.t(:)),    [], 'omitnan');
        nullMaxD(b) = max(abs(P.diff(:)), [], 'omitnan');
        nullMaxF(b) = max(P.F,            [], 'omitnan');
        if vb && mod(b, max(1,round(nPerm/10))) == 0
            fprintf('  perm %4d/%d (%.0f s)\n', b, nPerm, toc(tp));
        end
    end
    q = 100*(1-al);
    tCrit = prctile(nullMax, q);
    dCrit = prctile(nullMaxD, q);
    fCrit = prctile(nullMaxF, q);
end

R = struct('t',t,'df',dfv,'p',pv,'pFDR',pFDR,'diff',diff_, ...
    'nIn',nIn,'nOut',nOut,'tested',tested,'F',F,'pF',pF, ...
    'tCrit',tCrit,'dCrit',dCrit,'fCrit',fCrit, ...
    'nullMax',nullMax,'nullMaxD',nullMaxD,'nullMaxF',nullMaxF, ...
    'classNames',{gNames},'nArmPerClass',nArmPerClass, ...
    'alpha',al,'nPerm',nPerm,'minArms',minA);

if vb, report(R); end
end

% =========================================================================
function q = bh_adjust(pv)
% Benjamini-Hochberg step-up adjusted p-values.
pv = pv(:); n = numel(pv);
[s, o] = sort(pv);
q = s .* n ./ (1:n)';
q = min(1, flipud(cummin(flipud(q))));
out = nan(n,1); out(o) = q; q = out;
end

function report(R)
nC = numel(R.classNames);
fprintf('\n===== class GLM (arm level, %d arms, %d classes) =====\n', ...
    sum(R.nArmPerClass), nC);
fprintf('unit = arm; arms weighted equally; coverage-masked per voxel\n');
if ~isnan(R.dCrit)
    fprintf(['permutation FWE thresholds (%d perms, alpha %.2f):\n' ...
             '   |mean difference| > %.4f   <-- what the maps use\n' ...
             '   omnibus F         > %.3f\n' ...
             '   |t|               > %.2f   <-- UNUSABLE, null median %.1f; with\n' ...
             '                                  3-arm classes the within-class SD\n' ...
             '                                  collapses and |t| explodes\n'], ...
        R.nPerm, R.alpha, R.dCrit, R.fCrit, R.tCrit, median(R.nullMax));
end
fprintf('%-14s %5s %10s %10s %10s %8s\n', ...
    'class','arms','vox tested','max |diff|','FWE(diff)','max |t|');
for c = 1:nC
    dc = abs(R.diff(:,c)); ok = isfinite(dc);
    nd = 0; if ~isnan(R.dCrit), nd = sum(dc > R.dCrit); end
    tc = abs(R.t(:,c));
    fprintf('%-14s %5d %10d %10.4f %10d %8.2f\n', ...
        R.classNames{c}, R.nArmPerClass(c), sum(ok), max([dc(ok); 0]), nd, ...
        max([tc(isfinite(tc)); 0]));
end
okF = isfinite(R.F);
nfw = 0; if ~isnan(R.fCrit), nfw = sum(R.F > R.fCrit); end
fprintf('omnibus F: %d tested, max %.2f, %d > FWE, %d with p<%.2f uncorrected (%.1f%%)\n', ...
    sum(okF), max([R.F(okF); 0]), nfw, sum(R.pF < R.alpha), R.alpha, ...
    100*sum(R.pF < R.alpha)/max(sum(okF),1));
end
