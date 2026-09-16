function C = class_glm_count_null(armMean, cfg, varargin)
% CLASS_GLM_COUNT_NULL  Does anything survive p<0.01 / p<0.001, really?
%
%   C = class_glm_count_null(armMean, cfg, 'ArmMask', COV.armMask, ...
%                            'Mask', COV.gmIdx)
%   C = class_glm_count_null(..., 'Alphas', [0.05 0.01 0.001], 'NPerm', 500)
%
% Counts, per class, how many voxels pass an uncorrected p threshold, and
% compares that count to its PERMUTATION null (class labels shuffled across
% arms) rather than to the analytic a*nVox.
%
% WHY THE ANALYTIC EXPECTATION IS NOT ENOUGH HERE. The observed counts sit far
% above a*nVox -- at p<0.001, 21x for Social, 17x for Remifentanil, 15x for
% Control -- which looks like overwhelming signal. But the excess tracks the
% Welch df, not the effect size: those three classes have median df 3.0, 2.2 and
% 2.4 (3 arms each), while Placebo and Placebo+C at df 16-18 show only 2.3-2.8x
% and are the classes with the most arms. A t approximation at df ~2 has a
% badly mis-estimated tail, so "p < 0.001" there is not a 1-in-1000 event. The
% only way to know what the count SHOULD be is to generate it under the null
% with the same statistic, the same df, and the same 3-arm degeneracy -- which
% is what this does.
%
% Read C.p as: the fraction of permutations whose suprathreshold count for that
% class matched or exceeded the observed one. If it is not small, the observed
% count is what this design produces from noise.
%
% Inputs / Options are as run_class_glm ('ArmMask', 'Mask', 'MinArms', 'Seed'),
% plus
%   'Alphas'  uncorrected p thresholds to test (default [0.05 0.01 0.001])
%   'NPerm'   permutations (default 500; each recomputes t AND its df, so this
%             is slower per permutation than run_class_glm's max-statistic null)
%
% Output C
%   .obs       nClass x nAlpha observed suprathreshold voxel counts
%   .null      nPerm x nClass x nAlpha null counts
%   .p         nClass x nAlpha permutation p for the count
%   .nullMed   nClass x nAlpha median null count -- what noise alone gives
%   .expected  nClass x nAlpha analytic a * nTested, for contrast
%   .ratioObs  obs ./ expected      .ratioNull  nullMed ./ expected
%   .table     tidy long-form (class x alpha) version of all of the above
%   .alphas .classNames .nTested .nPerm
%
% See also RUN_CLASS_GLM, CLASS_STATS.

p = inputParser;
addParameter(p,'ArmMask',[],@(x)isempty(x)||islogical(x)||isnumeric(x));
addParameter(p,'Mask',[],@(x)isempty(x)||islogical(x)||isnumeric(x));
addParameter(p,'MinArms',3,@(x)isnumeric(x)&&isscalar(x)&&x>=2);
addParameter(p,'Alphas',[0.05 0.01 0.001],@(x)isnumeric(x)&&all(x>0&x<1));
addParameter(p,'NPerm',500,@(x)isnumeric(x)&&isscalar(x)&&x>=50);
addParameter(p,'Seed',23,@(x)isnumeric(x)&&isscalar(x));
addParameter(p,'Verbose',true,@islogical);
parse(p,varargin{:});
vb = p.Results.Verbose; minA = p.Results.MinArms;
al = reshape(sort(p.Results.Alphas, 'descend'), 1, []); nAl = numel(al);

M = double(armMean); [nV, nA] = size(M);
assert(nA == cfg.nInterv, 'class_glm_count_null: %d arms, expected %d', nA, cfg.nInterv);

W = p.Results.ArmMask; if isempty(W), W = true(nV,nA); end
W = double(logical(W));
keep = p.Results.Mask; if isempty(keep), keep = true(nV,1); end
W(~logical(keep(:)), :) = 0;

[gIdx, gNames] = findgroups(categorical(cellstr(string(cfg.Group_labels(:)))));
gNames = cellstr(gNames); nC = numel(gNames);

TOT = struct('N', sum(W,2), 'S1', sum(M.*W,2), 'S2', sum((M.^2).*W,2));

counts = @(O) suprathreshold(O, al);

O = class_stats(M, W, gIdx(:)', nC, minA, TOT, true);
obs = counts(O);
nTested = sum(isfinite(O.t), 1)';

rs = RandStream('twister','Seed',p.Results.Seed);
nPerm = p.Results.NPerm;
null = nan(nPerm, nC, nAl);
tp = tic;
for b = 1:nPerm
    P = class_stats(M, W, gIdx(randperm(rs, nA))', nC, minA, TOT, true);
    null(b,:,:) = counts(P);
    if vb && mod(b, max(1,round(nPerm/10))) == 0
        fprintf('  perm %4d/%d (%.0f s)\n', b, nPerm, toc(tp));
    end
end

C = struct();
C.obs = obs; C.null = null; C.alphas = al; C.classNames = {gNames};
C.classNames = gNames; C.nTested = nTested; C.nPerm = nPerm;
C.nullMed = squeeze(median(null, 1));
if nAl == 1, C.nullMed = C.nullMed(:); end
C.p = nan(nC, nAl);
for c = 1:nC
    for k = 1:nAl
        C.p(c,k) = (1 + sum(null(:,c,k) >= obs(c,k))) / (1 + nPerm);
    end
end
C.expected  = nTested * al;
C.ratioObs  = obs ./ C.expected;
C.ratioNull = C.nullMed ./ C.expected;

% tidy long-form table, one row per class x alpha, for the CSV
rows = cell(numel(C.classNames)*nAl, 1); r = 0;
for c = 1:numel(C.classNames)
    for k = 1:nAl
        r = r + 1;
        rows{r} = table(string(C.classNames{c}), al(k), nTested(c), obs(c,k), ...
            C.nullMed(c,k), C.expected(c,k), C.ratioObs(c,k), C.ratioNull(c,k), ...
            C.p(c,k), 'VariableNames', {'class','alpha','nTested','observed', ...
            'nullMedian','analyticExpected','ratioObs','ratioNull','pPerm'});
    end
end
C.table = vertcat(rows{:});

if vb, report(C); end
end

% =========================================================================
function n = suprathreshold(O, al)
% Voxel counts passing each uncorrected p threshold, using each voxel's OWN
% Welch df -- the same rule applied to observed and permuted labels alike.
nC = size(O.t,2); n = nan(nC, numel(al));
for c = 1:nC
    t = O.t(:,c); d = O.df(:,c);
    ok = isfinite(t) & isfinite(d) & d > 0;
    pv = 2 * tcdf(-abs(t(ok)), d(ok));
    for k = 1:numel(al), n(c,k) = sum(pv < al(k)); end
end
end

function report(C)
fprintf('\n===== suprathreshold counts vs PERMUTATION null (%d perms) =====\n', C.nPerm);
fprintf('obs/exp uses the analytic alpha*nVox; null/exp is what noise gives.\n');
fprintf('If null/exp ~ obs/exp, the apparent enrichment is miscalibration.\n\n');
for k = 1:numel(C.alphas)
    fprintf('--- p < %g ---\n', C.alphas(k));
    fprintf('%-14s %9s %9s %9s %8s %8s %8s\n', ...
        'class','observed','null med','expected','obs/exp','null/exp','p_perm');
    for c = 1:numel(C.classNames)
        star = ''; if C.p(c,k) < 0.05, star = ' *'; end
        fprintf('%-14s %9d %9.0f %9.0f %7.2fx %7.2fx %8.3f%s\n', ...
            C.classNames{c}, C.obs(c,k), C.nullMed(c,k), C.expected(c,k), ...
            C.ratioObs(c,k), C.ratioNull(c,k), C.p(c,k), star);
    end
    fprintf('\n');
end
end
