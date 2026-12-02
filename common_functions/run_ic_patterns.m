function R = run_ic_patterns(varargin)
% RUN_IC_PATTERNS  Signed component x class effect-size map (the LDA "pattern").
%
% The companion to run_decode_per_ic. That one asks "can this component ALONE
% classify?", which is a stringent bar and throws away both the multivariate
% structure and the SIGN. This one asks the interpretive question instead:
% along each component, how far apart are the classes, and in which direction?
%
% WHY A PLAIN MEAN DIFFERENCE IS THE RIGHT STATISTIC HERE
%   The textbook way to read a discriminant function is structure coefficients
%   (correlations between each variable and the discriminant score); the
%   neuroimaging way is a Haufe-transformed pattern A = Sigma_x * w. Those are
%   the same object, since cov(x, Xw) = Sigma_x*w -- structure coefficients are
%   just A normalized per variable. And for two classes w ~ Sigma_w^-1 (m1-m0),
%   so A ~ Sigma_x Sigma_w^-1 (m1-m0), which collapses to (m1-m0) whenever
%   between-class variance is small next to within-class variance.
%
%   Measured on this dataset, across the 9 components and all 28 pairs:
%     Haufe pattern vs univariate Cohen d       median r = 0.999 (min 0.995)
%     Haufe pattern vs structure coefficients   median r = 0.998 (min 0.995)
%     RAW LDA filter vs univariate Cohen d      median r = 0.937 (min 0.768)
%
%   So all three interpretive statistics are interchangeable, and the simplest
%   -- a standardized mean difference per component -- is the faithful one. It
%   needs no classifier, so nothing about it depends on a regularization
%   choice. (The raw FILTER is the one thing not to read: it diverges, and in
%   general a filter can be large for a component carrying no class signal.)
%
% THE STATISTIC
%   For pair (a,b) and component j:  d = (mean_a - mean_b) / pooled SD, on
%   globally standardized components. For class k, the cell is the mean of d
%   over the 7 pairs k takes part in, sign-oriented so POSITIVE = class k sits
%   HIGHER on that component than the interventions it is compared with.
%
%   Sign is the point. Two classes can be equally decodable from a component
%   while moving it in opposite directions, which the accuracy map cannot show.
%
% INFERENCE
%   Arm-level label permutation (see run_decode_study for why arm, not
%   subject). TWO-TAILED, since the statistic is signed. Corrected two ways
%   across the component x class grid: BH-FDR, and a max-statistic FWER built
%   from the joint null of max|d| over the whole grid -- exact under the real
%   dependence between cells, which BH only bounds. Joint nulls are returned.
%
% Usage
%   R = run_ic_patterns();
%   R = run_ic_patterns('N_PERM',5000);
%   plotPerICMatrix(R, 'Component x class pattern', 'CBLabel','Cohen d')
%
% Options
%   'MAT','COORDS','LABELS','N_PERM'(2000),'PERM'('arm'|'subject'),'Q'(0.05),
%   'RNG_SEED'
%
% Returns (named so plotPerICMatrix renders it unchanged)
%   .BAclass  nC x nG signed d, the map            (the plotted statistic)
%   .FLclass  nC x nG mean of the null (~0; a sanity check, not a floor)
%   .Pclass .Qclass .Pfwer .sigClass .sigFWER
%   .Dpair    nC x nPair signed d per pair
%   .ICC .coords .labels .GRP .pairNames .PairI .PairJ
%   .nullClass  nPerm x nC x nG joint null, for re-correction without a re-run
%   .TableClass .TablePair
%
% See also RUN_DECODE_PER_IC, PLOTPERICMATRIX.

p = inputParser;
addParameter(p,'MAT','datamat.mat');
addParameter(p,'COORDS',{});
addParameter(p,'LABELS',{});
addParameter(p,'N_PERM',2000);
addParameter(p,'N_BOOT',0);     % >0: within-arm SUBJECT bootstrap of Dclass
addParameter(p,'PERM','arm');
addParameter(p,'Q',0.05);
addParameter(p,'RNG_SEED',7);
parse(p,varargin{:}); cfg = p.Results; rng(cfg.RNG_SEED);
assert(any(strcmpi(cfg.PERM,{'arm','subject'})), ...
    'run_ic_patterns: PERM must be ''arm'' or ''subject''.');

GRP = nps_group_names(); nG = numel(GRP);
S = load(cfg.MAT); T = S.tbl2;
if isempty(cfg.COORDS)
    [cfg.COORDS, defLab] = ica_kept_coords(T);
    if isempty(cfg.LABELS), cfg.LABELS = defLab; end
end
C = cfg.COORDS; nC = numel(C);
labels = cfg.LABELS; if isempty(labels), labels = repmat({''},1,nC); end

D = T{:,GRP}; [~,gi] = max(D,[],2);
g = categorical(gi,1:nG,GRP); ytrue = string(g);
sid = removecats(categorical(T.StudyID));
Z = zscore(T{:,C});
N = height(T);

[ia,ib] = find(triu(ones(nG),1));
pairNames = arrayfun(@(a,b) sprintf('%s vs %s',GRP{a},GRP{b}), ia, ib, ...
    'UniformOutput',false);

fprintf('=== COMPONENT x CLASS PATTERN (signed Cohen d) | %d components x %d classes ===\n', nC, nG);

Dpair   = pair_d(Z, ytrue, GRP, ia, ib);
Dclass  = to_class_signed(Dpair, ia, ib, nG);

% ---------------- arm-level permutation, two-tailed ----------------
armKey = strcat(string(sid),'__',ytrue);
[~,~,armIdx] = unique(armKey);
armLab = strings(max(armIdx),1);
for a = 1:max(armIdx), armLab(a) = ytrue(find(armIdx==a,1)); end

Pclass = nan(nC,nG); FLclass = nan(nC,nG); Pfwer = nan(nC,nG);
nullC = [];
if cfg.N_PERM > 0
    fprintf('  permutation null (%s-level labels, %d reps, two-tailed)...\n', ...
        lower(cfg.PERM), cfg.N_PERM);
    nullC = nan(cfg.N_PERM, nC, nG);
    for r = 1:cfg.N_PERM
        if strcmpi(cfg.PERM,'arm')
            lp = armLab(randperm(numel(armLab)));
            yp = lp(armIdx);
        else
            yp = ytrue(randperm(N));
        end
        dp = pair_d(Z, yp, GRP, ia, ib);
        nullC(r,:,:) = to_class_signed(dp, ia, ib, nG);
    end
    FLclass = squeeze(mean(nullC,1,'omitnan'));
    for i = 1:nC
        for q = 1:nG
            v = nullC(:,i,q); v = v(~isnan(v));
            if ~isempty(v) && ~isnan(Dclass(i,q))
                Pclass(i,q) = (1+sum(abs(v) >= abs(Dclass(i,q))))/(numel(v)+1);
            end
        end
    end
    % SECONDARY, and it must be STUDENTISED first. Per-cell null SDs differ
    % ~2-fold here (they track component ICC: visual 0.116, acc 0.233), and a
    % max-statistic on the RAW d is set by the widest-null cells, so a
    % narrow-null component can never survive however extreme its own
    % evidence. Taking the max of |d|/SD(null) removes that bias. BH (above)
    % is the primary correction and needs no such fix, because it works on
    % p-values that are already referenced to each cell's own null.
    sdNull = squeeze(std(nullC,0,1,'omitnan'));
    sdNull(sdNull <= 0 | isnan(sdNull)) = Inf;          % such a cell cannot pass
    tObs  = Dclass ./ sdNull;
    tNull = nullC ./ reshape(sdNull,1,nC,nG);
    maxNull = squeeze(max(max(abs(tNull),[],2),[],3));
    maxNull = maxNull(~isnan(maxNull));
    for i = 1:nC
        for q = 1:nG
            if ~isnan(tObs(i,q))
                Pfwer(i,q) = (1+sum(maxNull >= abs(tObs(i,q))))/(numel(maxNull)+1);
            end
        end
    end
end

Qclass = nan(nC,nG); ok = ~isnan(Pclass);
if any(ok(:))
    [~, padj] = fdr_benjhoc(Pclass(ok), cfg.Q);
    Qclass(ok) = padj;
end
sigClass = Qclass <= cfg.Q;
sigFWER  = Pfwer  <= cfg.Q;

% ---------------- within-arm SUBJECT bootstrap of the profile -------------
% Subjects are resampled with replacement WITHIN each arm (arm sizes, and so
% every class's arm composition, preserved), and the whole profile recomputed.
% This is the sampling variability of d due to which subjects were scanned; it
% is NOT the test (the permutation above is), and the two answer different
% questions, so they can disagree in the usual direction.
bootClass = [];
if cfg.N_BOOT > 0
    fprintf('  subject bootstrap within arms (%d reps)...\n', cfg.N_BOOT);
    nArm = max(armIdx);
    rowsByArm = accumarray(armIdx, (1:N)', [nArm 1], @(x){x});
    % group vector matching the arm-ordered resample (the mismatch that bit
    % run_ic_reliability: `pick` is built arm by arm, so it is NOT in the
    % original row order and the labels must be rebuilt alongside it)
    yb = strings(N,1); c = 0;
    for a = 1:nArm
        ra = rowsByArm{a}; na = numel(ra);
        yb(c+1:c+na) = ytrue(ra(1)); c = c + na;   % one class per arm
    end
    bootClass = nan(cfg.N_BOOT, nC, nG);
    for b = 1:cfg.N_BOOT
        pick = zeros(N,1); c = 0;
        for a = 1:nArm
            ra = rowsByArm{a}; na = numel(ra);
            pick(c+1:c+na) = ra(randi(na,na,1)); c = c + na;
        end
        db = pair_d(Z(pick,:), yb, GRP, ia, ib);
        bootClass(b,:,:) = to_class_signed(db, ia, ib, nG);
    end
end

% ---------------- arm-level ICC per component ----------------
arm = removecats(categorical(armKey));
ICC = nan(nC,1);
for i = 1:nC, ICC(i) = icc1(Z(:,i), arm); end

% ---------------- pack ----------------
R = struct();
R.BAclass=Dclass; R.FLclass=FLclass;         % plotPerICMatrix-compatible names
R.Dclass=Dclass;  R.Dpair=Dpair;
R.Pclass=Pclass; R.Qclass=Qclass; R.Pfwer=Pfwer;
R.sigClass=sigClass; R.sigFWER=sigFWER; R.nullClass=nullC; R.bootClass=bootClass;
if cfg.N_PERM > 0, R.sdNull=sdNull; R.tObs=tObs; end   % studentised statistic
R.ICC=ICC; R.coords=C; R.labels=labels; R.GRP=GRP;
R.pairNames=pairNames; R.PairI=ia; R.PairJ=ib; R.cfg=cfg; R.mode='pattern';
R.TableClass = build_table(Dclass, FLclass, Pclass, Qclass, Pfwer, C, labels, ICC, GRP);
R.TablePair  = build_table(Dpair, nan(size(Dpair)), nan(size(Dpair)), ...
                           nan(size(Dpair)), nan(size(Dpair)), C, labels, ICC, pairNames);

% ---------------- report ----------------
fprintf('\nsigned Cohen d: POSITIVE = class sits HIGHER on that component\n');
fprintf('%-6s %-11s %5s |','IC','label','ICC');
for k = 1:nG, fprintf(' %8s', GRP{k}(1:min(8,end))); end
fprintf('\n');
for i = 1:nC
    fprintf('%-6s %-11s %5.3f |', C{i}, labels{i}, ICC(i));
    for k = 1:nG
        % BH is primary, so mark that first; append * when max-t agrees.
        mk = ' ';
        if sigClass(i,k), mk = '+'; if sigFWER(i,k), mk = '*'; end, end
        fprintf(' %+7.3f%s', Dclass(i,k), mk);
    end
    fprintf('\n');
end
fprintf('\n+ = BH-FDR q<=%.2f (PRIMARY)  |  * = studentised max-t FWER (secondary), over %d cells\n', cfg.Q, nC*nG);
fprintf('null means (should be ~0): max |mean| = %.4f\n', max(abs(FLclass(:))));
if cfg.N_PERM > 0
    fprintf('cells surviving BH-FDR       : %d of %d (best q=%.3f)\n', ...
        sum(sigClass(:)), nC*nG, min(Qclass(:)));
    fprintf('cells surviving max-stat FWER: %d of %d (best p=%.3f)\n', ...
        sum(sigFWER(:)), nC*nG, min(Pfwer(:)));
    fprintf('max|d| anywhere in the grid exceeds %.3f in 5%% of permutations\n', ...
        prctile(maxNull,95));
end
end

% ==================== helpers ====================
function Dp = pair_d(Z, ylab, GRP, ia, ib)
% Standardized mean difference per component, for every class pair.
    nC = size(Z,2); nP = numel(ia); Dp = nan(nC,nP);
    ylab = string(ylab);
    m = nan(numel(GRP),nC); v = nan(numel(GRP),nC); n = zeros(numel(GRP),1);
    for k = 1:numel(GRP)
        sel = (ylab==GRP{k}); n(k) = sum(sel);
        if n(k) > 1
            m(k,:) = mean(Z(sel,:),1); v(k,:) = var(Z(sel,:),0,1);
        end
    end
    for q = 1:nP
        a = ia(q); b = ib(q);
        if n(a) < 2 || n(b) < 2, continue; end
        sp = sqrt((v(a,:)*(n(a)-1) + v(b,:)*(n(b)-1))/(n(a)+n(b)-2));
        Dp(:,q) = ((m(a,:)-m(b,:))./max(sp,1e-9))';
    end
end

function M = to_class_signed(Dp, ia, ib, nG)
% Mean over the pairs a class takes part in, sign-oriented so POSITIVE means
% the class sits higher on that component than its comparison classes.
    nC = size(Dp,1); M = nan(nC,nG);
    for k = 1:nG
        s1 = (ia==k); s2 = (ib==k);
        acc = [Dp(:,s1), -Dp(:,s2)];      % flip the pairs where k is second
        M(:,k) = mean(acc,2,'omitnan');
    end
end

function v = icc1(x, grp)
    grp = removecats(categorical(grp));
    [~, tb] = anova1(x, cellstr(grp), 'off');
    Fv = tb{2,5};
    ni = splitapply(@numel, x, findgroups(grp));
    Nn = sum(ni); kk = numel(ni);
    n0 = (Nn - sum(ni.^2)/Nn)/(kk-1);
    v = (Fv-1)/(Fv+n0-1);
end

function Tt = build_table(Dv, FL, P, Q, PF, C, labels, ICC, colNames)
    [nC,nK] = size(Dv);
    comp = repmat(C(:),nK,1);
    lab  = repmat(labels(:),nK,1);
    icc  = repmat(ICC(:),nK,1);
    tgt  = reshape(repmat(colNames(:)',nC,1),[],1);
    Tt = table(comp, lab, icc, tgt, Dv(:), FL(:), P(:), Q(:), PF(:), ...
        'VariableNames',{'Component','Label','ICC','Target','CohenD', ...
                         'NullMean','p_perm','q_FDR','p_FWER'});
end
