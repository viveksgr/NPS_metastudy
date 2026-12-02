function res = ica_coupling_pr(datamat_path, varargin)
% ICA_COUPLING_PR  Arm-level participation ratios: does the intervention change
% the ORGANISATION of the coupling reconfiguration, not just its size?
%
%   ica_coupling_pr('data/datamat_ica/datamat.mat')
%   ica_coupling_pr(ROI_MAT,'drop',DROP_IC,'names',IC_NAMES)
%
% THE TWO MEASURES. For one arm, C is the K x K correlation among IC loadings
% across its subjects, and Dev = C - Cbar is how that arm's coupling departs
% from the across-arm mean. The participation ratio PR = (sum d^2)^2 / sum d^4
% counts how many things are contributing:
%   PR_edge  over the K(K-1)/2 edge deviations. Range 1..nEdge. Low = the
%            reconfiguration is FOCAL (a few edges move); high = DIFFUSE.
%   PR_eig   over the K eigenvalues of Dev. Range 1..K. Low = ONE coherent
%            mode (a single network-wide rearrangement); high = several
%            independent modes.
%
% PR_EIG IS THE ONE TO REPORT, because it is invariant to the ICA basis: rotate
% the components and every edge changes but the eigenvalues do not. PR_edge is
% a statement about the particular components that happened to come out.
%
% EVERYTHING HERE IS AT THE ARM LEVEL, on purpose. Each arm gets its OWN
% coupling matrix and therefore its own PR, giving 43 genuine observations with
% a real within-class error term. The alternative -- pooling subjects to one
% matrix per class -- gives 8 numbers, no replication, and a DIFFERENT
% estimand: pooling averages the Dev matrices, and PR(mean) is not mean(PR), so
% the pooled value measures the dimensionality of what a class's arms have in
% COMMON while the arm mean measures a typical single acquisition. On this
% dataset the two correlate only r = 0.57 across classes and rank Remifentanil
% 4th vs 1st. The class-level version is in ica_coupling_style; prefer this one.
%
% NO MINIMUM ARM SIZE BY DEFAULT ('minArmN',0). A K x K correlation from n = 10
% is badly determined, so the instinct is to exclude small arms -- but the
% exclusion is not needed here and it costs the inclusiveness: arm size does
% not predict PR (corr(n, PR_eig) = -0.05 over 43 arms), and the effect gets
% STRONGER as noisy arms are dropped (F 3.32 at 43 arms, 4.58 dropping the 3
% smallest, 4.76 at n >= 20), which is what a real effect does and a small-n
% artifact would not. Report all arms and show the trimming as a sensitivity.
%
% THE LAPLACIAN ROUTE ('laplacian',true) IS A SENSITIVITY CHECK, NOT AN
% ALTERNATIVE, and it is off by default for a specific reason. Building a graph
% Laplacian needs non-negative weights, and the three defensible ways to get
% them from correlations give the SAME measure an F between 0.80 and 4.06:
%     |r|              PR of (L_a - Lbar)  F = 0.80  (null)
%     (1+r)/2          PR of (L_a - Lbar)  F = 3.92
%     exp(-d^2/2sig^2) PR of (L_a - Lbar)  F = 4.06
% That is a researcher degree of freedom with nothing to arbitrate it, whereas
% Dev in correlation space requires no such choice. The two schemes that work
% also correlate +0.94 and +0.92 with the plain PR_eig, so they are the same
% statistic after a monotone reweighting -- the apparent gain over F = 3.32 is
% best-of-12 selection among near-duplicates, not a finding. Stay in
% correlation space; cite this as a sensitivity analysis.
%
% TWO THINGS THE CHECK DOES ESTABLISH, and they are worth reporting:
%   1. TAKING |r| DESTROYS THE EFFECT (F 0.80, and only r = +0.31 with PR_eig,
%      against +0.92 for the sign-preserving schemes). The result lives in the
%      SIGNED structure -- anticorrelation is not merely weak correlation. Same
%      lesson as the force layout's abs(), now on the statistic not the picture.
%   2. THE ARM'S OWN GRAPH STRUCTURE CARRIES NOTHING; only its DEVIATION does.
%      Fiedler / algebraic connectivity -- the canonical spectral measure of how
%      close a graph is to splitting into modules -- is null under every
%      weighting (F = 1.53-1.63, p = .16-.19), as are PR-of-spectrum and
%      spectral entropy, and so is a PERMANOVA on the whole spectrum. Useful to
%      have ready if a reviewer asks whether modularity was examined spectrally.
%
% ICC IS NOT A SECOND RESULT. For a one-way design ICC = (F-1)/(F+nbar-1), so
% it is the F statistic in different clothing, not independent corroboration.
% It is reported because it is the more useful rendering: a bare p cannot
% separate "no effect" from "too little data", whereas ICC = 0 (equivalently
% F < 1) says the estimated between-class variance component is at or below
% zero -- no hint of an effect rather than a small one that missed the cut.
%
% A NEGATIVE ICC IS NORMAL AND IS REPORTED UNCLAMPED. The parameter
% sigma2_between/(sigma2_between + sigma2_within) cannot be negative, but the
% ANOVA ESTIMATOR of the numerator is a difference of mean squares,
% (MSB - MSW)/nbar, and a difference of two random quantities lands below zero
% about half the time when the truth is zero. Under the null F ~ F(7,35), whose
% median is 0.924, so P(F < 1) = 0.552 -- a negative estimate is the MAJORITY
% outcome with no effect, and the arm-label permutation here reproduces it
% (55.2%% of draws). PR_edge's raw ICC is -0.079 (variance component -0.54) and
% its F sits at the 25th percentile of that null: low, unremarkable, nothing to
% explain. A negative ICC only means something substantive when group members
% genuinely repel -- competition for a fixed total, a forced balance. The one
% such constraint here is that the Dev matrices sum to zero over ARMS, which
% couples arms negatively, but it is class-blind and of order 1/nArm, so it
% cannot produce a within-class deficit specifically. Both the clamped and the
% raw value are printed and saved; clamping is the right point estimate for a
% bounded parameter, but it should never be the only number shown.
%
% COLOURS ARE cl_mat FROM THE DATAMAT, the same per-intervention palette the
% rest of the paper uses, recovered by the sorted-unique-label mapping cl_mat
% was built under. The built-in palette is only a fallback.
%
% THE FIGURE IS ONE BAR PER CLASS, averaged over that class's arms, with the
% individual arms overlaid as dots so the spread the error bar summarises is
% visible and you can see how few acquisitions some classes rest on. Sorted
% descending within each panel, so the two panels do not share an x order.
%
% THE PER-ARM BOOTSTRAP IS STILL COMPUTED even though it no longer draws the
% error bars: it is what makes the variance decomposition below possible, and
% the per-arm intervals stay in ica_coupling_pr_arms.csv.
%
% THE PER-ARM BOOTSTRAP LOOKS ALARMINGLY WIDE AND THAT IS FINE, because it and the
% test measure different variances, and the function decomposes them for you.
% The bootstrap SD says how much ONE arm's PR moves when you resample its
% subjects; the ANOVA's error term is how much arms of the SAME class differ.
% The second contains the first, so
%     var(arm-to-arm, true)  =  var(within class)  -  var(sampling)
% On this dataset sampling accounts for 85%% of the within-class variance of
% PR_eig, leaving a true arm-to-arm SD of only ~0.30 against a between-class SD
% of 0.64 -- so arms of one intervention really are alike once you allow for who
% was scanned, which is what makes the effect detectable from 43 noisy arms. For
% PR_edge the same subtraction leaves a true arm-to-arm SD of ~1.87, LARGER than
% its between-class SD of 1.13: that is ICC = 0 stated as a variance rather than
% as a failed test.
%
% ERROR BARS ARE A WITHIN-ARM SUBJECT BOOTSTRAP: resample that arm's subjects
% with replacement, recompute its C and its PR. So a bar's interval answers
% "how much does this arm's PR depend on which people were scanned", which is
% why small arms visibly have the widest intervals. Cbar is held at its
% observed value during the bootstrap -- resampling one arm would move it by
% about 1/nArm, and letting it move would confound the arm's own variability
% with the reference's.
%
% Name-value options:
%   'drop'      ICs to exclude (default {'IC10'})
%   'names'     per-IC labels indexed by IC number (unused in the figure, kept
%               so the call signature matches the other coupling functions)
%   'minArmN'   smallest arm that gets its own matrix (default 0 = keep all)
%   'nperm'     arm-label permutations for the omnibus (default 5000)
%   'nboot'     within-arm subject bootstraps for the error bars (default 1000)
%   'cilevel'   bootstrap interval, percentile (default 95)
%   'errbar'    error bars on the class bars. 'arm' (default) is +-1 SEM across
%               that class's ARMS -- exactly the variance the F test uses as its
%               error term, so the bar and the test agree. 'boot' is the
%               nonparametric equivalent: a two-stage cluster bootstrap that
%               resamples arms within the class AND subjects within each drawn
%               arm, which is the honest "what would a new set of acquisitions
%               of this intervention give" interval. Both are written to the
%               classes CSV whichever is drawn.
%   'measures'  which panels to draw, from {'D','P','edge'} (default
%               {'D','edge'}). D = reconfiguration dimensionality (PR of the
%               squared eigenvalues of Dev), P = reconfiguration asymmetry,
%               edge = reconfiguration breadth (PR of the squared edge
%               deviations). One name draws a single panel.
%               DO NOT PAIR D WITH P WITHOUT MEANING TO: they correlate -0.977
%               ACROSS CLASS MEANS (-0.82 across arms), so two panels would be
%               the same chart mirrored and would read as two findings. The
%               function warns when a chosen pair exceeds |0.9|. D and edge
%               correlate only -0.27 across arms, and together they are the
%               actual claim: the mode count differs, the edge spread does not.
%   'sort'      'ascend' (default) puts the lowest value first, which for D
%               puts the most coherent interventions first; 'descend'; or
%               'fixed' to order every panel by the FIRST measure, so the
%               classes line up and panels can be compared directly.
%   'laplacian' run the graph-Laplacian sensitivity check (default FALSE; see
%               "THE LAPLACIAN ROUTE" below). Prints only -- it draws nothing
%               and writes outputs/ica_coupling_pr_laplacian.csv.
%   'roi_cells' ROI cache for arm identity (default via ica_roi_cells)
%   'Coverage'/'MinFrac'  passed to ica_roi_cells (defaults 95 / 0.5)
%   'seed'      RNG seed (default 7)
%   'out'       figure stem (default outputs/fig_ica_coupling_pr); save_fig
%               writes .png/.fig/.pdf, plus three CSVs:
%                 ica_coupling_pr_arms.csv    per arm, with bootstrap CI
%                 ica_coupling_pr_classes.csv per class means
%                 ica_coupling_pr_tests.csv   F, p, permutation p, ICC, and the
%                                             leave-one-out robustness
%
% Returns res with .PR_edge .PR_eig (per arm), .tests, .classes, .boot.
%
% See also ICA_COUPLING_STYLE, ICA_EDGE_LMM, ICA_COUPLING_GRAPH.

p = inputParser;
addParameter(p,'drop',{'IC10'});
addParameter(p,'names',{});
addParameter(p,'minArmN',0);
addParameter(p,'nperm',5000);
addParameter(p,'nboot',1000);
addParameter(p,'cilevel',95);
addParameter(p,'errbar','arm',@(x)any(strcmpi(x,{'arm','boot'})));
addParameter(p,'laplacian',false,@islogical);   % OFF: sensitivity check, see the help
addParameter(p,'measures',{'D','edge'});        % which panels to draw; see the help
addParameter(p,'sort','ascend',@(x)any(strcmpi(x,{'ascend','descend','fixed'})));
addParameter(p,'roi_cells','');
addParameter(p,'Coverage',95); addParameter(p,'MinFrac',0.5);
addParameter(p,'seed',7);
addParameter(p,'out',nps_path('outputs/fig_ica_coupling_pr.png'));
parse(p,varargin{:}); cfg = p.Results; rng(cfg.seed);
GRP = {'Cognitive','Conditioning','Control','Mindfulness','Placebo','Placebo_C','Remifentanil','Social'};
nG = numel(GRP);

% ---- components -------------------------------------------------------
D = load(datamat_path,'tbl2','cl_mat'); T = D.tbl2;
allv = T.Properties.VariableNames; ish = startsWith(allv,'IC');
nums = cellfun(@(v) sscanf(v,'IC%d'), allv(ish)); [~,o] = sort(nums);
icv = allv(ish); icv = icv(o); nums = nums(o);
drop = cfg.drop; if ~iscell(drop) && ~isnumeric(drop), drop = {drop}; end
if isnumeric(drop), keep = ~ismember(nums,drop(:)'); else, keep = ~ismember(icv,drop); end
icv = icv(keep); K = numel(icv);
assert(K >= 3, 'ica_coupling_pr: need >= 3 components, have %d', K);

% ---- arm identity -----------------------------------------------------
rc = cfg.roi_cells;
if isempty(rc), rc = ica_roi_cells([], 'Coverage',cfg.Coverage,'MinFrac',cfg.MinFrac); end
SC = load(rc,'contrastCells','Group_labels');
ni = cellfun(@(x) size(x,1), SC.contrastCells(:));
assert(sum(ni)==height(T), 'ica_coupling_pr: ROI cache %d rows, datamat %d', sum(ni), height(T));
arm = repelem((1:numel(ni))', ni);
armLab = strrep(SC.Group_labels(:),'+','_');
[tf, armGiAll] = ismember(armLab, GRP);
assert(all(tf), 'ica_coupling_pr: unknown class label(s): %s', strjoin(armLab(~tf),', '));
[~,gi] = max(T{:,GRP},[],2);
assert(isequal(armGiAll(arm), gi), ...
    'ica_coupling_pr: %d rows disagree between ROI-cache arms and tbl2 classes', ...
    sum(armGiAll(arm) ~= gi));

use = find(ni >= max(cfg.minArmN, K+1));    % a KxK corr needs more rows than columns
if numel(use) < numel(ni)
    fprintf('ica_coupling_pr: %d arm(s) below the size floor excluded\n', numel(ni)-numel(use));
end
nA = numel(use); g = armGiAll(use); nsub = ni(use);
% Loadings are z-scored only. A within-arm correlation is arm-centered by
% construction, and arms nest inside studies, so study-centering would be
% redundant here (it is applied in the functions that pool across arms).
Z = zscore(T{:,icv});

% ---- per-arm coupling and PR ------------------------------------------
Ca = nan(K,K,nA);
for i = 1:nA, Ca(:,:,i) = corr(Z(arm==use(i),:)); end
Cbar = mean(Ca,3,'omitnan');
[prE, prL] = pr_from(Ca, Cbar, K);
prP = asym_from(Ca, Cbar, K);        % reconfiguration asymmetry

% ---- tests ------------------------------------------------------------
nbar = nA/nG;
[pE,tbE] = anova1(prE, g, 'off');
[pL,tbL] = anova1(prL, g, 'off');
FE = tbE{2,5}; FL = tbL{2,5};
iccRawE = (FE-1)/(FE+nbar-1);  iccRawL = (FL-1)/(FL+nbar-1);
iccE = max(0,iccRawE);         iccL = max(0,iccRawL);
% The between-class VARIANCE COMPONENT, which is what actually goes negative.
vcE = (tbE{2,4}-tbE{3,4})/nbar;  vcL = (tbL{2,4}-tbL{3,4})/nbar;
sbE = std(arrayfun(@(k) mean(prE(g==k)),1:nG));
swE = sqrt(mean(arrayfun(@(k) var(prE(g==k)),1:nG)));
sbL = std(arrayfun(@(k) mean(prL(g==k)),1:nG));
swL = sqrt(mean(arrayfun(@(k) var(prL(g==k)),1:nG)));

[pPv,tbP] = anova1(prP, g, 'off'); FP = tbP{2,5};
iccRawP = (FP-1)/(FP+nbar-1); iccP = max(0,iccRawP);
semPv = nan(nG,1);

cE = 0; cL = 0;
for b = 1:cfg.nperm
    gp = g(randperm(nA));
    [~,a1] = anova1(prE,gp,'off'); [~,a2] = anova1(prL,gp,'off');
    cE = cE + (a1{2,5} >= FE); cL = cL + (a2{2,5} >= FL);
end
ppE = (1+cE)/(cfg.nperm+1); ppL = (1+cL)/(cfg.nperm+1);

% ---- robustness -------------------------------------------------------
looA_E = nan(nA,1); looA_L = nan(nA,1);
for i = 1:nA
    m = true(nA,1); m(i) = false;
    looA_E(i) = anova1(prE(m),g(m),'off'); looA_L(i) = anova1(prL(m),g(m),'off');
end
looC_E = nan(nG,1); looC_L = nan(nG,1);
for k = 1:nG
    m = g~=k;
    looC_E(k) = anova1(prE(m),g(m),'off'); looC_L(k) = anova1(prL(m),g(m),'off');
end
[worstCL, wkL] = max(looC_L);
% For a NULL measure the informative summary is the BEST case across drops:
% if even the most favourable class deletion leaves it far from significance,
% the null is not one class away from a result.
[bestCE, wkE] = min(looC_E);

% ---- within-arm subject bootstrap for the error bars ------------------
alpha = (100-cfg.cilevel)/2;
bE = nan(nA,cfg.nboot); bL = nan(nA,cfg.nboot); bP = nan(nA,cfg.nboot);
for i = 1:nA
    Xi = Z(arm==use(i),:); n = size(Xi,1);
    for b = 1:cfg.nboot
        Cb = corr(Xi(randi(n,n,1),:));
        if any(~isfinite(Cb(:))), continue; end
        [e1,l1] = pr_from(Cb, Cbar, K);
        bE(i,b) = e1; bL(i,b) = l1; bP(i,b) = asym_from(Cb, Cbar, K);
    end
end
ciE = [prctile(bE,alpha,2) prctile(bE,100-alpha,2)];
ciL = [prctile(bL,alpha,2) prctile(bL,100-alpha,2)];
bsdE = std(bE,0,2,'omitnan'); bsdL = std(bL,0,2,'omitnan');

% Variance decomposition. The within-class variance the ANOVA uses as its error
% term already CONTAINS the subject-sampling variance the bootstrap measures, so
% subtracting leaves what is genuinely arm-to-arm. Negative means sampling alone
% accounts for all of it.
sampE = median(bsdE)^2; sampL = median(bsdL)^2;
trueE = swE^2 - sampE;  trueL = swL^2 - sampL;
fracE = min(1, sampE/max(swE^2,eps)); fracL = min(1, sampL/max(swL^2,eps));

% ---- class means and their error bars ---------------------------------
% The bar is a class mean over ARMS (unweighted: one acquisition, one vote),
% and the interval is the uncertainty of that mean. The SEM across arms is the
% F test's own error term, so it and the test cannot disagree.
semE = nan(nG,1); semL = nan(nG,1);
bcE  = nan(nG,2); bcL  = nan(nG,2);
for k = 1:nG
    ii = find(g==k); nk_ = numel(ii);
    semE(k) = std(prE(ii))/sqrt(nk_);
    semL(k) = std(prL(ii))/sqrt(nk_);
    semPv(k) = std(prP(ii))/sqrt(nk_);
    % Two-stage cluster bootstrap: resample this class's ARMS with replacement,
    % then that arm's SUBJECTS with replacement. Propagates both sources.
    bE2 = nan(cfg.nboot,1); bL2 = nan(cfg.nboot,1);
    for b = 1:cfg.nboot
        pick = ii(randi(nk_, nk_, 1));
        e2 = nan(nk_,1); l2 = nan(nk_,1);
        for t = 1:nk_
            Xi = Z(arm==use(pick(t)),:); nn = size(Xi,1);
            Cbt = corr(Xi(randi(nn,nn,1),:));
            if any(~isfinite(Cbt(:))), continue; end
            [e2(t), l2(t)] = pr_from(Cbt, Cbar, K);
        end
        bE2(b) = mean(e2,'omitnan'); bL2(b) = mean(l2,'omitnan');
    end
    bcE(k,:) = [prctile(bE2,alpha) prctile(bE2,100-alpha)];
    bcL(k,:) = [prctile(bL2,alpha) prctile(bL2,100-alpha)];
end

% ---- report -----------------------------------------------------------
fprintf('\n== arm-level participation ratios (%d arms, %d components) ==\n', nA, K);
fprintf('%-9s %7s %6s %9s %9s %8s %10s %10s\n', ...
    'measure','F','df2','p','perm p','ICC','betweenSD','withinSD');
fprintf('%-9s %7.2f %6d %9.4f %9.4f %8.3f %10.2f %10.2f\n', ...
    'PR_edge', FE, tbE{3,3}, pE, ppE, iccE, sbE, swE);
fprintf('%-9s %7.2f %6d %9.4f %9.4f %8.3f %10.2f %10.2f\n', ...
    'PR_eig',  FL, tbL{3,3}, pL, ppL, iccL, sbL, swL);
% Report the UNCLAMPED estimate too. Printing only the clamped 0 invites the
% reading "exactly zero, precisely measured", when the honest statement is "at
% or below zero".
fprintf('  unclamped ICC: PR_edge %+.4f, PR_eig %+.4f', iccRawE, iccRawL);
fprintf('   | between-class variance component: %+.4f, %+.4f\n', vcE, vcL);
fprintf('  (ICC = (F-1)/(F+nbar-1) with nbar = %.2f -- the same statistic as F,\n', nbar);
fprintf('   reported as an effect size; ICC 0 means F < 1, i.e. no hint of an effect)\n');
fprintf('\nvariance decomposition (within-class = subject sampling + true arm-to-arm):\n');
fprintf('%-9s %12s %12s %15s %12s\n','measure','withinSD','bootSD','sampling share','trueArmSD');
fprintf('%-9s %12.2f %12.2f %14.0f%% %12.2f\n','PR_edge', swE, median(bsdE), 100*fracE, sqrt(max(trueE,0)));
fprintf('%-9s %12.2f %12.2f %14.0f%% %12.2f\n','PR_eig',  swL, median(bsdL), 100*fracL, sqrt(max(trueL,0)));
fprintf(['  compare trueArmSD with betweenSD: PR_edge %.2f vs %.2f (noise wins -> ICC 0), ' ...
    'PR_eig %.2f vs %.2f (signal wins)\n'], ...
    sqrt(max(trueE,0)), sbE, sqrt(max(trueL,0)), sbL);

fprintf('\n  robustness, PR_eig : leave-one-arm-out p <= %.4f; leave-one-class-out p <= %.4f (%s)\n', ...
    max(looA_L), worstCL, GRP{wkL});
fprintf('  robustness, PR_edge: leave-one-arm-out p >= %.4f; leave-one-class-out p >= %.4f (%s)\n', ...
    min(looA_E), bestCE, GRP{wkE});

fprintf('  P (asymmetry): F(%g,%g) = %.2f, p = %.4f, ICC = %.3f', ...
    tbP{2,3}, tbP{3,3}, FP, pPv, iccP);
fprintf('  -- but r = %.3f with D across arms, so it is D re-expressed\n', corr(prP,prL));

fprintf('\nper-class arm means:\n%-14s %5s %10s %10s %10s\n','class','nArm','PR_edge','PR_eig','P');
mE = nan(nG,1); mL = nan(nG,1); nk = nan(nG,1);
for k = 1:nG
    m = g==k; nk(k)=sum(m); mE(k)=mean(prE(m)); mL(k)=mean(prL(m));
    fprintf('%-14s %5d %10.2f %10.2f %10.3f\n', GRP{k}, nk(k), mE(k), mL(k), mean(prP(m)));
end

% ---- OPTIONAL: graph-Laplacian sensitivity check -----------------------
if cfg.laplacian
    schemes = {'absR','shift','gauss'};
    dall = [];
    for i = 1:nA
        Dd = sqrt(max(2*(1-Ca(:,:,i)),0)); dall = [dall; Dd(triu(true(K),1))]; %#ok<AGROW>
    end
    sig = median(dall);
    fprintf('\n=== Laplacian sensitivity (normalized L = I - D^-1/2 W D^-1/2) ===\n');
    fprintf('  Gaussian kernel sigma = median distance = %.3f\n', sig);
    fprintf('  reference, PR_eig on Dev in correlation space: F = %.2f, p = %.4f\n', FL, pL);
    fprintf('%-7s %-12s %8s %9s %9s %11s\n','weights','measure','F','p','ICCraw','r vs PR_eig');
    Lrows = {};
    for sIdx = 1:3
        sch = schemes{sIdx};
        Lall = nan(K,K,nA); SPc = nan(nA,K);
        for i = 1:nA
            C = (Ca(:,:,i)+Ca(:,:,i)')/2;
            switch sch
                case 'absR',  W = abs(C);
                case 'shift', W = (1+C)/2;
                case 'gauss', Dd = sqrt(max(2*(1-C),0)); W = exp(-(Dd.^2)/(2*sig^2));
            end
            W(1:K+1:end) = 0; dgv = sum(W,2); dgv(dgv<=0) = eps;
            Lm = eye(K) - (dgv.^-0.5).*W.*(dgv.^-0.5)';
            Lm = (Lm+Lm')/2; Lall(:,:,i) = Lm; SPc(i,:) = sort(eig(Lm))';
        end
        Lbar = mean(Lall,3);
        fied = SPc(:,2);
        prS = nan(nA,1); entv = nan(nA,1); prD = nan(nA,1);
        for i = 1:nA
            lamv = SPc(i,2:end)';
            prS(i)  = sum(lamv)^2/sum(lamv.^2);
            qv = lamv/sum(lamv); entv(i) = -sum(qv.*log(qv));
            Dv2 = Lall(:,:,i)-Lbar; Dv2 = (Dv2+Dv2')/2; l2 = eig(Dv2);
            prD(i) = sum(l2.^2)^2/sum(l2.^4);
        end
        MS = [fied prS entv prD];
        nmv = {'fiedler','PRspec','specEnt','PRdev_L'};
        for j = 1:4
            [ppv,tbv] = anova1(MS(:,j), g, 'off'); Fv = tbv{2,5};
            fprintf('%-7s %-12s %8.2f %9.4f %9.3f %11.3f\n', sch, nmv{j}, Fv, ppv, ...
                (Fv-1)/(Fv+nbar-1), corr(MS(:,j), prL));
            Lrows(end+1,:) = {sch, nmv{j}, Fv, ppv, (Fv-1)/(Fv+nbar-1), corr(MS(:,j), prL)}; %#ok<AGROW>
        end
    end
    fprintf(['  READ AS A SENSITIVITY CHECK. The same measure spans F = %.2f to %.2f across\n' ...
             '  weightings, and the schemes that work correlate ~0.9 with plain PR_eig, so\n' ...
             '  they are it after a reweighting. |r| killing the effect is the real finding.\n'], ...
        min(cell2mat(Lrows(:,3))), max(cell2mat(Lrows(:,3))));
    save_stats(table(string(Lrows(:,1)), string(Lrows(:,2)), cell2mat(Lrows(:,3)), ...
        cell2mat(Lrows(:,4)), cell2mat(Lrows(:,5)), cell2mat(Lrows(:,6)), ...
        'VariableNames',{'weights','measure','F','p','ICC_unclamped','r_vs_PR_eig'}), ...
        'outputs/ica_coupling_pr_laplacian.csv');
end

% ---- figure -----------------------------------------------------------
% Class colours come from cl_mat in the datamat, so every figure in the paper
% uses the same colour for the same intervention. cl_mat's rows were assigned
% against unique(Group_labels), which is sorted, so the mapping is recovered
% the same way rather than assumed -- if the class set ever changes, this
% follows it instead of silently mis-colouring.
cmap = class_colors();                       % fallback
if isfield(D,'cl_mat') && ~isempty(D.cl_mat)
    ugStd = strrep(unique(SC.Group_labels(:)), '+', '_');
    [okc, rowOf] = ismember(GRP, ugStd);
    if all(okc) && max(rowOf) <= size(D.cl_mat,1)
        cmap = D.cl_mat(rowOf,:);
    else
        warning('ica_coupling_pr:clmat', ...
            ['cl_mat does not cover every class (%d of %d matched, %d rows), ' ...
             'falling back to the built-in palette.'], sum(okc), nG, size(D.cl_mat,1));
    end
end
mP = arrayfun(@(k) mean(prP(g==k)), (1:nG)');
bcParm = [prctile(bP,alpha,2) prctile(bP,100-alpha,2)];
bcPc = nan(nG,2);
for k = 1:nG, ii = find(g==k); bcPc(k,:) = [mean(bcParm(ii,1)) mean(bcParm(ii,2))]; end

useBoot = strcmpi(cfg.errbar,'boot');
MEAS = struct( ...
 'D',    struct('arm',prL,'mean',mL,'sem',semL,  'boot',bcL, 'F',FL,'p',pL, 'icc',iccL, ...
   'ttl',sprintf('D  reconfiguration dimensionality   (1..%d modes)',K), ...
   'dir','coherent  \leftarrow                              \rightarrow  fragmented'), ...
 'P',    struct('arm',prP,'mean',mP,'sem',semPv,'boot',bcPc,'F',FP,'p',pPv,'icc',iccP, ...
   'ttl','P  reconfiguration asymmetry   (-1 .. +1)', ...
   'dir','decreases concentrated  \leftarrow      \rightarrow  increases concentrated'), ...
 'edge', struct('arm',prE,'mean',mE,'sem',semE,  'boot',bcE, 'F',FE,'p',pE, 'icc',iccE, ...
   'ttl',sprintf('B  reconfiguration breadth   (1..%d edges)',K*(K-1)/2), ...
   'dir','focal  \leftarrow                                    \rightarrow  diffuse'));

mnames = cfg.measures; if ~iscell(mnames), mnames = {mnames}; end
bad = ~ismember(mnames, fieldnames(MEAS));
if any(bad)
    error('ica_coupling_pr: unknown measure(s) %s (use D, P or edge)', strjoin(mnames(bad),', '));
end
nPan = numel(mnames);

% Warn when two panels would be the same chart twice.
if nPan == 2
    rcm = corr(MEAS.(mnames{1}).mean, MEAS.(mnames{2}).mean);
    if abs(rcm) > 0.9
        warning('ica_coupling_pr:redundantPanels', ...
            ['%s and %s correlate %+.3f across CLASS MEANS -- the two panels are the ' ...
             'same chart (mirrored if negative) and will read as two findings. Use a ' ...
             'single panel, or pair with ''edge''.'], mnames{1}, mnames{2}, rcm);
    end
end

if strcmpi(cfg.sort,'fixed'), fixOrd = sortOrder(MEAS.(mnames{1}).mean,'ascend');
else, fixOrd = []; end
figure('Position',[40 60 max(700,660*nPan) 560],'Color','w');
for qq = 1:nPan
    M0 = MEAS.(mnames{qq});
    if useBoot
        lo = M0.boot(:,1); hi = M0.boot(:,2);
        eb = sprintf('%g%% cluster bootstrap', cfg.cilevel);
    else
        lo = M0.mean - M0.sem; hi = M0.mean + M0.sem;
        eb = '\pm1 SEM across arms';
    end
    if isempty(fixOrd), ordq = sortOrder(M0.mean, cfg.sort); else, ordq = fixOrd; end
    panel(subplot(1,nPan,qq), M0.mean, [lo hi], M0.arm, g, cmap, GRP, ordq, M0.dir, ...
        M0.ttl, sprintf('F(%g,%g) = %.2f, p = %.4f, ICC = %.2f   |   bars %s', ...
            tbL{2,3}, tbL{3,3}, M0.F, M0.p, M0.icc, eb));
end
save_fig(cfg.out);

% ---- stats out --------------------------------------------------------
save_stats(table(use(:), string(GRP(g(:))'), nsub(:), prE(:), ciE(:,1), ciE(:,2), bsdE(:), ...
    prL(:), ciL(:,1), ciL(:,2), bsdL(:), prP(:), bcParm(:,1), bcParm(:,2), ...
    'VariableNames',{'arm','Class','nSubj','PR_edge','PR_edge_lo','PR_edge_hi','PR_edge_bootSD', ...
                     'PR_eig','PR_eig_lo','PR_eig_hi','PR_eig_bootSD', ...
                     'P_asym','P_asym_lo','P_asym_hi'}), ...
    'outputs/ica_coupling_pr_arms.csv');
save_stats(table(string(GRP(:)), nk, mE, semE, bcE(:,1), bcE(:,2), ...
    mL, semL, bcL(:,1), bcL(:,2), looC_E, looC_L, ...
    'VariableNames',{'Class','nArm','PR_edge','PR_edge_sem','PR_edge_bootLo','PR_edge_bootHi', ...
                     'PR_eig','PR_eig_sem','PR_eig_bootLo','PR_eig_bootHi', ...
                     'p_edge_without','p_eig_without'}), ...
    'outputs/ica_coupling_pr_classes.csv');
save_stats(table(["PR_edge";"PR_eig"], [FE;FL], [tbE{2,3};tbL{2,3}], [tbE{3,3};tbL{3,3}], ...
    [pE;pL], [ppE;ppL], [iccE;iccL], [sbE;sbL], [swE;swL], ...
    [max(looA_E);max(looA_L)], [max(looC_E);max(looC_L)], repmat(nA,2,1), ...
    [median(bsdE);median(bsdL)], [sqrt(max(trueE,0));sqrt(max(trueL,0))], [fracE;fracL], ...
    [iccRawE;iccRawL], [vcE;vcL], ...
    'VariableNames',{'measure','F','df1','df2','p','p_perm','ICC','betweenSD','withinSD', ...
                     'p_worst_drop1arm','p_worst_drop1class','nArm', ...
                     'bootSD','trueArmSD','samplingShare','ICC_unclamped','varComp_between'}), ...
    'outputs/ica_coupling_pr_tests.csv');

res = struct('arms',use(:),'class',{GRP(g(:))'},'nSubj',nsub(:), ...
    'PR_edge',prE(:),'PR_eig',prL(:),'ci_edge',ciE,'ci_eig',ciL, ...
    'F',[FE;FL],'p',[pE;pL],'p_perm',[ppE;ppL],'ICC',[iccE;iccL], ...
    'ICC_unclamped',[iccRawE;iccRawL],'varComp_between',[vcE;vcL], ...
    'loo_arm',[looA_E looA_L],'loo_class',[looC_E looC_L], ...
    'classMean',[mE mL],'Cbar',Cbar, ...
    'bootSD',[bsdE bsdL],'trueArmSD',[sqrt(max(trueE,0)) sqrt(max(trueL,0))], ...
    'samplingShare',[fracE fracL]);
end


% =========================================================================
function [e, l] = pr_from(Ca, Cbar, K)
% PR over edges and over eigenvalues of Dev = C - Cbar, for one matrix or a stack.
    nA = size(Ca,3); e = nan(nA,1); l = nan(nA,1); iu = triu(true(K),1);
    for i = 1:nA
        Dv = Ca(:,:,i) - Cbar; Dv = (Dv+Dv')/2;
        d = Dv(iu);
        e(i) = sum(d.^2)^2 / sum(d.^4);
        lam = eig(Dv);
        l(i) = sum(lam.^2)^2 / sum(lam.^4);
    end
end

function C = class_colors()
% Okabe-Ito, which stays distinguishable for the common colour deficiencies.
C = [  0 114 178;    % Cognitive     blue
     230 159   0;    % Conditioning  orange
     110 110 110;    % Control       grey
       0 158 115;    % Mindfulness   green
     213  94   0;    % Placebo       vermillion
     204 121 167;    % Placebo_C     purple
      86 180 233;    % Remifentanil  sky
     220 200  60] / 255;  % Social    yellow
end

function panel(ax, m, ci, yArm, g, cmap, GRP, ord, dirlab, ttl, sub)
    ms = m(ord); cis = ci(ord,:);
    hold(ax,'on');
    for i = 1:numel(ms)
        bar(ax, i, ms(i), 0.72, 'FaceColor', cmap(ord(i),:), ...
            'EdgeColor',[0.25 0.25 0.25], 'LineWidth',0.4);
    end
    errorbar(ax, 1:numel(ms), ms, ms-cis(:,1), cis(:,2)-ms, 'k', ...
        'linestyle','none','LineWidth',1.0,'CapSize',7);
    rng(11);   % jitter only; nothing statistical depends on it
    for i = 1:numel(ms)
        yi = yArm(g==ord(i));
        plot(ax, i + (rand(numel(yi),1)-0.5)*0.30, yi, 'o', 'MarkerSize',3.6, ...
            'MarkerFaceColor',[1 1 1], 'MarkerEdgeColor',[0.2 0.2 0.2], 'LineWidth',0.5);
    end
    yline(ax, mean(yArm), '--', 'Color',[0.4 0.4 0.4], 'LineWidth',1);
    xlim(ax,[0.4 numel(ms)+0.6]);
    set(ax,'XTick',1:numel(ms),'XTickLabel',GRP(ord),'XTickLabelRotation',35, ...
        'TickLabelInterpreter','none','FontSize',9,'Box','on');
    % Which end is which, since low is the notable end for D and readers assume
    % the opposite.
    xlabel(ax, dirlab, 'FontSize',8.5, 'Color',[0.3 0.3 0.3]);
    title(ax, {ttl, sub}, 'FontSize',10.5,'FontWeight','bold');
    try, ax.Toolbar.Visible='off'; catch, end
end

function ord = sortOrder(m, how)
    if strcmpi(how,'descend'), [~,ord] = sort(m,'descend');
    else,                      [~,ord] = sort(m,'ascend'); end
    ord = ord(:);
end

function a = asym_from(Ca, Cbar, K)
% Reconfiguration asymmetry. Dev has trace 0, so sum(lambda) = 0 ALWAYS and a
% net gain or loss of coupling is impossible -- this measures how the same
% total magnitude is split. a > 0: increases concentrated in a few strong
% modes while decreases are spread thinly; a < 0: the reverse.
    nA = size(Ca,3); a = nan(nA,1);
    for i = 1:nA
        Dv = Ca(:,:,i) - Cbar; Dv = (Dv+Dv')/2; lam = eig(Dv);
        a(i) = (sum(lam(lam>0).^2) - sum(lam(lam<0).^2)) / sum(lam.^2);
    end
end
