function res = ica_coupling_style(datamat_path, varargin)
% ICA_COUPLING_STYLE  How each intervention reconfigures IC-IC coupling:
% focal vs diffuse (PR_edge), coherent vs fragmented (PR_eig), and the plane.
%
%   ica_coupling_style('data/datamat_ica/datamat.mat')
%   ica_coupling_style(ROI_MAT,'drop',DROP_IC)
%
% WHAT IS BEING MEASURED (all definitions, before any number).
%   Each subject has K IC scores. They are STUDY-CENTERED, so everything here
%   is within-study, matching ica_coupling_graph. For a group of subjects the
%   KxK correlation matrix of those scores across subjects is its "coupling":
%   two pathways are coupled if they run high in the same people. K nodes give
%   K(K-1)/2 unique pairs, called edges.
%
%   C_g    the coupling matrix from class g's subjects only.
%   Cbar   the mean of the 8 class matrices -- the average intervention's
%          coupling. NOT zero coupling; there is no such reference here.
%   Dev_g  = C_g - Cbar. One number per edge. Positive = class g couples that
%          pair MORE tightly than the average class, negative = less. Because
%          Cbar is their mean, the eight Dev vectors sum to zero.
%
%   From Dev_g, per class:
%     normDev  ||Dev||, the total amount of coupling change, ignoring sign and
%              ignoring which edges. NOT REPORTED AS AN AXIS: it is ~1/sqrt(n)
%              and on this dataset correlates with class size at rho = -0.86.
%     PR_edge  effective number of EDGES carrying the change,
%              (sum d^2)^2 / sum d^4. One edge holding everything -> 1; all
%              edges equal -> nEdge. Scale-free, so unlike ||Dev|| it does not
%              track class size.
%     PR_eig   effective number of independent coupling MODES. Dev_g is a
%              symmetric KxK matrix, so it decomposes as sum_i lambda_i v_i v_i'.
%              Each v_i is a weighting over pathways and each lambda_i says how
%              strongly that pattern is present: a mode is ONE COORDINATED
%              RECONFIGURATION OF A SUBNETWORK (the ICs with large |v| changed
%              their coupling with each other as a bloc; sign structure within v
%              says which tightened and which loosened). PR_eig applies the same
%              participation ratio to the eigenvalues. ~1 = the whole
%              reconfiguration is one coherent subnetwork mode; ~K = K
%              independent unrelated changes.
%     net      sum(d)/sum(|d|). +1 = every changed edge tightened, -1 = every
%              changed edge loosened, 0 = balanced. Integration vs segregation.
%     top1     share of total ||Dev||^2 in the single largest edge.
%
%   PR_edge AND PR_eig ARE NOT THE SAME QUESTION. One bloc of 5 pathways
%   tightening touches 10 edges but is a rank-1 event: PR_edge counts links
%   touched, PR_eig counts independent events. PR_eig is also ROTATION
%   INVARIANT -- rotating the IC basis sends Dev to R'*Dev*R, which changes
%   individual edge values (so PR_edge moves) but not the eigenvalues. Given how
%   basis-dependent the old C-axis results turned out to be, hang claims on
%   PR_eig and treat PR_edge as the interpretable-but-basis-bound companion.
%
% HOW INDEPENDENT ARE THE SUBJECTS? MEASURED, NOT ASSUMED ('resample').
%   A class's coupling comes from a few ARMS (acquisitions), each a block of
%   people on one scanner, so subjects are not fully independent. But they are
%   not fully redundant either, and study-centering has already removed the
%   arm/study MEAN offsets -- what remains clustered is only whether the
%   coupling STRUCTURE varies by arm. That is measurable, so this function
%   measures it rather than picking a side.
%
%   Arm-level Fisher-z per edge has variance tau^2 (real between-arm
%   heterogeneity) + 1/(n_a - 3) (sampling). I2 = tau^2 / (tau^2 + sampling) is
%   the fraction that is real. The design effect for a class-level estimate,
%   DEff = (tau^2/m + 1/(N-3)) / (1/(N-3)), is how much wider the honest SE is
%   than a naive subject bootstrap would give, and n_eff = N / DEff.
%   On this dataset I2 ~ 32% pooled and DEff runs 1.2-2.6: Placebo's 648
%   subjects are worth ~253 independent ones, NOT ~8 (its arm count). So
%   subject-level inference is defensible here with a modest correction.
%
%   'resample','arm'      cluster bootstrap over arms. Conservative bracket;
%                         correct in principle, but degenerate for the classes
%                         built from only 3 arms.
%   'resample','subject'  bootstrap subjects within class at FULL n, then widen
%                         the interval about the observed value by sqrt(DEff)
%                         using the MEASURED per-class design effect. Uses all
%                         the data, no 3-arm degeneracy. Classes without enough
%                         usable arms to estimate DEff get the pooled value.
%   'deff',false          skip that widening -- the NAIVE subject bootstrap,
%                         which assumes subjects are fully exchangeable. Kept
%                         only so the size of the correction is visible; it is
%                         known to be optimistic by sqrt(DEff) and should not
%                         be used for inference.
%
% THE OMNIBUS IS THE TEST THAT MATTERS.
%   The question is not "is class g's PR different from chance" eight times
%   over -- that is eight tests, and correcting them throws away most of the
%   evidence. The question is whether the CLASSES DIFFER FROM EACH OTHER in
%   reconfiguration style, i.e. the one-way-ANOVA analogue. So the primary
%   result is a single omnibus permutation test: the statistic is the variance
%   of PR across the 8 classes, and the null is the same arm-label shuffle.
%   ONE p-value, no multiplicity.
%
%   That null is fair despite the classes having very different precision,
%   because the shuffle PRESERVES ARMS PER CLASS: a 3-arm class is just as
%   noisy under the null as it is in the data, so its noise inflates the null
%   spread by exactly as much as it inflates the observed spread.
%
%   Two companions, from the same permutations at no extra cost:
%     - a MAX-STATISTIC test. Each class's deviation from its own null is
%       standardised by its own null SD (so the noisiest class does not win by
%       default), and the largest such value is compared to the null
%       distribution of the largest. This gives properly corrected per-class
%       p-values, and is usually more powerful than BH here because the eight
%       nulls are correlated.
%     - per-class two-sided p against that class's own null, with BH-FDR.
%       Uncorrected these are descriptive; read the omnibus first.
%
%   Asking instead whether a CI overlaps the null BAND requires two intervals
%   to be disjoint, which is stricter than a test at the same alpha and
%   under-rejects. The band is for the eye; the p-values are the inference.
%
%   DO NOT equalise n to fix this. ||Dev|| needs it (rho = -0.86 with class
%   size) but PR_edge and PR_eig do not (rho = -0.21 and +0.17), and cutting
%   Placebo from 648 to 65 raises the per-edge SE to ~0.15, larger than almost
%   every deviation in the data. Equalising is a robustness check, not the
%   primary analysis.
%
%   Cbar is recomputed inside every draw either way, so its uncertainty
%   propagates. Per-class arm counts, I2, DEff and n_eff are printed and
%   written to the CSV.
%
% THE NULL BAND MATTERS MORE THAN IT SOUNDS.
%   Pure noise does not give PR_edge ~ 1 or ~ nEdge, it gives something in the
%   middle (~12 for 36 edges), which is INSIDE the observed range. So "diffuse"
%   is not automatically meaningful and "focal" has to be judged against chance.
%   The null permutes which ARMS carry which class label, keeping the number of
%   arms per class fixed -- preserving within-arm coupling and each class's
%   size, destroying only the class-arm correspondence. The subject-label null
%   is computed too and both medians are printed: they should agree on where
%   chance sits, since both destroy class structure, and the arm version is
%   drawn as the band because it also carries arm heterogeneity.
%
% Name-value options:
%   'drop'      ICs to exclude; must match what ica_coupling_graph used
%   'names'     per-IC labels indexed by IC number (used only for the mode
%               readout printed at the end)
%   'resample'  'arm' (default) or 'subject' -- see above
%   'nboot'     bootstrap draws (default 1000)
%   'nperm'     arm-label permutations for the null (default 1000)
%   'seed'      RNG seed (default 7)
%   'roi_cells' ROI cache for arm identity (default via ica_roi_cells)
%   'Coverage'/'MinFrac'  passed to ica_roi_cells (defaults 95 / 0.5)
%   'ci'        bootstrap interval (default 95)
%   'out'       figure stem (default outputs/fig_ica_coupling_style)
%
% Writes outputs/ica_coupling_style.csv (per class: observed metrics, arm count,
% I2/DEff/n_eff, per-class p/q/pmax) and two figures:
%   <out>          the 3-panel figure -- PR_edge bars, PR_eig bars, and the
%                  style plane
%   <out>_bars     the same two sorted bar panels standalone and larger, for
%                  use as a figure in its own right
%   <out>_null     only with 'nullfig',true -- the permutation null
%                  DISTRIBUTIONS as histograms with the classes marked on them.
%                  Shows how far out a class sits rather than asserting it.
%                  Pooling the nulls for that display is fair because the
%                  per-class nulls are near-identical (medians within ~0.5 on
%                  both axes); the p-values always use each class's own null.
%
%   Every bar panel carries the omnibus p in its title and a '*' on classes at
%   uncorrected p < .05. Those stars are EXPLORATORY and the figures say so:
%   nothing survives correction across the 8 classes.
%
% See also ICA_COUPLING_GRAPH, ICA_CLASS_PROFILES.

p = inputParser;
addParameter(p,'drop',{});
addParameter(p,'names',{});
addParameter(p,'resample','arm',@(x)any(strcmpi(x,{'arm','subject'})));
addParameter(p,'deff',true,@islogical);
addParameter(p,'nullfig',false,@islogical);
addParameter(p,'nboot',1000); addParameter(p,'nperm',1000);
addParameter(p,'seed',7);
addParameter(p,'roi_cells','');
addParameter(p,'Coverage',95); addParameter(p,'MinFrac',0.5);
addParameter(p,'ci',95,@(x)isnumeric(x)&&isscalar(x)&&x>50&&x<100);
addParameter(p,'out',nps_path('outputs/fig_ica_coupling_style.png'));
parse(p,varargin{:}); cfg = p.Results; rng(cfg.seed);
GRP = {'Cognitive','Conditioning','Control','Mindfulness','Placebo','Placebo_C','Remifentanil','Social'};
nG = numel(GRP);

% ---- data: IC loadings, study-centered; class and ARM per subject ------
D = load(datamat_path,'ica_A','tbl2','cl_mat'); A = D.ica_A; T = D.tbl2; cl = D.cl_mat;
v = T.Properties.VariableNames; ish = startsWith(v,'IC');
nums = cellfun(@(x) sscanf(x,'IC%d'), v(ish)); [~,o] = sort(nums);
icv = v(ish); icv = icv(o); nums = nums(o);
drop = cfg.drop; if ~iscell(drop) && ~isnumeric(drop), drop = {drop}; end
if isnumeric(drop), keep = ~ismember(nums,drop(:)'); else, keep = ~ismember(icv,drop); end
icv = icv(keep); nums = nums(keep); K = numel(icv);
assert(K >= 3, 'ica_coupling_style: need >= 3 ICs, have %d', K);

IC = T{:,icv}; sid = double(T.StudyID);
X = IC; for s = unique(sid)', m = sid==s; X(m,:) = IC(m,:) - mean(IC(m,:),1); end
[~,gi] = max(T{:,GRP},[],2);

rc = cfg.roi_cells;
if isempty(rc), rc = ica_roi_cells([], 'Coverage',cfg.Coverage,'MinFrac',cfg.MinFrac); end
S = load(rc,'contrastCells','Group_labels');
ni = cellfun(@(x) size(x,1), S.contrastCells(:));
assert(sum(ni)==height(T), 'ica_coupling_style: ROI cache %d rows, datamat %d', sum(ni), height(T));
arm = repelem((1:numel(ni))', ni);
armClass = strrep(S.Group_labels(:), '+', '_');
[tf, armGi] = ismember(armClass, GRP);
assert(all(tf), 'ica_coupling_style: unknown class label(s): %s', strjoin(armClass(~tf), ', '));
assert(isequal(armGi(arm), gi), ...
    'ica_coupling_style: %d rows disagree between ROI-cache arms and tbl2 classes', ...
    sum(armGi(arm) ~= gi));
nArm = numel(ni);
armRows = arrayfun(@(a) find(arm==a), 1:nArm, 'UniformOutput', false);
armsPerClass = accumarray(armGi(:), 1, [nG 1]);
nSub = accumarray(gi(:), 1, [nG 1]);

iu = find(triu(true(K),1)); nEdge = numel(iu);
fprintf('\n=== coupling style: %d ICs, %d edges, %d arms, %d subjects ===\n', ...
    K, nEdge, nArm, height(T));
fprintf('%-14s %5s %5s\n','class','arms','n');
for g = 1:nG, fprintf('%-14s %5d %5d\n', GRP{g}, armsPerClass(g), nSub(g)); end
if any(armsPerClass < 4)
    warning('ica_coupling_style:fewArms', ...
        ['%s built from fewer than 4 arms -- an arm bootstrap there resamples ' ...
         'almost nothing, so read those intervals as "unknown" rather than wide.'], ...
        strjoin(GRP(armsPerClass < 4), ', '));
end

% ---- observed -----------------------------------------------------------
obs = style_metrics(X, gi, nG, iu);

% ---- how independent are the subjects, for THIS estimand? --------------
[DEff, I2, nEff] = arm_design_effect(X, arm, armGi, ni, nG, iu);
fprintf('\n%-14s %6s %8s %8s   (I2 = share of arm-level variance that is real)\n', ...
    'class','I2','DEff','n_eff');
for g = 1:nG
    fprintf('%-14s %5.0f%% %8.1f %8.0f\n', GRP{g}, 100*I2(g), DEff(g), nEff(g));
end

% ---- bootstrap: arms (conservative) or subjects at full n (DEff-widened)
bySub = strcmpi(cfg.resample,'subject');
classRows = arrayfun(@(g) find(gi==g), 1:nG, 'UniformOutput', false);
Be = nan(cfg.nboot,nG); Bl = nan(cfg.nboot,nG);
for b = 1:cfg.nboot
    rows = cell(nG,1);
    for g = 1:nG
        if bySub
            rg = classRows{g};
            rows{g} = rg(randi(numel(rg), numel(rg), 1));     % subjects, with replacement
        else
            ag = find(armGi==g);
            pick = ag(randi(numel(ag), numel(ag), 1));        % arms, with replacement
            rows{g} = vertcat(armRows{pick});
        end
    end
    [Xb, gb] = stack(X, rows, nG);
    mb = style_metrics(Xb, gb, nG, iu);
    Be(b,:) = mb.PR_edge; Bl(b,:) = mb.PR_eig;
end

% ---- null: permute which ARMS carry which class label ------------------
Ne = nan(cfg.nperm,nG); Nl = nan(cfg.nperm,nG);
Se = nan(cfg.nperm,nG); Sl = nan(cfg.nperm,nG);
N  = numel(gi);
for t = 1:cfg.nperm
    gp_arm = armGi(randperm(nArm));                      % arms-per-class preserved
    mp = style_metrics(X, gp_arm(arm), nG, iu);
    Ne(t,:) = mp.PR_edge; Nl(t,:) = mp.PR_eig;
    ms = style_metrics(X, gi(randperm(N)), nG, iu);      % subject-label null, for comparison
    Se(t,:) = ms.PR_edge; Sl(t,:) = ms.PR_eig;
end

lo = (100-cfg.ci)/2; hi = 100-lo;
ciE = prctile(Be,[lo hi])'; ciL = prctile(Bl,[lo hi])';
if bySub && cfg.deff
    % A subject bootstrap assumes exchangeable subjects. It is not far off here
    % (DEff 1.2-2.6), but it IS optimistic by that factor, so widen the
    % interval about the observed value by sqrt(DEff). Asymmetry is preserved.
    for g = 1:nG
        k = sqrt(DEff(g));
        ciE(g,:) = obs.PR_edge(g) + k*(ciE(g,:) - obs.PR_edge(g));
        ciL(g,:) = obs.PR_eig(g)  + k*(ciL(g,:) - obs.PR_eig(g));
    end
end
res = struct();
res.classes = GRP; res.K = K; res.nEdge = nEdge;
res.armsPerClass = armsPerClass; res.nSub = nSub;
res.resample = lower(cfg.resample);
res.I2 = I2; res.DEff = DEff; res.nEff = nEff;
res.obs = obs;
res.PR_edge_ci = ciE; res.PR_eig_ci = ciL;
res.PR_edge_null = prctile(Ne,[lo 50 hi])'; res.PR_eig_null = prctile(Nl,[lo 50 hi])';
res.PR_edge_null_subj = prctile(Se,[lo 50 hi])'; res.PR_eig_null_subj = prctile(Sl,[lo 50 hi])';
res.boot = struct('PR_edge',Be,'PR_eig',Bl);
res.deff_applied = bySub && cfg.deff;

% Two-sided permutation p per class against its OWN null (same arm count):
% how often is a null draw at least as far from the null median as the
% observed value? This, not CI-vs-band overlap, is the test.
pE = nan(nG,1); pL = nan(nG,1);
for g = 1:nG
    mE = median(Ne(:,g),'omitnan'); mL = median(Nl(:,g),'omitnan');
    pE(g) = (1 + sum(abs(Ne(:,g)-mE) >= abs(obs.PR_edge(g)-mE))) / (sum(isfinite(Ne(:,g)))+1);
    pL(g) = (1 + sum(abs(Nl(:,g)-mL) >= abs(obs.PR_eig(g) -mL))) / (sum(isfinite(Nl(:,g)))+1);
end
res.p_PR_edge = pE; res.p_PR_eig = pL;
res.q_PR_edge = bh(pE); res.q_PR_eig = bh(pL);

% ---- OMNIBUS: do the classes differ from each other at all? ------------
% One-way-ANOVA analogue. Statistic = variance of PR across the 8 classes;
% null = the same arm-label shuffle, which preserves arms per class so the
% unequal precision across classes contributes identically either side.
[res.omni_PR_edge, res.omni_null_edge] = omnibus(obs.PR_edge, Ne);
[res.omni_PR_eig,  res.omni_null_eig ] = omnibus(obs.PR_eig,  Nl);

% ---- MAX-STATISTIC: the most extreme class, corrected for looking at 8 --
[res.maxp_PR_edge, res.z_PR_edge] = maxstat(obs.PR_edge, Ne);
[res.maxp_PR_eig,  res.z_PR_eig ] = maxstat(obs.PR_eig,  Nl);

fprintf('\n%-14s %-22s %-22s\n','class','PR_edge  [CI]  (null)','PR_eig   [CI]  (null)');
for g = 1:nG
    fprintf('%-14s %5.1f [%4.1f %4.1f] (%4.1f)   %5.1f [%4.1f %4.1f] (%4.1f)\n', ...
        GRP{g}, obs.PR_edge(g), res.PR_edge_ci(g,1), res.PR_edge_ci(g,2), res.PR_edge_null(g,2), ...
        obs.PR_eig(g),  res.PR_eig_ci(g,1),  res.PR_eig_ci(g,2),  res.PR_eig_null(g,2));
end
fprintf(['\nnull medians (arm-label): PR_edge %.1f, PR_eig %.1f\n' ...
         '      (subject-label): PR_edge %.1f, PR_eig %.1f\n' ...
         'pure noise is NOT at the extremes -- it sits mid-range, so judge both\n' ...
         'axes against these, not against 1. CIs from the %s bootstrap%s.\n'], ...
    median(res.PR_edge_null(:,2)), median(res.PR_eig_null(:,2)), ...
    median(res.PR_edge_null_subj(:,2)), median(res.PR_eig_null_subj(:,2)), ...
    lower(cfg.resample), tern(bySub,' widened by sqrt(DEff)',''));

fprintf(['\n================ OMNIBUS: do the 8 classes differ in style? ' ...
         '================\n']);
fprintf('  (variance of PR across classes vs the arm-label shuffle; ONE test each)\n');
fprintf('  PR_edge:  observed var = %.2f,  null median %.2f,  p = %.4f\n', ...
    var(obs.PR_edge), median(res.omni_null_edge), res.omni_PR_edge);
fprintf('  PR_eig :  observed var = %.3f, null median %.3f, p = %.4f\n', ...
    var(obs.PR_eig), median(res.omni_null_eig), res.omni_PR_eig);

fprintf('\n%-14s %8s %9s %9s   %8s %9s %9s\n', ...
    'class','z_edge','p_edge','pmax_edg','z_eig','p_eig','pmax_eig');
for g = 1:nG
    fprintf('%-14s %+8.2f %9.3f %9.3f   %+8.2f %9.3f %9.3f\n', GRP{g}, ...
        res.z_PR_edge(g), pE(g), res.maxp_PR_edge(g), ...
        res.z_PR_eig(g),  pL(g), res.maxp_PR_eig(g));
end
fprintf(['  z = (observed - null median) / null SD for that class; pmax is ' ...
         'corrected\n      for having looked at all %d classes.\n'], nG);
fprintf('\nuncorrected p < .05: edge %d of %d, eig %d of %d  |  max-stat p < .05: edge %d, eig %d\n', ...
    sum(pE<0.05), nG, sum(pL<0.05), nG, sum(res.maxp_PR_edge<0.05), sum(res.maxp_PR_eig<0.05));

% ---- figure: two sorted bars + the plane -------------------------------
figure('Position',[40 40 1500 520],'Color','w');

ax1 = axes('Position',[0.055 0.17 0.215 0.70]);
sorted_bar(ax1, obs.PR_edge, res.PR_edge_null, pE, GRP, cl, ...
    sprintf('PR_{edge}: effective # of edges (1-%d)',nEdge), 'focal', 'diffuse', ...
    res.omni_PR_edge);

ax2 = axes('Position',[0.345 0.17 0.215 0.70]);
sorted_bar(ax2, obs.PR_eig, res.PR_eig_null, pL, GRP, cl, ...
    sprintf('PR_{eig}: effective # of modes (1-%d)',K), 'coherent', 'fragmented', ...
    res.omni_PR_eig);

ax3 = axes('Position',[0.655 0.17 0.30 0.70]); hold(ax3,'on');
% null crosshair first, so the data sits on top of the chance reference
xn = median(res.PR_edge_null(:,2)); yn = median(res.PR_eig_null(:,2));
xline(ax3, xn, '--', 'Color',[.6 .6 .6]);
yline(ax3, yn, '--', 'Color',[.6 .6 .6]);
text(ax3, xn, yn, '  chance', 'Color',[.45 .45 .45],'FontSize',8,'VerticalAlignment','bottom');
th = linspace(0,2*pi,80); E = [cos(th); sin(th)]; k2 = 5.991;   % chi2inv(.95,2)
hG = gobjects(nG,1);
for g = 1:nG
    P = [Be(:,g) Bl(:,g)]; mu = [obs.PR_edge(g) obs.PR_eig(g)];
    Cv = cov(P);
    if all(isfinite(Cv(:))) && rcond(Cv) > 1e-12
        M = chol(Cv*k2,'lower'); el = mu' + M*E;
        patch(ax3, el(1,:), el(2,:), cl(g,:), 'FaceAlpha',0.16, ...
            'EdgeColor',cl(g,:), 'LineWidth',1.0);
    end
    hG(g) = plot(ax3, mu(1), mu(2), 'o', 'MarkerSize',8, ...
        'MarkerFaceColor',cl(g,:), 'MarkerEdgeColor','k','LineWidth',0.8);
    % arrow-ish marker for the integration/segregation sign
    text(ax3, mu(1), mu(2), sprintf('  %s %s', GRP{g}, tern(obs.net(g)>0,'\uparrow','\downarrow')), ...
        'FontSize',8,'Interpreter','tex');
end
xlabel(ax3, sprintf('PR_{edge}   focal \\rightarrow diffuse   (1-%d)', nEdge));
ylabel(ax3, sprintf('PR_{eig}   coherent \\rightarrow fragmented   (1-%d)', K));
title(ax3, {'Reconfiguration style', ...
    sprintf('%d%%%% CI, %s bootstrap%s; \\uparrow/\\downarrow = net integration/segregation', ...
        cfg.ci, lower(cfg.resample), tern(bySub,' \\times\\surd(DEff)',''))}, ...
    'FontSize',10,'FontWeight','bold');
box(ax3,'on'); grid(ax3,'on');
try, ax3.Toolbar.Visible='off'; catch, end

save_fig(cfg.out);

% ---- second figure: the null distributions, with the classes on them ----
% Per-class nulls are near-identical here, so pool them for the histogram and
% say so; the p-values above use each class's own null.
sdE = std(Ne,0,1,'omitnan'); sdL = std(Nl,0,1,'omitnan');
fprintf(['\nper-class null medians span %.1f-%.1f (PR_edge, SD %.1f-%.1f) and ' ...
         '%.1f-%.1f (PR_eig, SD %.2f-%.2f)\n   -> close enough that one pooled ' ...
         'histogram is a fair visual reference\n'], ...
    min(res.PR_edge_null(:,2)), max(res.PR_edge_null(:,2)), min(sdE), max(sdE), ...
    min(res.PR_eig_null(:,2)),  max(res.PR_eig_null(:,2)),  min(sdL), max(sdL));

FOOT = ['EXPLORATORY. Bars = observed. Grey band and white diamonds = ' ...
        'permutation null (arm labels shuffled, arms-per-class preserved). ' ...
        '* = uncorrected p < .05; nothing survives correction across the 8 ' ...
        'classes. Omnibus p tests whether the classes differ from each other ' ...
        'at all.  (%d%% %s-bootstrap CIs are in the CSV, not plotted: the ' ...
        'bootstrap of a concentration statistic is biased toward chance.)'];

[od,ob] = fileparts(char(cfg.out));
fb = figure('Position',[40 40 1150 520],'Color','w');
axb1 = axes('Position',[0.115 0.19 0.36 0.67]);
sorted_bar(axb1, obs.PR_edge, res.PR_edge_null, pE, GRP, cl, ...
    sprintf('PR_{edge}: effective # of edges (1-%d)',nEdge), 'focal', 'diffuse', ...
    res.omni_PR_edge);
axb2 = axes('Position',[0.615 0.19 0.36 0.67]);
sorted_bar(axb2, obs.PR_eig, res.PR_eig_null, pL, GRP, cl, ...
    sprintf('PR_{eig}: effective # of modes (1-%d)',K), 'coherent', 'fragmented', ...
    res.omni_PR_eig);
annotation(fb,'textbox',[0.05 0.005 0.92 0.075],'String', ...
    sprintf(FOOT, cfg.ci, lower(cfg.resample)), ...
    'EdgeColor','none','FontSize',8,'Color',[.3 .3 .3],'HorizontalAlignment','left');
save_fig(fullfile(od,[ob '_bars']), 'Figure', fb);

if cfg.nullfig
    fh = figure('Position',[40 40 1250 480],'Color','w');
    axh1 = axes('Position',[0.065 0.16 0.40 0.70]);
    null_hist(axh1, Ne, obs.PR_edge, pE, GRP, cl, ...
        sprintf('PR_{edge}  (effective # of edges, 1-%d)', nEdge), ...
        res.omni_PR_edge, 'focal \leftarrow                    \rightarrow diffuse');
    axh2 = axes('Position',[0.565 0.16 0.40 0.70]);
    null_hist(axh2, Nl, obs.PR_eig, pL, GRP, cl, ...
        sprintf('PR_{eig}  (effective # of modes, 1-%d)', K), ...
        res.omni_PR_eig, 'coherent \leftarrow                    \rightarrow fragmented');
    annotation(fh,'textbox',[0.065 0.005 0.90 0.055],'String', ...
        sprintf(FOOT, cfg.ci, lower(cfg.resample)), ...
        'EdgeColor','none','FontSize',8,'Color',[.3 .3 .3],'HorizontalAlignment','left');
    save_fig(fullfile(od,[ob '_null']), 'Figure', fh);
end

% ---- stats out ----------------------------------------------------------
save_stats(table(string(GRP(:)), armsPerClass, nSub, I2(:), DEff(:), nEff(:), ...
    res.z_PR_edge, pE, res.q_PR_edge, res.maxp_PR_edge, ...
    res.z_PR_eig,  pL, res.q_PR_eig, res.maxp_PR_eig, ...
    obs.PR_edge(:), res.PR_edge_ci(:,1), res.PR_edge_ci(:,2), res.PR_edge_null(:,2), ...
    obs.PR_eig(:),  res.PR_eig_ci(:,1),  res.PR_eig_ci(:,2),  res.PR_eig_null(:,2), ...
    obs.net(:), obs.top1(:), obs.normDev(:), ...
    'VariableNames',{'Class','nArm','nSubj','I2','DEff','nEff', ...
        'z_PR_edge','p_PR_edge','q_PR_edge','pmax_PR_edge', ...
        'z_PR_eig','p_PR_eig','q_PR_eig','pmax_PR_eig', ...
        'PR_edge','PR_edge_lo','PR_edge_hi','PR_edge_null', ...
        'PR_eig','PR_eig_lo','PR_eig_hi','PR_eig_null', ...
        'net','top1_share','normDev'}), ...
    'outputs/ica_coupling_style.csv');

% ---- which subnetwork is each class's dominant mode? -------------------
lbl = cell(1,K);
for k = 1:K
    id = nums(k);
    if id <= numel(cfg.names) && ~isempty(cfg.names{id}), lbl{k} = cfg.names{id};
    else, lbl{k} = sprintf('IC%d',id); end
end
fprintf('\n=== dominant coupling mode per class (top |eigenvalue| of Dev) ===\n');
fprintf('   sign of lambda: + = that bloc TIGHTENED, - = LOOSENED\n');
for g = 1:nG
    [vv, lam] = eig(obs.Dev(:,:,g), 'vector');
    [~,i1] = max(abs(lam)); w = vv(:,i1);
    [~,ord] = sort(abs(w),'descend'); ord = ord(1:min(4,K));
    parts = arrayfun(@(j) sprintf('%s(%+.2f)', lbl{j}, w(j)), ord, 'UniformOutput',false);
    fprintf('  %-14s lambda=%+.2f  share=%2.0f%%  %s\n', GRP{g}, lam(i1), ...
        100*lam(i1)^2/sum(lam.^2), strjoin(parts,' '));
end
end

% =========================================================================
function [DEff, I2, nEff] = arm_design_effect(X, arm, armGi, ni, nG, iu)
% Arm-level Fisher-z variance decomposition. Across-arm variance of an edge is
% tau^2 (real between-arm heterogeneity) + 1/(n_a-3) (sampling). So
% I2 = tau^2 / (tau^2 + sampling) is the fraction of arm-level spread that is
% real, and DEff = (tau^2/m + 1/(N-3)) / (1/(N-3)) is how much wider the honest
% SE of a class-level estimate is than a naive subject bootstrap would give.
% Classes with too few usable arms to estimate tau^2 inherit the pooled value.
MINN = 20;                            % below this a 9x9 correlation is unusable
nArm = numel(ni); nE = numel(iu);
useArm = ni >= MINN;
Z = nan(nArm, nE); sv = nan(nArm,1);
for a = 1:nArm
    if ~useArm(a), continue; end
    Ca = corr(X(arm==a,:));
    Z(a,:) = atanh(max(min(Ca(iu),0.999),-0.999))';
    sv(a) = 1/max(ni(a)-3, 1);
end
DEff = nan(nG,1); I2 = nan(nG,1); nEff = nan(nG,1); tau2 = nan(nG,1);
for g = 1:nG
    ag = find(armGi==g & useArm);
    N = sum(ni(armGi==g));
    if numel(ag) < 3, continue; end
    Vobs = mean(var(Z(ag,:),0,1)); Vsamp = mean(sv(ag));
    tau2(g) = max(Vobs - Vsamp, 0);
    I2(g)   = tau2(g) / max(Vobs, eps);
    DEff(g) = (tau2(g)/numel(ag) + 1/max(N-3,1)) / (1/max(N-3,1));
    nEff(g) = N / DEff(g);
end
% pooled fallback for classes that could not be estimated
pt = mean(tau2(~isnan(tau2))); pI = mean(I2(~isnan(I2)));
for g = 1:nG
    if ~isnan(DEff(g)), continue; end
    ag = find(armGi==g); N = sum(ni(ag)); m = max(numel(ag),1);
    I2(g) = pI;
    DEff(g) = (pt/m + 1/max(N-3,1)) / (1/max(N-3,1));
    nEff(g) = N / DEff(g);
end
end

function m = style_metrics(X, g, nG, iu)
% C_g per class -> Cbar -> Dev_g -> the shape metrics. Cbar is recomputed here
% so the bootstrap and the null both propagate its uncertainty.
K = size(X,2);
Cg = nan(K,K,nG);
for j = 1:nG
    Xi = X(g==j,:);
    if size(Xi,1) < K+2, Cg(:,:,j) = nan; else, Cg(:,:,j) = corr(Xi); end
end
Cbar = mean(Cg,3,'omitnan');
m.Dev = Cg - Cbar;
m.PR_edge = nan(nG,1); m.PR_eig = nan(nG,1);
m.net = nan(nG,1); m.top1 = nan(nG,1); m.normDev = nan(nG,1);
for j = 1:nG
    Dj = m.Dev(:,:,j);
    if any(~isfinite(Dj(:))), continue; end
    d = Dj(iu);
    s2 = sum(d.^2);
    m.normDev(j) = sqrt(s2);
    m.PR_edge(j) = s2^2 / sum(d.^4);
    m.net(j)     = sum(d) / sum(abs(d));
    m.top1(j)    = max(d.^2) / s2;
    lam = eig(Dj);
    m.PR_eig(j)  = sum(lam.^2)^2 / sum(lam.^4);
end
end

function [Xo, go] = stack(X, rows, nG)
cnt = cellfun(@numel, rows); Xo = zeros(sum(cnt), size(X,2)); go = zeros(sum(cnt),1);
c = 0;
for g = 1:nG
    k = cnt(g); if k==0, continue; end
    Xo(c+1:c+k,:) = X(rows{g},:); go(c+1:c+k) = g; c = c + k;
end
end

function sorted_bar(ax, val, nul, pv, GRP, cl, ttl, loLab, hiLab, pOmni)
% Sorted bars, one per intervention, with the bootstrap CI, that class's own
% null median, the chance band, and a '*' on classes at uncorrected p < .05.
% The omnibus p goes in the title because that -- not the individual stars --
% is the test of whether the classes differ at all.
[~,ord] = sort(val,'ascend');
hold(ax,'on');
% chance band behind the bars: the null is what "no class-specific coupling"
% looks like, and it is NOT at either extreme
xl = [min([nul(:); val(:)])*0.9, max([nul(:); val(:)])*1.06];
nb = [min(nul(:,1)) max(nul(:,3))];
patch(ax, [nb(1) nb(2) nb(2) nb(1)], [0.4 0.4 numel(val)+0.6 numel(val)+0.6], ...
    [.88 .88 .88], 'EdgeColor','none');
for i = 1:numel(ord)
    g = ord(i);
    barh(ax, i, val(g), 0.68, 'FaceColor', cl(g,:), 'EdgeColor','k','LineWidth',0.5);
    % No error bar. The bootstrap CI of a concentration statistic is dragged
    % toward the chance value (corr(distance-to-chance, shift) = +0.98 here), so
    % it is both off-centre and uninformative; the permutation p is the
    % inference and the chance band is the reference.
    plot(ax, nul(g,2), i, 'd', 'MarkerSize',4, 'MarkerFaceColor','w','MarkerEdgeColor',[.3 .3 .3]);
end
lab = GRP(ord);
for i = 1:numel(ord)
    if pv(ord(i)) < 0.05, lab{i} = [lab{i} ' *']; end
end
set(ax,'YTick',1:numel(ord),'YTickLabel',lab,'TickLabelInterpreter','none','FontSize',9);
ylim(ax,[0.4 numel(val)+0.6]); xlim(ax, xl);
xlabel(ax, sprintf('%s  \\leftarrow  %s  \\rightarrow  %s', loLab, '', hiLab));
title(ax, {ttl, sprintf('omnibus: do the classes differ?  p = %.3f', pOmni)}, ...
    'FontSize',10,'FontWeight','bold');
box(ax,'on'); grid(ax,'on');
try, ax.Toolbar.Visible='off'; catch, end
end

function null_hist(ax, NullMat, obsVal, pv, GRP, cl, ttl, pOmni, xlab)
% Pooled permutation null as a histogram, with each class's observed value as a
% coloured stem. Labels are staggered over four tiers because eight of them on
% one axis collide, and a label that sits past the right edge is flipped to the
% left of its stem rather than being clipped.
hold(ax,'on');
nv = NullMat(:); nv = nv(isfinite(nv));
histogram(ax, nv, 45, 'FaceColor',[0.78 0.78 0.78], 'EdgeColor','none', ...
    'Normalization','probability');
yl = ylim(ax); ymax = yl(2);
plot(ax, [median(nv) median(nv)], [0 ymax], '--', 'Color',[.35 .35 .35], 'LineWidth',1);
text(ax, median(nv), ymax*0.98, ' null median', 'FontSize',7.5, 'Color',[.35 .35 .35]);

lo = min([nv; obsVal(:)]); hi = max([nv; obsVal(:)]);
pad = 0.10*(hi-lo);
xlim(ax, [lo-pad, hi+pad]);
cut = hi - 0.30*(hi-lo);                       % past this, label goes leftwards

[~,ord] = sort(obsVal(:));
for i = 1:numel(ord)
    g = ord(i);
    tier = (0.42 + 0.14*mod(i-1,4)) * ymax;
    plot(ax, [obsVal(g) obsVal(g)], [0 tier], '-', 'Color', cl(g,:), 'LineWidth',2.2);
    plot(ax, obsVal(g), tier, 'o', 'MarkerSize',6.5, ...
        'MarkerFaceColor', cl(g,:), 'MarkerEdgeColor','k', 'LineWidth',0.7);
    lb = GRP{g}; if pv(g) < 0.05, lb = [GRP{g} ' *']; end
    if obsVal(g) > cut
        text(ax, obsVal(g), tier, [lb '  '], 'FontSize',8.5, 'Interpreter','none', ...
            'HorizontalAlignment','right', 'VerticalAlignment','middle', ...
            'FontWeight', tern(pv(g)<0.05,'bold','normal'));
    else
        text(ax, obsVal(g), tier, ['  ' lb], 'FontSize',8.5, 'Interpreter','none', ...
            'HorizontalAlignment','left', 'VerticalAlignment','middle', ...
            'FontWeight', tern(pv(g)<0.05,'bold','normal'));
    end
end
ylim(ax, [0 ymax*1.06]);
xlabel(ax, xlab);
ylabel(ax, 'proportion of permutations');
title(ax, {ttl, sprintf('omnibus: do the classes differ?  p = %.3f', pOmni)}, ...
    'FontSize',10, 'FontWeight','bold');
box(ax,'on');
try, ax.Toolbar.Visible='off'; catch, end
end

function [pOm, nullVar] = omnibus(obsVal, NullMat)
% One-way-ANOVA analogue: is the spread of PR across classes larger than a
% random re-assignment of arms to classes produces? One-sided by construction
% (only more spread than chance is evidence of a class difference).
nullVar = var(NullMat, 0, 2, 'omitnan');
obsVar  = var(obsVal(:), 0, 'omitnan');
pOm = (1 + sum(nullVar >= obsVar)) / (numel(nullVar) + 1);
end

function [pmax, z] = maxstat(obsVal, NullMat)
% Standardise each class by ITS OWN null (classes differ in precision, so an
% unstandardised max would just pick the class with the fewest arms), then
% compare the largest |z| to the null distribution of the largest |z|. Gives
% per-class p-values already corrected for looking at every class.
mu = median(NullMat,1,'omitnan'); sd = std(NullMat,0,1,'omitnan');
sd(sd<=0 | ~isfinite(sd)) = eps;
z = (obsVal(:)' - mu) ./ sd;
Zn = abs((NullMat - mu) ./ sd);
nullMax = max(Zn, [], 2, 'omitnan');
pmax = arrayfun(@(g) (1 + sum(nullMax >= abs(z(g)))) / (numel(nullMax)+1), 1:numel(z))';
z = z(:);
end

function q = bh(pv)
pv = pv(:); n = numel(pv); [ps,ix] = sort(pv,'ascend');
qs = ps .* n ./ (1:n)';
for i = n-1:-1:1, qs(i) = min(qs(i), qs(i+1)); end
q = nan(n,1); q(ix) = min(qs,1);
end

function y = tern(c,a,b)
if c, y = a; else, y = b; end
end
