function res = ica_pr_loio(datamat_path, varargin)
% ICA_PR_LOIO  Which component carries the reconfiguration-dimensionality
% effect? Leave one component out and re-test.
%
%   ica_pr_loio('data/datamat_ica/datamat.mat','drop',{'IC10'})
%   ica_pr_loio(ROI_MAT,'drop',DROP_IC,'names',IC_NAMES)
%
% THE QUESTION. ica_coupling_pr shows that reconfiguration dimensionality
% (PR of the eigenvalues of Dev = C_arm - C_mean) differs across intervention
% classes. This asks which component that result depends on: drop one, rebuild
% every arm's Dev from the remaining K-1, recompute PR_eig, and redo the same
% one-way ANOVA over arms. A component whose removal kills the effect was
% carrying it.
%
% COMPARE THE NINE DROPS WITH EACH OTHER, NOT WITH THE FULL SET. Removing a
% component takes Dev from K x K to (K-1) x (K-1), so PR_eig's range changes
% (1..K-1 instead of 1..K) and some change in F is expected from the lost
% dimension alone, common to all K drops. The full-set value is drawn as a
% reference line and labelled, but the interpretable quantity is the RANKING
% among the drops and which of them fall below significance.
%
% TWO SENSES OF "IMPORTANT", AND THEY DISAGREE HERE. This function reports
% both, because reading one as the other is the obvious mistake:
%   IMPORTANCE  how much the class effect degrades when the component is
%       removed. This is what the bars show.
%   PARTICIPATION  how much of the reconfiguration the component is involved
%       in at all -- its share of ||Dev||^2, and its mean absolute loading on
%       each arm's leading eigenvector. A component can participate heavily in
%       reconfiguration while contributing nothing to the CLASS DIFFERENCE in
%       it, or even obscuring it; on this dataset the rank correlation between
%       participation share and importance is only about 0.3.
%
% AND PARTICIPATION ITSELF DOES NOT DIFFER BY CLASS. Both measures are per arm,
% so each can be tested across the eight classes exactly as PR_eig is, and this
% function does so. Neither gives anything: 0 of 9 components survive BH on
% either measure, and the permutation omnibus on the whole profile is p = 0.40
% (share) and p = 0.15 (leading eigenvector). Interventions do not differ in
% WHICH components take part in reconfiguration -- only in how many independent
% modes the reconfiguration spans. That is the third level at which the effect
% refuses to localise, after 0/36 edges and 0/9 nodes.
%
% THE PER-COMPONENT TESTS ARE NOT INDEPENDENT, which is why an omnibus is
% reported rather than just BH. Shares sum to 1 within an arm and squared
% eigenvector loadings sum to 1, so one component's participation can only rise
% if another's falls. Permuting arm labels respects any such dependence.
%
% NO P-VALUE IS ATTACHED TO "COMPONENT X IS THE MOST IMPORTANT". That is the
% argmax of K dependent statistics computed on one dataset. Instead the
% STABILITY of the ranking is resampled directly: 'nboot' bootstrap replicates
% over STUDIES (the sampling unit of a meta-analysis), each one rebuilding the
% across-arm mean, redoing all K drops, and recording which component came out
% most damaging. The headline number is then how often each component wins,
% which is a statement the data can support.
%
% WHAT THE ERROR BARS ARE, PRECISELY. They are the percentile interval of the
% BOOTSTRAP DISTRIBUTION OF THE PLOTTED STATISTIC, -log10 p. A p-value is a
% statistic, so it has a sampling distribution and that distribution is worth
% seeing -- it answers "would a different set of studies have ranked these
% components the same way?". It is NOT a confidence interval on a parameter;
% there is no population -log10 p for it to cover. Do not report it as one, and
% do not read an interval excluding the alpha line as a significance claim.
%
% BOOTSTRAPPING STUDIES EMPTIES A CLASS MOST OF THE TIME HERE, WHICH IS WHY THE
% DEFAULT IS 'arm'. Three classes have only three arms drawn from about as many
% studies, so an unrestricted study resample frequently leaves a class with
% fewer than two arms and the one-way ANOVA undefined. Measured on this
% dataset: 'study' discards 1206 of 2000 replicates (60%), and the surviving
% 794 are conditioned on resamples that happened to retain the small classes --
% not a representative subset. 'arm', which resamples arms within class and so
% preserves the design, discards none.
%
% The two agree on the answer (superior parietal wins 48% of study replicates
% and 50% of arm replicates, mean rank 2.3 in both), so the choice does not
% change the conclusion -- but 'arm' is the one to report, and 'study' is kept
% only as the cross-check that established the agreement.
% Per-arm correlation matrices are computed once from the real subjects and
% only re-selected, so neither bootstrap is expensive.
%
% THIS IS NOT A PER-COMPONENT TEST OF COUPLING. Asking whether an individual
% component's coupling differs by class is a different question and the answer
% is already known to be no -- 0 of 9 nodes and 0 of 36 edges survive
% correction (see ica_edge_lmm and ica_coupling_graph). The effect exists only
% in the organisation of the whole matrix, which is why it has to be probed by
% removal rather than by testing components one at a time.
%
% Name-value options:
%   'drop'      components to exclude from the analysis entirely (default {})
%   'names'     per-IC labels indexed by IC number
%   'nperm'     arm-label permutations per drop (default 2000)
%   'nboot'     bootstrap replicates for the error bars and the ranking
%               stability (default 2000; 0 = no bootstrap, no error bars)
%   'bootunit'  'arm' (default) resamples arms within class, preserving arms
%               per class; 'study' resamples the 37 studies with replacement,
%               which on this dataset discards 60% of replicates (see above)
%   'cilevel'   percentile interval level (default 95)
%   'order'     'importance' (default) sorts most-damaging first; 'contrast'
%               uses the Figure A rContrast order; 'ic' keeps IC order
%   'alpha'     significance line on the figure (default 0.05)
%   'roi_cells' ROI cache for arm identity (default via ica_roi_cells)
%   'Coverage'/'MinFrac'  defaults 95 / 0.5
%   'out'       figure stem (default outputs/fig_ica_pr_loio); save_fig writes
%               .png/.fig/.pdf, plus outputs/ica_pr_loio.csv
%
% See also ICA_COUPLING_PR, ICA_EDGE_LMM.

p = inputParser;
addParameter(p,'drop',{});
addParameter(p,'names',{});
addParameter(p,'nperm',2000);
addParameter(p,'nboot',2000);
addParameter(p,'bootunit','arm',@(x)any(strcmpi(x,{'study','arm'})));
addParameter(p,'cilevel',95);
addParameter(p,'order','importance',@(x)any(strcmpi(x,{'importance','contrast','ic'})));
addParameter(p,'alpha',0.05);
addParameter(p,'roi_cells','');
addParameter(p,'Coverage',95); addParameter(p,'MinFrac',0.5);
addParameter(p,'seed',7);
addParameter(p,'out',nps_path('outputs/fig_ica_pr_loio.png'));
parse(p,varargin{:}); cfg = p.Results;
rng(cfg.seed);
GRP = {'Cognitive','Conditioning','Control','Mindfulness','Placebo','Placebo_C','Remifentanil','Social'};
nG = numel(GRP);

% ---- components ---------------------------------------------------------
D = load(datamat_path,'tbl2','ic_align'); T = D.tbl2;
v = T.Properties.VariableNames; ish = startsWith(v,'IC');
nums = cellfun(@(x)sscanf(x,'IC%d'),v(ish)); [~,o]=sort(nums);
icv = v(ish); icv = icv(o); nums = nums(o);
drop = cfg.drop; if ~iscell(drop) && ~isnumeric(drop), drop = {drop}; end
if isnumeric(drop), keepm = ~ismember(nums,drop(:)'); else, keepm = ~ismember(icv,drop); end
icv = icv(keepm); nums = nums(keepm); K = numel(icv);
assert(K >= 3, 'ica_pr_loio: need at least 3 components, have %d', K);
lbl = arrayfun(@(k) tern(nums(k)<=numel(cfg.names) && ~isempty(cfg.names{nums(k)}), ...
    @()cfg.names{nums(k)}, @()sprintf('IC%d',nums(k))), 1:K, 'UniformOutput',false);
Z = zscore(T{:,icv});
icAlign = nan(K,1);
if isfield(D,'ic_align') && numel(D.ic_align) >= max(nums), icAlign = D.ic_align(nums); end

% ---- arms ---------------------------------------------------------------
rc = cfg.roi_cells;
if isempty(rc), rc = ica_roi_cells([], 'Coverage',cfg.Coverage,'MinFrac',cfg.MinFrac); end
S = load(rc,'contrastCells','Group_labels');
ni = cellfun(@(x) size(x,1), S.contrastCells(:));
assert(sum(ni)==height(T), 'ica_pr_loio: ROI cache %d rows, datamat %d', sum(ni), height(T));
arm = repelem((1:numel(ni))', ni); nA = numel(ni);
[tf,g] = ismember(strrep(S.Group_labels(:),'+','_'), GRP);
assert(all(tf), 'ica_pr_loio: unknown class label(s)');
% Study of each arm, for the study bootstrap. Taken from the datamat rather
% than the cache so it is the same StudyID every other analysis uses.
sidSub = double(T.StudyID);
armStudy = arrayfun(@(a) sidSub(find(arm==a,1)), (1:nA)');
studies = unique(armStudy); nS = numel(studies);

% ---- per-arm deviation matrices ----------------------------------------
Ca = nan(K,K,nA);
for i = 1:nA, Ca(:,:,i) = corr(Z(arm==i,:)); end
Cbar = mean(Ca,3,'omitnan');
Dev = nan(K,K,nA);
for i = 1:nA, Dev(:,:,i) = Ca(:,:,i) - Cbar; end

prFull = arrayfun(@(i) pr_eig(Dev(:,:,i)), (1:nA)');
[Ffull, pFull] = one_way(prFull, g, nG);

% ---- leave one out ------------------------------------------------------
F = nan(K,1); pA = nan(K,1); pP = nan(K,1); prLO = nan(nA,K);
fprintf('leave-one-component-out on PR_eig (%d components, %d perms)', K, cfg.nperm);
for k = 1:K
    sub = setdiff(1:K,k);
    for i = 1:nA, prLO(i,k) = pr_eig(Dev(sub,sub,i)); end
    [F(k), pA(k)] = one_way(prLO(:,k), g, nG);
    c = 0;
    for b = 1:cfg.nperm
        c = c + (one_way(prLO(:,k), g(randperm(nA)), nG) >= F(k));
    end
    pP(k) = (1+c)/(cfg.nperm+1);
    fprintf('.');
end
fprintf(' done\n');

% ---- bootstrap: error bars + how stable the ranking is ------------------
% Ca is fixed (computed from the real subjects of each arm); a replicate only
% re-selects which arms enter, and recomputes Cbar from that selection.
ciLo = nan(K,1); ciHi = nan(K,1); winFrac = nan(K,1); meanRank = nan(K,1);
nOK = 0; nSkip = 0;
if cfg.nboot > 0
    byStudy = arrayfun(@(s) find(armStudy==s), studies, 'UniformOutput',false);
    byClass = arrayfun(@(k) find(g==k), (1:nG)', 'UniformOutput',false);
    Yb = nan(cfg.nboot, K); Rk = nan(cfg.nboot, K);
    fprintf('bootstrapping (%d reps, unit = %s)', cfg.nboot, upper(cfg.bootunit));
    for b = 1:cfg.nboot
        if strcmpi(cfg.bootunit,'study')
            sel = vertcat(byStudy{randi(nS, nS, 1)});
        else
            sel = [];
            for k = 1:nG
                ik = byClass{k}; mk = numel(ik);
                if mk > 0, sel = [sel; ik(randi(mk, mk, 1))]; end %#ok<AGROW>
            end
        end
        gb = g(sel);
        if any(accumarray(gb,1,[nG 1]) < 2), nSkip = nSkip + 1; continue; end
        nOK = nOK + 1;
        Cb = mean(Ca(:,:,sel), 3, 'omitnan');
        nb = numel(sel);
        Db = nan(K,K,nb);
        for i = 1:nb, Db(:,:,i) = Ca(:,:,sel(i)) - Cb; end
        pb = nan(K,1);
        for k = 1:K
            sub = setdiff(1:K,k);
            pr = nan(nb,1);
            for i = 1:nb, pr(i) = pr_eig(Db(sub,sub,i)); end
            [~, pb(k)] = one_way(pr, gb, nG);
        end
        Yb(b,:) = -log10(max(pb, realmin))';
        [~, oo] = sort(pb, 'descend');        % most damaging first
        rr = nan(K,1); rr(oo) = 1:K; Rk(b,:) = rr';
        if mod(b, max(1,round(cfg.nboot/20)))==0, fprintf('.'); end
    end
    fprintf(' done (%d usable, %d discarded)\n', nOK, nSkip);
    al = (100-cfg.cilevel)/2;
    ciLo = prctile(Yb, al, 1)'; ciHi = prctile(Yb, 100-al, 1)';
    winFrac = (sum(Rk==1, 1) ./ max(sum(~isnan(Rk),1),1))';
    meanRank = mean(Rk, 1, 'omitnan')';
end

% ---- participation (a DIFFERENT quantity -- see the help) ---------------
shr = nan(nA,K); lead = nan(nA,K);
for i = 1:nA
    Di = Dev(:,:,i); Di(1:K+1:end) = 0;
    s = sum(Di.^2,2); shr(i,:) = (s/sum(s))';
    [V,E] = eig(Dev(:,:,i)); [~,j] = max(abs(diag(E)));
    lead(i,:) = abs(V(:,j))';
end
partShare = mean(shr,1)'; leadLoad = mean(lead,1)';
rhoPart = corr(partShare, pP, 'type','Spearman');

% ---- does participation itself differ by class? ------------------------
[Fshr, pshr] = deal(nan(K,1)); [Flead, plead] = deal(nan(K,1));
for k = 1:K
    [Fshr(k),  pshr(k)]  = one_way(shr(:,k),  g, nG);
    [Flead(k), plead(k)] = one_way(lead(:,k), g, nG);
end
qshr = bh_local(pshr); qlead = bh_local(plead);
pOmniShr  = omnibus(shr,  g, nG, cfg.nperm);
pOmniLead = omnibus(lead, g, nG, cfg.nperm);

% ---- report -------------------------------------------------------------
[~, ordImp] = sort(pP,'descend');            % most damaging drop first
fprintf('\n== PR_eig class effect with each component removed ==\n');
fprintf('   full %d-component solution: F(%d,%d) = %.2f, p = %.4f\n', ...
    K, nG-1, nA-nG, Ffull, pFull);
fprintf('   (each row below is a %d-component solution, so compare rows with\n', K-1);
fprintf('    each other rather than with the line above)\n\n');
fprintf('%-12s %8s %9s %9s %18s %7s %7s %12s\n', ...
    'dropped','F','p','p_perm','boot CI (-log10 p)','win%','meanRk','share||Dev||^2');
for k = ordImp(:)'
    fprintf('%-12s %8.2f %9.4f %9.4f   [%6.2f %6.2f] %6.0f%% %7.1f %12.3f\n', ...
        lbl{k}, F(k), pA(k), pP(k), ciLo(k), ciHi(k), ...
        100*winFrac(k), meanRank(k), partShare(k));
end
if cfg.nboot > 0
    fprintf(['\n   error bars / win%% / meanRk are a %s bootstrap (%d usable of %d; ' ...
             '%.0f%% discarded\n   for leaving a class with <2 arms). win%% is how often ' ...
             'that component was the\n   most damaging drop -- the ranking claim the data ' ...
             'can actually support.\n'], ...
        upper(cfg.bootunit), nOK, cfg.nboot, 100*nSkip/max(cfg.nboot,1));
    fprintf(['   The intervals are the bootstrap distribution of -log10 p, NOT a ' ...
             'confidence\n   interval on a parameter. Do not read one crossing the ' ...
             'alpha line as a test.\n']);
end
nLost = sum(pP >= cfg.alpha);
fprintf('\n   %d of %d drops lose significance at p < %g\n', nLost, K, cfg.alpha);
fprintf('   most damaging: %s (p = %.4f); least: %s (p = %.4f)\n', ...
    lbl{ordImp(1)}, pP(ordImp(1)), lbl{ordImp(end)}, pP(ordImp(end)));
fprintf(['   Spearman(participation share, p when dropped) = %+.2f -- participation\n' ...
         '   and importance are different things; do not read one as the other.\n'], rhoPart);
fprintf('\n-- does PARTICIPATION differ by class? (same arms, same ANOVA) --\n');
fprintf('%-12s %18s %18s\n','IC','share||Dev||^2','leadEigVec');
fprintf('%-12s %8s %9s %8s %9s\n','','F','q','F','q');
for k = 1:K
    fprintf('%-12s %8.2f %9.3f %8.2f %9.3f\n', lbl{k}, Fshr(k), qshr(k), Flead(k), qlead(k));
end
fprintf('   BH q<.05: share %d/%d, leadEigVec %d/%d\n', ...
    sum(qshr<0.05), K, sum(qlead<0.05), K);
fprintf('   permutation OMNIBUS on the whole profile: share p = %.4f, leadEigVec p = %.4f\n', ...
    pOmniShr, pOmniLead);
fprintf(['   So classes do not differ in WHICH components participate, only in how\n' ...
         '   many independent modes the reconfiguration spans.\n']);

if any(pP < pFull)
    imp = find(pP < pFull);
    fprintf(['   NB dropping %s makes the effect STRONGER than the full set, so those\n' ...
             '   components add noise to it rather than signal.\n'], strjoin(lbl(imp),', '));
end

% ---- order for display --------------------------------------------------
switch lower(cfg.order)
    case 'importance', ord = ordImp(:)';
    case 'contrast'
        if all(isnan(icAlign)), ord = 1:K;
        else, [~,ord] = sort(icAlign,'descend','MissingPlacement','last'); ord = ord(:)'; end
    otherwise, ord = 1:K;
end

% ---- figure -------------------------------------------------------------
y = -log10(pP);
figure('Position',[60 60 max(620, 78*K+200) 420],'Color','w');
ax = axes; hold(ax,'on');
cols = repmat([.45 .60 .80], K, 1);
cols(pP(ord) >= cfg.alpha, :) = repmat([.80 .40 .35], sum(pP(ord)>=cfg.alpha), 1);
b = bar(ax, 1:K, y(ord), 0.68, 'FaceColor','flat','EdgeColor','none');
b.CData = cols;
if cfg.nboot > 0
    lo = max(y(ord)-ciLo(ord), 0); hi = max(ciHi(ord)-y(ord), 0);
    errorbar(ax, 1:K, y(ord), lo, hi, 'k','linestyle','none','LineWidth',0.8);
end
yline(ax, -log10(cfg.alpha), '--','Color',[0.2 0.2 0.2],'LineWidth',1.2, ...
    'Label',sprintf('p = %g', cfg.alpha),'LabelHorizontalAlignment','right','Interpreter','tex');
yline(ax, -log10(pFull), ':','Color',[0.35 0.35 0.35],'LineWidth',1.4, ...
    'Label',sprintf('full %d-component solution', K), ...
    'LabelHorizontalAlignment','left','Interpreter','tex');
set(ax,'XTick',1:K,'XTickLabel',lbl(ord),'XTickLabelRotation',35, ...
    'TickLabelInterpreter','none','FontSize',9);
xlim(ax,[0.4 K+0.6]);
ytop = max([y(:); -log10(pFull); ciHi(~isnan(ciHi))]);
ylim(ax,[0 ytop*1.18]);
ylabel(ax,'-log_{10} p  of the class effect WITHOUT this component','FontSize',9);
ttl = {'Which component carries reconfiguration dimensionality?', ...
       'low bar = removing it destroys the effect (red = no longer significant)'};
if cfg.nboot > 0
    ttl{end+1} = sprintf(['error bars = %s-bootstrap spread of the plotted ' ...
        'statistic, not a CI'], lower(cfg.bootunit));
end
title(ax, ttl, 'FontSize',10,'FontWeight','bold');
grid(ax,'on'); ax.GridAlpha = 0.12; ax.Layer = 'top';
try, ax.Toolbar.Visible='off'; catch, end
save_fig(cfg.out);

% ---- stats out ----------------------------------------------------------
rank = nan(K,1); rank(ordImp) = (1:K)';
res = struct('labels',{lbl},'ics',nums,'F',F,'p',pA,'p_perm',pP, ...
    'F_full',Ffull,'p_full',pFull,'partShare',partShare,'leadLoad',leadLoad, ...
    'importanceRank',rank,'nLost',nLost,'spearman_part_vs_imp',rhoPart, ...
    'F_share',Fshr,'q_share',qshr,'F_lead',Flead,'q_lead',qlead, ...
    'pOmnibus_share',pOmniShr,'pOmnibus_lead',pOmniLead, ...
    'ciLo',ciLo,'ciHi',ciHi,'winFrac',winFrac,'meanRank',meanRank, ...
    'nboot_ok',nOK,'nboot_skip',nSkip,'bootunit',lower(cfg.bootunit));
save_stats(table(nums(:), string(lbl(:)), rank, F, pA, pP, ...
    repmat(Ffull,K,1), repmat(pFull,K,1), partShare, leadLoad, pP >= cfg.alpha, ...
    Fshr, qshr, Flead, qlead, ciLo, ciHi, winFrac, meanRank, ...
    'VariableNames',{'IC','Label','importanceRank','F_without','p_without', ...
        'pPerm_without','F_full','p_full','partShare','leadEigLoad','losesSignificance', ...
        'F_shareByClass','q_shareByClass','F_leadByClass','q_leadByClass', ...
        'bootLo_negLog10p','bootHi_negLog10p','bootWinFraction','bootMeanRank'}), ...
    'outputs/ica_pr_loio.csv');
end

% =========================================================================
function v = pr_eig(M)
e = eig(M); v = (sum(e.^2)^2) / sum(e.^4);
end

function [F,p] = one_way(y, g, nG)
y = y(:); n = numel(y); gm = mean(y); ssb = 0; ssw = 0;
for k = 1:nG
    m = g==k; nk = sum(m); if nk==0, continue; end
    mk = mean(y(m)); ssb = ssb + nk*(mk-gm)^2; ssw = ssw + sum((y(m)-mk).^2);
end
df1 = nG-1; df2 = n-nG;
F = (ssb/df1)/(ssw/df2); p = 1 - fcdf(F, df1, df2);
end

function q = bh_local(p)
p = p(:); m = numel(p); [ps,ix] = sort(p);
qs = ps.*m./(1:m)';
for i = m-1:-1:1, qs(i) = min(qs(i), qs(i+1)); end
q = nan(m,1); q(ix) = min(qs,1);
end

function pv = omnibus(Y, g, nG, nperm)
% Total between-class sum of squares over all columns of standardised Y, with
% an arm-label permutation null. Column-wise standardisation makes the grand
% mean zero, so the statistic is sum_c n_c * ||mean_c||^2. Permutation is used
% rather than a parametric omnibus because the columns are compositional.
Ys = zscore(Y); nA = size(Ys,1);
st = @(gg) local_ss(Ys, gg, nG);
obs = st(g); c = 0;
for b = 1:nperm, c = c + (st(g(randperm(nA))) >= obs); end
pv = (1+c)/(nperm+1);
end

function s = local_ss(Ys, gg, nG)
s = 0;
for c = 1:nG
    m = gg==c; nc = sum(m); if nc==0, continue; end
    mu = mean(Ys(m,:),1); s = s + nc*sum(mu.^2);
end
end

function y = tern(c,f,h)
if c, y = f(); else, y = h(); end
end
