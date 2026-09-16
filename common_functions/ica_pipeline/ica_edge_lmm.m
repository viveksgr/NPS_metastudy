function res = ica_edge_lmm(datamat_path, varargin)
% ICA_EDGE_LMM  Which IC-IC connections differ by intervention, tested at the
% ARM level -- an ordinary one-way model, not a permutation test on a
% group-level summary.
%
%   res = ica_edge_lmm('data/datamat_ica/datamat.mat','drop',{'IC10'})
%
% WHAT IS BEING MEASURED (definitions before any number).
%   Each subject has K IC scores, standardised WITHIN STUDY so everything is
%   within-study, matching ica_coupling_graph. For any set of subjects the KxK
%   correlation of those scores across subjects is its "coupling"; K nodes give
%   K(K-1)/2 unique pairs, called edges.
%
%   The outcome here is one number per ARM per edge: that arm's own coupling
%   for that edge, Fisher-z transformed (atanh) so its sampling variance is
%   ~1/(n-3) instead of depending on the correlation's size.
%
%   The model per edge is   z ~ Class   over the arms, i.e. a one-way ANOVA
%   with df = (nClass-1, nArm-nClass). `(1|StudyID)` is also fitted and its SD
%   reported, but most studies contribute a single arm so that component
%   usually sits at zero and the two coincide.
%
% WHY THE ARM AND NOT THE SUBJECT. A per-subject version of coupling does
% exist -- the product z_ia * z_ib averages over a group to exactly that
% group's correlation -- but a subject-level LMM on it CANNOT BE TRUSTED HERE.
% The product has variance ~1 while the between-arm signal is ~0.02, so the
% arm ICC is only 0.008-0.034; with just 43 clusters REML drives that variance
% component to the zero boundary, df2 reverts to ~1758, and the p-values
% inflate by orders of magnitude (one edge: p = 4e-6 subject-level vs 0.076 at
% the arm level). Averaging the product within arm -- which simply gives that
% arm's correlation -- removes the problem entirely. Aggregate first, then model.
%
% ARMS ARE UNWEIGHTED by default: one acquisition is one observation, the
% conservative meta-analytic unit used everywhere else in this pipeline. Set
% 'weighted',true for the inverse-variance (n-3) version as a robustness check;
% that lets the largest arm dominate, which is why it is not the default.
%
% TWO CORRECTIONS ACROSS THE 36 EDGES, both reported:
%   BH-FDR on the parametric p, and a MAX-F permutation test (arm class labels
%   shuffled, the largest F across all edges collected each time). The max-F
%   version is exact, assumption-free and accounts for the edges being
%   correlated; BH is the familiar one. Read them together.
%
% Name-value options:
%   'drop'      ICs to exclude; match ica_coupling_graph / ica_coupling_style
%   'names'     per-IC labels indexed by IC number
%   'minArmN'   smallest arm that gets its own coupling matrix (default 20)
%   'weighted'  inverse-variance weight arms by (n-3) (default false)
%   'nperm'     permutations for the max-F null (default 5000; 0 skips)
%   'seed'      RNG seed (default 7)
%   'roi_cells' ROI cache for arm identity (default via ica_roi_cells)
%   'Coverage'/'MinFrac'  passed to ica_roi_cells (defaults 95 / 0.5)
%   'out'       figure stem (default outputs/fig_ica_edge_lmm)
%
% Writes outputs/ica_edge_lmm.csv (per edge: F, df, p, q, max-F p, per-class
% means) and outputs/ica_edge_lmm_arms.csv (the arm x edge table it modelled).
%
% See also ICA_COUPLING_GRAPH, ICA_COUPLING_STYLE, ICA_COUPLING_PSEUDO.

p = inputParser;
addParameter(p,'drop',{});
addParameter(p,'names',{});
addParameter(p,'minArmN',20);
addParameter(p,'weighted',false,@islogical);
addParameter(p,'nperm',5000);
addParameter(p,'seed',7);
addParameter(p,'roi_cells','');
addParameter(p,'Coverage',95); addParameter(p,'MinFrac',0.5);
addParameter(p,'out',nps_path('outputs/fig_ica_edge_lmm.png'));
parse(p,varargin{:}); cfg = p.Results; rng(cfg.seed);
GRP = {'Cognitive','Conditioning','Control','Mindfulness','Placebo','Placebo_C','Remifentanil','Social'};
nG = numel(GRP);

% ---- data --------------------------------------------------------------
D = load(datamat_path,'tbl2','cl_mat'); T = D.tbl2; cl = D.cl_mat;
v = T.Properties.VariableNames; ish = startsWith(v,'IC');
nums = cellfun(@(x) sscanf(x,'IC%d'), v(ish)); [~,o] = sort(nums);
icv = v(ish); icv = icv(o); nums = nums(o);
drop = cfg.drop; if ~iscell(drop) && ~isnumeric(drop), drop = {drop}; end
if isnumeric(drop), keep = ~ismember(nums,drop(:)'); else, keep = ~ismember(icv,drop); end
icv = icv(keep); nums = nums(keep); K = numel(icv);

IC = T{:,icv}; sid = double(T.StudyID);
Z = IC;
for s = unique(sid)'
    m = sid==s; Z(m,:) = (IC(m,:) - mean(IC(m,:),1)) ./ std(IC(m,:),0,1);
end

rc = cfg.roi_cells;
if isempty(rc), rc = ica_roi_cells([], 'Coverage',cfg.Coverage,'MinFrac',cfg.MinFrac); end
S = load(rc,'contrastCells','Group_labels');
ni = cellfun(@(x) size(x,1), S.contrastCells(:));
assert(sum(ni)==height(T), 'ica_edge_lmm: ROI cache %d rows, datamat %d', sum(ni), height(T));
arm = repelem((1:numel(ni))', ni);
armClass = strrep(S.Group_labels(:),'+','_'); [tf, armGi] = ismember(armClass, GRP);
assert(all(tf), 'ica_edge_lmm: unknown class label(s)');
nArm = numel(ni);

lbl = cell(1,K);
for k = 1:K
    id = nums(k);
    if id <= numel(cfg.names) && ~isempty(cfg.names{id}), lbl{k} = cfg.names{id};
    else, lbl{k} = sprintf('IC%d',id); end
end
iu = find(triu(true(K),1)); [ei,ej] = ind2sub([K K], iu); nE = numel(iu);

% ---- one Fisher-z per arm per edge -------------------------------------
use = find(ni >= cfg.minArmN);
Y = nan(numel(use), nE); armStudy = nan(numel(use),1);
for a = 1:numel(use)
    r = corr(Z(arm==use(a),:));
    Y(a,:) = atanh(max(min(r(iu),0.999),-0.999))';
    armStudy(a) = sid(find(arm==use(a),1));
end
g = armGi(use); nA = numel(use);
w = ones(nA,1); if cfg.weighted, w = ni(use)-3; end

fprintf('\n=== arm-level edge model: %d arms (n >= %d), %d edges, %d classes ===\n', ...
    nA, cfg.minArmN, nE, nG);
fprintf('arms per class: %s\n', strjoin(compose('%s %d', string(GRP(:)), accumarray(g,1,[nG 1])), ' | '));
assert(nA > nG, 'ica_edge_lmm: %d arms cannot support %d classes', nA, nG);

% ---- one-way F per edge (fast, vectorised over edges) ------------------
[F, df1, df2] = oneway_F(Y, g, nG, w);
pv = 1 - fcdf(F, df1, df2);
q  = bh(pv);

% ---- max-F permutation: exact, and handles the edges being correlated --
pmax = nan(nE,1); pOmni = NaN;
if cfg.nperm > 0
    Fn = nan(cfg.nperm, nE);
    for t = 1:cfg.nperm
        Fn(t,:) = oneway_F(Y, g(randperm(nA)), nG, w);
    end
    mx = max(Fn, [], 2, 'omitnan');
    pmax = arrayfun(@(e) (1+sum(mx >= F(e)))/(cfg.nperm+1), (1:nE)');
    pOmni = (1 + sum(mx >= max(F))) / (cfg.nperm+1);   % same thing for the best edge
end

% ---- does the study level matter? (usually not: 1 arm per study) -------
Tl = table(categorical(GRP(g)'), categorical(armStudy), 'VariableNames',{'Class','StudyID'});
Tl.Class = reordercats(Tl.Class, GRP);
studySD = nan(nE,1); pLME = nan(nE,1);
for e = 1:nE
    Tl.z = Y(:,e);
    try
        lm = fitlme(Tl,'z ~ Class + (1|StudyID)');
        a = anova(lm,'DFMethod','satterthwaite');
        pLME(e) = a.pValue(strcmp(a.Term,'Class'));
        [~,~,re] = covarianceParameters(lm); studySD(e) = re{1}.Estimate(1);
    catch
    end
end
fprintf('study SD across edges: median %.3g  (0 => the LMM reduces to the one-way above)\n', ...
    median(studySD,'omitnan'));
fprintf('max |p_LMM - p_ANOVA| across edges: %.4f\n', max(abs(pLME - pv)));

% ---- per-class mean coupling for each edge -----------------------------
M = nan(nE, nG);
for k = 1:nG, M(:,k) = mean(Y(g==k,:),1,'omitnan')'; end

fprintf('\n%-11s %-11s %7s %9s %9s %9s\n','nodeA','nodeB','F','p','q(BH)','p(maxF)');
[~,ord] = sort(pv);
for i = 1:min(10,nE)
    e = ord(i);
    fprintf('%-11s %-11s %7.2f %9.2e %9.3f %9.3f%s\n', lbl{ei(e)}, lbl{ej(e)}, ...
        F(e), pv(e), q(e), pmax(e), tern(q(e)<0.05,'  *',''));
end
fprintf('\nedges with a Class effect: p<.05 %d/%d | BH q<.05 %d/%d | max-F p<.05 %d/%d\n', ...
    sum(pv<0.05), nE, sum(q<0.05), nE, sum(pmax<0.05), nE);
fprintf('omnibus (best edge vs max-F null): p = %.4f\n', pOmni);

res = struct('labels',{lbl},'edgeI',ei,'edgeJ',ej,'F',F,'df1',df1,'df2',df2, ...
    'p',pv,'q',q,'pmax',pmax,'pOmni',pOmni,'classMean',M,'classes',{GRP}, ...
    'nArm',nA,'armClass',g,'Y',Y,'studySD',studySD,'weighted',cfg.weighted);

% ---- figure: significance matrix + the top edges -----------------------
figure('Position',[50 50 1250 540],'Color','w');
axm = axes('Position',[0.07 0.15 0.36 0.74]);
Lp = nan(K); Lp(iu) = -log10(pv); Lp = max(Lp, Lp');
imagesc(axm, Lp, 'AlphaData', ~isnan(Lp)); set(axm,'Color',[.94 .94 .94]);
colormap(axm, flipud(gray(64))); cb = colorbar(axm); cb.Label.String = '-log_{10} p  (Class effect)';
axis(axm,'square');
set(axm,'XTick',1:K,'XTickLabel',lbl,'YTick',1:K,'YTickLabel',lbl, ...
    'XTickLabelRotation',45,'TickLabelInterpreter','none','FontSize',9,'TickLength',[0 0]);
hold(axm,'on');
for e = find(q<0.05)'
    plot(axm, ej(e), ei(e), 'o','MarkerSize',7,'MarkerEdgeColor',[.85 .1 .1],'LineWidth',1.6);
    plot(axm, ei(e), ej(e), 'o','MarkerSize',7,'MarkerEdgeColor',[.85 .1 .1],'LineWidth',1.6);
end
title(axm, {'Which connections differ by intervention', ...
    sprintf('%d arms, one-way per edge, df=(%d,%d); red ring = BH q<.05', nA, df1, df2)}, ...
    'FontSize',10,'FontWeight','bold');

axb = axes('Position',[0.55 0.15 0.40 0.74]); hold(axb,'on');
nsh = min(10,nE); sel = ord(1:nsh);
for i = 1:nsh
    e = sel(nsh-i+1);
    barh(axb, i, -log10(pv(e)), 0.66, 'FaceColor', tern(q(e)<0.05,[.80 .25 .20],[.65 .68 .74]), ...
        'EdgeColor','k','LineWidth',0.4);
end
yl = arrayfun(@(e) sprintf('%s - %s', lbl{ei(e)}, lbl{ej(e)}), sel(end:-1:1), 'UniformOutput',false);
set(axb,'YTick',1:nsh,'YTickLabel',yl,'TickLabelInterpreter','none','FontSize',9);
xline(axb, -log10(0.05), '--', 'Color',[.4 .4 .4]);
ylim(axb,[0.4 nsh+0.6]);
xlabel(axb, '-log_{10} p'); grid(axb,'on'); box(axb,'on');
title(axb, {'Strongest edges', 'red = BH q < .05; dashed = uncorrected p = .05'}, ...
    'FontSize',10,'FontWeight','bold');
try, axm.Toolbar.Visible='off'; axb.Toolbar.Visible='off'; catch, end
save_fig(cfg.out);

% ---- stats out ---------------------------------------------------------
Tout = table(string(lbl(ei))', string(lbl(ej))', F, repmat(df1,nE,1), repmat(df2,nE,1), ...
    pv, q, pmax, 'VariableNames',{'NodeA','NodeB','F','df1','df2','p','q_BH','p_maxF'});
for k = 1:nG, Tout.(matlab.lang.makeValidName(GRP{k})) = M(:,k); end
save_stats(Tout, 'outputs/ica_edge_lmm.csv');

Tarm = array2table(Y, 'VariableNames', ...
    arrayfun(@(e) matlab.lang.makeValidName(sprintf('%s_%s',lbl{ei(e)},lbl{ej(e)})), ...
    (1:nE)', 'UniformOutput',false));
Tarm = [table(use(:), string(GRP(g))', armStudy, ni(use), ...
    'VariableNames',{'arm','Class','StudyID','nSubj'}), Tarm];
save_stats(Tarm, 'outputs/ica_edge_lmm_arms.csv');
end

% =========================================================================
function [F, df1, df2] = oneway_F(Y, g, nG, w)
% One-way F for every column of Y at once. Weighted sums when w is not all
% ones (inverse-variance arms); unweighted is the default everywhere else.
if nargin < 4 || isempty(w), w = ones(size(Y,1),1); end
W = sum(w); gm = sum(w.*Y,1) ./ W;
SSB = zeros(1,size(Y,2)); SSW = zeros(1,size(Y,2)); kUsed = 0;
for k = 1:nG
    m = g==k; if ~any(m), continue; end
    kUsed = kUsed + 1;
    wk = w(m); Wk = sum(wk);
    mk = sum(wk.*Y(m,:),1) ./ Wk;
    SSB = SSB + Wk .* (mk - gm).^2;
    SSW = SSW + sum(wk .* (Y(m,:) - mk).^2, 1);
end
df1 = kUsed - 1; df2 = size(Y,1) - kUsed;
F = (SSB/df1) ./ (SSW/df2);
F = F(:);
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
