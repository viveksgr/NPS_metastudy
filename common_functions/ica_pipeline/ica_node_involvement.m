function res = ica_node_involvement(datamat_path, varargin)
% ICA_NODE_INVOLVEMENT  Which components dominate the coupling reconfiguration?
% Per-component involvement, averaged over arms, with bootstrap intervals.
%
%   ica_node_involvement('data/datamat_ica/datamat.mat','drop',{'IC10'})
%   ica_node_involvement(ROI_MAT,'drop',DROP_IC,'names',IC_NAMES)
%
% WHAT THE Y-AXIS IS, IN WORDS. Every acquisition has its own K x K coupling
% matrix. Subtract the average acquisition's matrix and you have Dev, that
% acquisition's COUPLING CHANGE. Square every entry of Dev and add them up and
% you have the total amount of reconfiguration in that acquisition. Each
% component owns K-1 of the K(K-1)/2 connections. The y-axis is the FRACTION OF
% THAT TOTAL SITTING ON ONE COMPONENT'S CONNECTIONS, averaged over the arms:
%       involvement_k = sum_j Dev(k,j)^2 / sum_all Dev^2
% The diagonal is zeroed, so a component's own variance never enters -- only
% its connections to the others. The denominator runs over the whole matrix,
% which counts each edge from both its endpoints, exactly as the numerators
% do, so the K shares sum to 1 (asserted).
%
% WHAT THE LINE IS, AND WHAT ABOVE AND BELOW MEAN. The dashed line sits at 1/K,
% where every component would be if the reconfiguration were spread evenly over
% all K(K-1)/2 connections.
%   ABOVE  this component's connections carry MORE than their fair share of the
%          acquisition-to-acquisition change in coupling. Reconfiguration runs
%          disproportionately through it -- it is a hub of CHANGE.
%   BELOW  its couplings with the rest are comparatively STABLE from one
%          acquisition to the next; the change happens elsewhere.
%
% THREE THINGS THE Y-AXIS IS NOT.
%   NOT COUPLING STRENGTH. It measures how much a component's connections MOVE,
%       not how strong they are. The two are related but distinct here
%       (Spearman 0.67, Pearson 0.56): acc is the 2nd most strongly coupled
%       component but only 6th most reconfigured, and visual is 5th and 8th.
%       Use 'measure','strength' for the magnitude version.
%   NOT ABSOLUTE -- IT IS COMPOSITIONAL. The shares sum to 1, so one component
%       can only rise if others fall, and "below the line" means "less than its
%       share of this dataset's reconfiguration", not "stable" in any absolute
%       sense. Values are not comparable across datasets or across K.
%   NOT ABOUT INTERVENTION. See below.
%
% It is at least not an artifact of acquisition size: the largest rank
% correlation between an arm's subject count and any component's involvement is
% 0.14. The
% figure reports the mean over the 43 arms with a 95% arm cluster bootstrap.
%
% WHY THIS AND NOT A LEAVE-ONE-OUT. Asking which component carries the CLASS
% DIFFERENCE in dimensionality (ica_pr_loio) is a contrast between 8 classes on
% 43 arms, and bootstrap intervals on it are enormous -- a single leave-one-out
% p ranges over four orders of magnitude across resamples. Involvement is an
% AVERAGE over 43 arms instead of a contrast between 8 groups, so it is
% estimated far more precisely and can carry visible error bars.
%
% THE MEASURE IS COMPOSITIONAL, SO THE BASELINE IS A CONSTRAINT, NOT A NULL.
% The K shares sum to 1, so their mean is exactly 1/K whatever the data say:
% it is arithmetically impossible for every component to sit above the line, or
% every one below it. A component ABOVE 1/K is one the reconfiguration runs
% through preferentially; a component BELOW it is one whose coupling is STABLE
% across acquisitions -- not one that is uninvolved, and not an independent
% finding, because something has to be below once something is above.
%
% The figure therefore highlights only the components ABOVE the line, and the
% line is drawn as a reference rather than as a tested null. The real test of
% "is this profile uneven at all" is the blocked F across components; the
% per-component intervals say which ends of that unevenness are resolved.
%
% WHAT IT DOES AND DOES NOT SAY. It says which components the reconfiguration
% runs through. It says NOTHING about intervention: classes do not differ in
% involvement (0 of 9 components after correction, omnibus permutation p = .41;
% see ica_pr_loio). So this is a description of the topology, not a result about
% analgesia, and the caption must not imply otherwise.
%
% IT IS ALSO BASIS-DEPENDENT, in the way PR_edge is and PR_eig is not: rotating
% the components would redistribute involvement entirely. It is a statement
% about the particular components extracted, so it belongs beside the maps
% rather than beside the invariant results.
%
% INVOLVEMENT IS NOT IMPORTANCE. Across the nine components the rank
% correlation between involvement and the damage done by removing a component
% is only about 0.2. The two agree at the top -- the most involved component is
% also the one whose removal destroys the class effect -- and disagree below it:
% vmPFC-amygdala is second most involved and the LEAST important. Report both or
% neither; reporting involvement alone invites the reader to infer importance.
%
% Name-value options:
%   'drop'      components to exclude (default {})
%   'names'     per-IC labels indexed by IC number
%   'measure'   'devshare' (default, as above); 'lead' uses the mean absolute
%               loading on each arm's leading eigenvector of Dev; 'strength'
%               uses mean |Fisher-z| coupling over the component's edges, which
%               describes the OVERALL graph rather than its reconfiguration
%   'nboot'     bootstrap replicates (default 2000)
%   'cilevel'   percentile interval level (default 95)
%   'order'     'value' (default), 'contrast' (Figure A order) or 'ic'
%   'roi_cells' ROI cache for arm identity (default via ica_roi_cells)
%   'Coverage'/'MinFrac'  defaults 95 / 0.5
%   'out'       figure stem (default outputs/fig_ica_node_involvement)
%
% See also ICA_PR_LOIO, ICA_COUPLING_PR.

p = inputParser;
addParameter(p,'drop',{});
addParameter(p,'names',{});
addParameter(p,'measure','devshare',@(x)any(strcmpi(x,{'devshare','lead','strength'})));
addParameter(p,'nboot',2000);
addParameter(p,'cilevel',95);
addParameter(p,'order','value',@(x)any(strcmpi(x,{'value','contrast','ic'})));
addParameter(p,'roi_cells','');
addParameter(p,'Coverage',95); addParameter(p,'MinFrac',0.5);
addParameter(p,'seed',7);
addParameter(p,'out',nps_path('outputs/fig_ica_node_involvement.png'));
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
assert(sum(ni)==height(T), 'ica_node_involvement: cache %d rows, datamat %d', sum(ni), height(T));
arm = repelem((1:numel(ni))', ni); nA = numel(ni);
[tf,g] = ismember(strrep(S.Group_labels(:),'+','_'), GRP);
assert(all(tf), 'ica_node_involvement: unknown class label(s)');

% ---- per-arm, per-component value --------------------------------------
Ca = nan(K,K,nA);
for i = 1:nA, Ca(:,:,i) = corr(Z(arm==i,:)); end
Cbar = mean(Ca,3,'omitnan');
Y = nan(nA,K);
for i = 1:nA
    Di = Ca(:,:,i) - Cbar; Di(1:K+1:end) = 0;
    switch lower(cfg.measure)
        case 'devshare'
            s = sum(Di.^2,2); Y(i,:) = (s/sum(s))';
        case 'lead'
            [V,E] = eig(Ca(:,:,i) - Cbar); [~,j] = max(abs(diag(E)));
            Y(i,:) = abs(V(:,j))';
        case 'strength'
            Zi = atanh(min(max(Ca(:,:,i),-0.999),0.999)); Zi(1:K+1:end) = 0;
            Y(i,:) = sum(abs(Zi),2)'/(K-1);
    end
end
mu = mean(Y,1)';
if strcmpi(cfg.measure,'devshare')
    assert(all(abs(sum(Y,2)-1) < 1e-9), ...
        ['ica_node_involvement: involvement shares must sum to 1 per arm ' ...
         '(max deviation %.2g) -- the 1/K baseline depends on it'], ...
        max(abs(sum(Y,2)-1)));
end

% baseline: the value every component would take if involvement were equal
switch lower(cfg.measure)
    case 'devshare', base = 1/K; baseName = sprintf('equal share, 1/%d (shares sum to 1)',K);
    case 'lead',     base = 1/sqrt(K); baseName = sprintf('equal loading (1/sqrt %d)',K);
    otherwise,       base = mean(mu);  baseName = 'mean across components';
end

% ---- bootstrap (arms within class, preserving the design) --------------
byClass = arrayfun(@(k) find(g==k), (1:nG)', 'UniformOutput',false);
B = nan(cfg.nboot,K);
fprintf('bootstrapping (%d reps, arms within class)', cfg.nboot);
for b = 1:cfg.nboot
    sel = [];
    for k = 1:nG
        ik = byClass{k}; mk = numel(ik);
        if mk > 0, sel = [sel; ik(randi(mk,mk,1))]; end %#ok<AGROW>
    end
    B(b,:) = mean(Y(sel,:),1);
    if mod(b,max(1,round(cfg.nboot/20)))==0, fprintf('.'); end
end
fprintf(' done\n');
al = (100-cfg.cilevel)/2;
ciLo = prctile(B,al,1)'; ciHi = prctile(B,100-al,1)';
sig = ciLo > base | ciHi < base;        % differs from equal involvement

% ---- do components differ at all? --------------------------------------
% ARM IS A BLOCK, NOT ERROR. Each arm contributes all K values and (for
% 'devshare') they sum to 1, so every arm mean is exactly 1/K and the arm main
% effect carries ZERO sum of squares -- asserted below. A plain one-way over
% the nA*K values therefore does not overstate SSE, but it does count the arm's
% nA-1 degrees of freedom as error, giving df2 = nA*K-K instead of the correct
% (nA-1)(K-1) and inflating F by that ratio. Measured here: the plain one-way
% gives F(8,378) = 3.78, p = 2.8e-4 where the blocked test gives F(8,336) =
% 3.36, p = 1.0e-3, and a permutation shuffling component labels WITHIN each
% arm -- which respects the compositional constraint exactly -- returns
% p = .0016, confirming the blocked df. Conclusion unchanged; report the
% blocked version.
yv = Y(:); gm = mean(yv);
SST = sum((yv-gm).^2);
SSc = nA * sum((mean(Y,1)-gm).^2);        % between components
SSa = K  * sum((mean(Y,2)-gm).^2);        % between arms (0 when shares sum to 1)
SSE = SST - SSc - SSa;
df1 = K-1; df2 = (nA-1)*(K-1);
Fomni = (SSc/df1)/(SSE/df2); pOmni = 1 - fcdf(Fomni, df1, df2);
if strcmpi(cfg.measure,'devshare')
    assert(SSa < 1e-20*max(SST,eps), ...
        ['ica_node_involvement: arm sum of squares should be 0 for a ' ...
         'compositional measure, got %.2g -- the blocked df is wrong if not'], SSa);
end

fprintf('\n== per-component involvement in coupling reconfiguration (%s) ==\n', ...
    lower(cfg.measure));
fprintf('   components differ: F(%d,%d) = %.2f, p = %.2g  (arm as block)\n', df1, df2, Fomni, pOmni);
fprintf(['   reference %s = %.3f\n   ABOVE it: %d of %d (the interpretable end); below: %d\n\n'], ...
    baseName, base, sum(ciLo>base), K, sum(ciHi<base));
[~,oV] = sort(mu,'descend');
fprintf('%-12s %9s %20s %8s\n','IC','mean','[boot CI]','vs base');
for k = oV(:)'
    fprintf('%-12s %9.4f   [%7.4f %7.4f] %8s\n', lbl{k}, mu(k), ciLo(k), ciHi(k), ...
        tern(sig(k), tern(mu(k)>base,'above','below'), '-'));
end

% ---- order --------------------------------------------------------------
switch lower(cfg.order)
    case 'value', ord = oV(:)';
    case 'contrast'
        if all(isnan(icAlign)), ord = 1:K;
        else, [~,ord] = sort(icAlign,'descend','MissingPlacement','last'); ord = ord(:)'; end
    otherwise, ord = 1:K;
end

% ---- figure -------------------------------------------------------------
figure('Position',[60 60 max(620, 76*K+200) 400],'Color','w');
ax = axes; hold(ax,'on');
% Highlight only the components ABOVE the line: a component below it is the
% arithmetic shadow of one above, not a separate result (see the help).
hi = ciLo > base;
cols = repmat([.62 .68 .76], K, 1);
cols(hi(ord),:) = repmat([.20 .42 .70], sum(hi(ord)), 1);
b = bar(ax, 1:K, mu(ord), 0.68, 'FaceColor','flat','EdgeColor','none'); b.CData = cols;
errorbar(ax, 1:K, mu(ord), mu(ord)-ciLo(ord), ciHi(ord)-mu(ord), ...
    'k','linestyle','none','LineWidth',0.8);
yline(ax, base, '--','Color',[0.25 0.25 0.25],'LineWidth',1.2, ...
    'Label',baseName,'LabelHorizontalAlignment','right','Interpreter','none');
set(ax,'XTick',1:K,'XTickLabel',lbl(ord),'XTickLabelRotation',35, ...
    'TickLabelInterpreter','none','FontSize',9);
xlim(ax,[0.4 K+0.6]);
ylim(ax,[0, max(ciHi)*1.12]);
ylabel(ax,'share of squared coupling deviation','FontSize',9);
title(ax,{'Which components does the reconfiguration run through?', ...
    sprintf('mean over %d arms, 95%% arm bootstrap;  components differ F(%d,%d) = %.1f, p = %.1g', ...
        nA, df1, df2, Fomni, pOmni)}, 'FontSize',10,'FontWeight','bold');
grid(ax,'on'); ax.GridAlpha = 0.12; ax.Layer = 'top';
try, ax.Toolbar.Visible='off'; catch, end
save_fig(cfg.out);

% ---- stats out ----------------------------------------------------------
rank = nan(K,1); rank(oV) = (1:K)';
res = struct('labels',{lbl},'ics',nums,'measure',lower(cfg.measure), ...
    'mean',mu,'ciLo',ciLo,'ciHi',ciHi,'base',base,'aboveBase',sig, ...
    'F_components',Fomni,'p_components',pOmni,'rank',rank,'nArm',nA);
save_stats(table(nums(:), string(lbl(:)), rank, mu, ciLo, ciHi, ...
    repmat(base,K,1), sig, repmat(Fomni,K,1), repmat(pOmni,K,1), ...
    'VariableNames',{'IC','Label','rank','involvement','ciLo','ciHi', ...
        'equalBaseline','differsFromBaseline','F_components','p_components'}), ...
    sprintf('outputs/ica_node_involvement_%s.csv', lower(cfg.measure)));
end

% =========================================================================
function y = tern(c,a,b)
if c, if isa(a,'function_handle'), y=a(); else, y=a; end
else,  if isa(b,'function_handle'), y=b(); else, y=b; end, end
end
