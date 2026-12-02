function res = ica_icc_bars(datamat_path, varargin)
% ICA_ICC_BARS  Per-component intraclass correlations, with bootstrap intervals.
%
%   ica_icc_bars('data/datamat_ica/datamat.mat')
%   ica_icc_bars(ROI_MAT,'drop',DROP_IC,'names',IC_NAMES)
%   ica_icc_bars(ROI_MAT,'kind','arm')          % just the clustering panel
%
% TWO DIFFERENT ICCs, AND THEY ANSWER DIFFERENT QUESTIONS. Both are drawn, with
% the IC order and separator of the Figure A panels, but do not read them as two
% versions of one number.
%
%   ARM ICC ("clustering"). Of this component's variance across the 1758
%       subjects, what fraction is between ARMS rather than between subjects
%       within an arm? This is the design-effect quantity -- the one that
%       decides whether a subject-level model is honest. It is a property of
%       the data's structure and says nothing about intervention.
%
%   CLASS ICC ("intervention"). Of the variance across the 43 ARM MEANS, what
%       fraction is between the 8 intervention CLASSES rather than between arms
%       within a class? This is the effect-size counterpart of the
%       ica_class_profiles ANOVA.
%
% THE CLASS ICC IS A TRANSFORM OF THAT ANOVA's F, NOT A SECOND RESULT.
% ICC = (F-1)/(F+n0-1) exactly, so it re-expresses the same test on a 0-1 scale
% and adds no evidence. Quote it as an effect size beside the F, never as
% independent support. (Same relationship ica_coupling_pr documents for PR.)
%
% THE STAR MARKS ICC > 0, AND ON THIS DATA IT MARKS EVERY COMPONENT, SO READ
% THE HEIGHT NOT THE STAR. With 43 arms and 1758 subjects the exact test of
% ICC = 0 is F(42, 1715), which an ICC of 0.02 already clears by orders of
% magnitude; the arm bootstrap agrees, since every lower bound is above zero.
% So "all nine components cluster" is the honest reading and the stars do not
% discriminate between them. What varies, and what the figure is actually for,
% is the MAGNITUDE -- a design effect of 1.9 and one of 6.5 have very different
% consequences for any subject-level model, and both are equally starred.
%
% NEGATIVE ICCs ARE NORMAL AND ARE NOT CLAMPED. The one-way random-effects
% estimator goes negative whenever MS_between < MS_within, i.e. F < 1, which
% happens by chance for a component with no real group structure. Clamping at
% zero would turn "no evidence of grouping" into "exactly no grouping" and
% would bias every mean taken over components. They are plotted as drawn.
%
% THE ESTIMATOR. One-way random effects with unequal group sizes:
%     n0  = (N - sum(n_i^2)/N) / (k-1)
%     ICC = (MSB - MSW) / (MSB + (n0-1)*MSW)
% n0 is the size-corrected average group size; with groups this unequal (10 to
% 461 subjects per arm) using the plain mean would bias the estimate.
%
% A SUBJECT-LEVEL BOOTSTRAP CANNOT GIVE A VALID INTERVAL FOR EITHER ICC, AND
% THIS FUNCTION DEMONSTRATES IT RATHER THAN HIDING IT. Both ICCs are ratios
% involving BETWEEN-GROUP variance. Resampling subjects WITHIN an arm holds
% every arm fixed, so it carries no information about between-arm variance at
% all -- it only adds a second layer of sampling noise to each arm's mean,
% which inflates the between-arm mean square while the duplicate draws shrink
% the within-arm one. Measured here, the arm ICC comes out biased UP by +0.030
% on average, which is larger than half the width of the interval itself. The
% consequence is that NO form of the interval brackets the estimate: the raw
% percentile interval sits entirely above it (6 of 9 components), and the
% pivotal correction, which shifts by twice the bias, then puts it entirely
% below. A bias that large is not an offset to correct -- it says the
% resampling unit is wrong for the estimand.
%
% SO THE ERROR BARS DEFAULT TO THE ARM CLUSTER BOOTSTRAP ('bootunit','arm'),
% which resamples whole arms within class and is the standard scheme for a
% variance-component ratio. The subject bootstrap is still computed, printed
% beside it and written to the CSV, because the comparison is the point: it
% shows how badly a subject-level interval understates (class ICC) or misplaces
% (arm ICC) the uncertainty on a quantity that lives between clusters.
%
% For the CLASS ICC the arm bootstrap also captures the uncertainty that
% actually dominates -- WHICH ARMS were run, with three classes having only
% three arms each -- which a within-arm resample cannot see at all.
%
% 'citype' selects 'basic' (pivotal, bias-corrected, default) or 'percentile'.
% The measured bias is printed either way.
%
% Loadings are NOT centered. Both questions are about between-group variance,
% so study- or arm-centering would remove the quantity being estimated.
%
% Name-value options:
%   'drop'      ICs to exclude, e.g. {'IC10'} or [10] (default none)
%   'names'     per-IC labels indexed by IC number (default IC<k>)
%   'kind'      'arm' (default), 'class' or 'both' -- which panels to draw
%   'sigtest'   what the star marks: 'F' (default) the exact one-way
%               random-effects test of ICC = 0, BH-corrected across components;
%               'boot' the bootstrap interval excluding zero. See the note on
%               what the star is worth, above.
%   'order'     'contrast' (default) orders ICs by rContrast with a separator
%               at the sign change, matching ica_class_profiles /
%               ica_score_similarity / ica_ic_pain_vs_signature; 'ic' keeps IC
%               order; 'value' sorts by the arm ICC. Display only.
%   'nboot'     bootstrap replicates (default 2000)
%   'cilevel'   interval level (default 95)
%   'citype'    'basic' (default) bias-corrected pivotal interval, or
%               'percentile' for the uncorrected one -- see above
%   'bootunit'  'arm' (default) or 'subject' -- which one the ERROR BARS show;
%               both are always computed, printed and saved. See above for why
%               'subject' is not a valid interval for either ICC.
%   'roi_cells' ROI cache for arm identity (default via ica_roi_cells)
%   'Coverage'/'MinFrac'  passed to ica_roi_cells (defaults 95 / 0.5)
%   'seed'      RNG seed (default 7)
%   'out'       figure stem (default outputs/fig_ica_icc_bars); save_fig writes
%               .png/.fig/.pdf, plus outputs/ica_icc_bars.csv
%
% Returns res with .labels .iccArm .iccClass, their CIs under both bootstrap
% units, the design effects, and the class-ANOVA F each class ICC came from.
%
% See also ICA_CLASS_PROFILES, ICA_COUPLING_PR, ICA_SCORE_SIMILARITY.

p = inputParser;
addParameter(p,'drop',{});
addParameter(p,'names',{});
addParameter(p,'kind','arm',@(x)any(strcmpi(x,{'both','arm','class'})));
addParameter(p,'order','contrast',@(x)any(strcmpi(x,{'contrast','ic','value'})));
addParameter(p,'nboot',2000);
addParameter(p,'cilevel',95);
addParameter(p,'citype','basic',@(x)any(strcmpi(x,{'basic','percentile'})));
addParameter(p,'sigtest','F',@(x)any(strcmpi(x,{'F','boot'})));
addParameter(p,'alpha',0.05);
addParameter(p,'plot',true,@islogical);   % false = compute and return, draw nothing
addParameter(p,'bootunit','arm',@(x)any(strcmpi(x,{'subject','arm'})));
addParameter(p,'roi_cells','');
addParameter(p,'Coverage',95); addParameter(p,'MinFrac',0.5);
addParameter(p,'seed',7);
addParameter(p,'out',nps_path('outputs/fig_ica_icc_bars.png'));
parse(p,varargin{:}); cfg = p.Results;
rng(cfg.seed);
GRP = {'Cognitive','Conditioning','Control','Mindfulness','Placebo','Placebo_C','Remifentanil','Social'};
nG = numel(GRP);

% ---- loadings, components, labels --------------------------------------
D = load(datamat_path,'ica_A','tbl2','ic_align'); T = D.tbl2;
K0 = size(D.ica_A,2);
icAlign = nan(K0,1);
if isfield(D,'ic_align') && numel(D.ic_align)==K0, icAlign = D.ic_align(:); end

drop = cfg.drop; if ~iscell(drop) && ~isnumeric(drop), drop = {drop}; end
if isnumeric(drop), dropn = drop(:)'; else, dropn = cellfun(@(s) sscanf(s,'IC%d'), drop); end
ics = setdiff(1:K0, dropn); K = numel(ics);
assert(K >= 1, 'ica_icc_bars: no components left after dropping');

lbl = cell(1,K);
for a = 1:K
    k = ics(a);
    if k <= numel(cfg.names) && ~isempty(cfg.names{k}), lbl{a} = cfg.names{k};
    else, lbl{a} = sprintf('IC%d',k); end
end
X = zscore(D.ica_A(:,ics));            % NOT centered by arm or study -- see help

% ---- arm identity + class, same reconstruction as ica_class_profiles ----
rc = cfg.roi_cells;
if isempty(rc), rc = ica_roi_cells([], 'Coverage',cfg.Coverage,'MinFrac',cfg.MinFrac); end
S = load(rc,'contrastCells','Group_labels');
ni = cellfun(@(x) size(x,1), S.contrastCells(:));
assert(sum(ni)==height(T), ...
    'ica_icc_bars: ROI cache has %d rows, datamat %d', sum(ni), height(T));
arm = repelem((1:numel(ni))', ni);
nArm = numel(ni);
armClass = strrep(S.Group_labels(:), '+','_');
[tf, armGi] = ismember(armClass, GRP);
assert(all(tf), 'ica_icc_bars: unknown class label(s): %s', strjoin(armClass(~tf),', '));
[~,gi] = max(T{:,GRP},[],2);
assert(isequal(armGi(arm), gi), ...
    ['ica_icc_bars: %d subject rows disagree between the ROI cache arms and ' ...
     'tbl2''s class columns -- the cache and the datamat are out of sync.'], ...
    sum(armGi(arm) ~= gi));

% ---- point estimates ----------------------------------------------------
[iccArm, deffArm, Farm, parm] = deal(nan(K,1));
[iccCls, Fcls, pcls] = deal(nan(K,1));
armMean = zeros(nArm, K);
for a = 1:nArm, armMean(a,:) = mean(X(arm==a,:),1); end
for k = 1:K
    [iccArm(k), n0a, Farm(k), parm(k)] = icc1(X(:,k), arm);
    deffArm(k) = 1 + (n0a-1)*iccArm(k);
    [iccCls(k), ~, Fcls(k), pcls(k)] = icc1(armMean(:,k), armGi);
end
qarm = bh_local(parm); qcls = bh_local(pcls);

% ---- bootstraps ---------------------------------------------------------
% Subject: resample within each arm, keeping arm identity and size.
% Arm:     resample whole arms within class, keeping arms-per-class.
idxArm   = arrayfun(@(a) find(arm==a), 1:nArm, 'UniformOutput',false);
idxClass = arrayfun(@(g) find(armGi==g), 1:nG, 'UniformOutput',false);
bS = struct('arm',nan(cfg.nboot,K),'cls',nan(cfg.nboot,K));
bA = bS;
fprintf('\nbootstrapping (%d reps, 2 units)', cfg.nboot);
for b = 1:cfg.nboot
    % --- subject bootstrap ---
    sel = zeros(size(arm));
    c = 0;
    for a = 1:nArm
        ia = idxArm{a}; m = numel(ia);
        sel(c+1:c+m) = ia(randi(m,m,1)); c = c + m;
    end
    Xb = X(sel,:);                      % arm vector is unchanged by construction
    amB = zeros(nArm,K);
    for a = 1:nArm, amB(a,:) = mean(Xb(arm==a,:),1); end
    for k = 1:K
        bS.arm(b,k) = icc1(Xb(:,k), arm);
        bS.cls(b,k) = icc1(amB(:,k), armGi);
    end
    % --- arm cluster bootstrap: whole arms, resampled within class ---
    pick = []; pickG = [];
    for g = 1:nG
        ig = idxClass{g}; m = numel(ig);
        pick = [pick; ig(randi(m,m,1))]; %#ok<AGROW>
        pickG = [pickG; repmat(g,m,1)];  %#ok<AGROW>
    end
    for k = 1:K
        bA.cls(b,k) = icc1(armMean(pick,k), pickG);
    end
    rows = vertcat(idxArm{pick});
    armRep = repelem((1:numel(pick))', ni(pick));
    for k = 1:K
        bA.arm(b,k) = icc1(X(rows,k), armRep);
    end
    if mod(b, max(1,round(cfg.nboot/20)))==0, fprintf('.'); end
end
fprintf(' done\n');

al = (100-cfg.cilevel)/2;
basic = strcmpi(cfg.citype,'basic');
[ciSarm, pcSarm, biasSarm] = boot_ci(bS.arm, iccArm, al, basic);
[ciScls, pcScls, biasScls] = boot_ci(bS.cls, iccCls, al, basic);
[ciAarm, pcAarm, biasAarm] = boot_ci(bA.arm, iccArm, al, basic); %#ok<ASGLU>
[ciAcls, pcAcls, biasAcls] = boot_ci(bA.cls, iccCls, al, basic); %#ok<ASGLU>

% ---- report -------------------------------------------------------------
fprintf('\n== per-IC intraclass correlation (%d components) ==\n', K);
fprintf('   ARM ICC   = between-arm share of subject variance (clustering)\n');
fprintf('   CLASS ICC = between-class share of ARM-MEAN variance (intervention)\n');
fprintf('   CIs are %g%% %s; negative ICCs are not clamped\n', cfg.cilevel, ...
    ternary_local(basic,'pivotal (bias-corrected)','percentile (UNCORRECTED)'));
fprintf(['   within-arm resampling biases the ARM ICC up by %+.3f on average ' ...
         '(max %+.3f);\n   that is the resampling scheme, not an effect -- see the help\n'], ...
    mean(biasSarm), max(biasSarm));
fprintf('\n-- ARM ICC: how non-independent subjects within an arm are --\n');
fprintf('%-12s %8s %6s %10s %10s   %-22s %-22s\n', ...
    'IC','armICC','DEff','F(42,1715)','q','[ARM boot CI]','[subject boot CI]');
for k = 1:K
    fprintf('%-12s %+8.3f %6.2f %10.2f %10.2g   [%+6.3f %+6.3f]%s    [%+6.3f %+6.3f]%s\n', ...
        lbl{k}, iccArm(k), deffArm(k), Farm(k), qarm(k), ciAarm(k,1), ciAarm(k,2), ...
        brack(iccArm(k), ciAarm(k,:)), ciSarm(k,1), ciSarm(k,2), ...
        brack(iccArm(k), ciSarm(k,:)));
end
fprintf('\n-- CLASS ICC: between-class share of arm-mean variance --\n');
fprintf('%-12s %8s %8s   %-22s %-22s\n','IC','classICC','F(7,35)','[ARM boot CI]','[subject boot CI]');
for k = 1:K
    fprintf('%-12s %+8.3f %8.2f   [%+6.3f %+6.3f]%s    [%+6.3f %+6.3f]%s\n', ...
        lbl{k}, iccCls(k), Fcls(k), ciAcls(k,1), ciAcls(k,2), ...
        brack(iccCls(k), ciAcls(k,:)), ciScls(k,1), ciScls(k,2), ...
        brack(iccCls(k), ciScls(k,:)));
end
fprintf('\n   (!) = the interval does not contain the point estimate\n');
nBadS = sum(~arrayfun(@(k) inrange(iccArm(k), ciSarm(k,:)), (1:K)'));
nBadA = sum(~arrayfun(@(k) inrange(iccArm(k), ciAarm(k,:)), (1:K)'));
fprintf(['   arm ICC: %d/%d subject-bootstrap intervals miss the estimate, ' ...
         'vs %d/%d for the arm bootstrap.\n'], nBadS, K, nBadA, K);
fprintf('   subject-bootstrap bias on the arm ICC: %+.3f mean, %+.3f max.\n', ...
    mean(biasSarm), max(biasSarm));
wS = mean(ciScls(:,2)-ciScls(:,1)); wA = mean(ciAcls(:,2)-ciAcls(:,1));
fprintf(['   class ICC interval width: subject %.3f vs ARM %.3f (%.1fx). The subject\n' ...
         '   resample holds the arm means nearly fixed and cannot see which arms were run.\n'], ...
    wS, wA, wA/max(wS,eps));
fprintf('   ERROR BARS SHOW THE %s BOOTSTRAP.\n', upper(cfg.bootunit));

% ---- what gets a star ---------------------------------------------------
if strcmpi(cfg.sigtest,'F')
    sigArm = qarm < cfg.alpha;              sigCls = qcls < cfg.alpha;
    sigName = sprintf('BH q < %g, F test of ICC = 0', cfg.alpha);
else
    sigArm = ciAarm(:,1) > 0 | ciAarm(:,2) < 0;
    sigCls = ciAcls(:,1) > 0 | ciAcls(:,2) < 0;
    sigName = sprintf('%g%% bootstrap interval excludes 0', cfg.cilevel);
end
fprintf('\n   star: %s -- arm %d/%d, class %d/%d\n', sigName, ...
    sum(sigArm), K, sum(sigCls), K);
if all(sigArm)
    fprintf(['   every component is starred, so the star does not discriminate.\n' ...
             '   Read the HEIGHT: design effects run %.1f to %.1f.\n'], ...
             min(deffArm), max(deffArm));
end

% ---- display order ------------------------------------------------------
rcAl = icAlign(ics(:));
switch lower(cfg.order)
    case 'contrast'
        if all(isnan(rcAl))
            warning('ica_icc_bars:noAlign','no ic_align; keeping IC order'); ord = (1:K)';
        else
            [~,ord] = sort(rcAl,'descend','MissingPlacement','last');
        end
    case 'value', [~,ord] = sort(iccArm,'descend');
    otherwise,    ord = (1:K)';
end
ord = ord(:)'; nPos = sum(rcAl > 0);
useSep = strcmpi(cfg.order,'contrast') && nPos > 0 && nPos < K;

% ---- figure -------------------------------------------------------------
showArm = any(strcmpi(cfg.kind,{'both','arm'}));
showCls = any(strcmpi(cfg.kind,{'both','class'}));
nPan = showArm + showCls;
if strcmpi(cfg.bootunit,'subject'), eArm = ciSarm; eCls = ciScls; ebName = 'subject';
else,                               eArm = ciAarm; eCls = ciAcls; ebName = 'arm'; end

if cfg.plot
figure('Position',[60 60 max(560, 74*K+180)*nPan max(430, 380)],'Color','w');
pan = 0;
if showArm
    pan = pan + 1; ax = subplot(1,nPan,pan);
    draw_panel(ax, iccArm(ord), eArm(ord,:), sigArm(ord), lbl(ord), [.35 .5 .78], ...
        useSep, nPos, 'arm ICC  (between-arm share of subject variance)', ...
        sprintf('CLUSTERING: how non-independent subjects are\n(%s bootstrap, %g%% %s CI; * = %s)', ...
            ebName, cfg.cilevel, lower(cfg.citype), sigName));
end
if showCls
    pan = pan + 1; ax = subplot(1,nPan,pan);
    draw_panel(ax, iccCls(ord), eCls(ord,:), sigCls(ord), lbl(ord), [.85 .55 .35], ...
        useSep, nPos, 'class ICC  (between-class share of arm-mean variance)', ...
        sprintf('INTERVENTION: a transform of the class-profile F\n(%s bootstrap, %g%% %s CI; * = %s)', ...
            ebName, cfg.cilevel, lower(cfg.citype), sigName));
end
save_fig(cfg.out);
end

% ---- stats out ----------------------------------------------------------
row = nan(K,1); row(ord) = (1:K)';
res = struct('labels',{lbl},'ics',ics,'iccArm',iccArm,'iccClass',iccCls, ...
    'deffArm',deffArm,'F',Fcls,'p',pcls,'rContrast',rcAl,'order',ord(:),'row',row, ...
    'ci_arm_subjboot',ciSarm,'ci_arm_armboot',ciAarm, ...
    'ci_class_subjboot',ciScls,'ci_class_armboot',ciAcls,'nboot',cfg.nboot, ...
    'F_arm',Farm,'p_arm',parm,'q_arm',qarm,'sig_arm',sigArm,'sig_class',sigCls, ...
    'sigName',sigName);
save_stats(table(ics(:), string(lbl(:)), row, rcAl, ...
    iccArm, ciSarm(:,1), ciSarm(:,2), pcSarm(:,1), pcSarm(:,2), biasSarm, ...
    ciAarm(:,1), ciAarm(:,2), deffArm, Farm, parm, qarm, sigArm, ...
    iccCls, ciScls(:,1), ciScls(:,2), ciAcls(:,1), ciAcls(:,2), biasScls, ...
    Fcls, pcls, ...
    'VariableNames',{'IC','Label','displayRow','rContrast', ...
        'iccArm','iccArm_subjLo','iccArm_subjHi', ...
        'iccArm_subjLo_pct','iccArm_subjHi_pct','iccArm_bootBias', ...
        'iccArm_armLo','iccArm_armHi','DEff','F_arm','p_arm','q_arm','sig_arm', ...
        'iccClass','iccClass_subjLo','iccClass_subjHi', ...
        'iccClass_armLo','iccClass_armHi','iccClass_bootBias', ...
        'F_class','p_class'}), ...
    'outputs/ica_icc_bars.csv');
end

% =========================================================================
function [ci, pc, bias] = boot_ci(bs, th, al, basic)
% pc   raw percentile interval
% ci   pivotal ("basic") interval when asked: [2*th - qHi, 2*th - qLo].
% bias mean(bootstrap) - estimate, which is what the pivotal form cancels.
th = th(:);
qLo = prctile(bs, al,     1)';
qHi = prctile(bs, 100-al, 1)';
pc  = [qLo qHi];
bias = mean(bs,1)' - th;
if basic, ci = [2*th - qHi, 2*th - qLo]; else, ci = pc; end
end

function y = ternary_local(c,a,b)
if c, y = a; else, y = b; end
end

function q = bh_local(p)
p = p(:); m = numel(p); [ps,ix] = sort(p);
qs = ps.*m./(1:m)';
for i = m-1:-1:1, qs(i) = min(qs(i), qs(i+1)); end
q = nan(m,1); q(ix) = min(qs,1);
end

function t = inrange(v, ci)
t = v >= min(ci) && v <= max(ci);
end

function s = brack(v, ci)
% Flag an interval that fails to contain its own point estimate -- the symptom
% of a resampling unit that cannot see the variance component being estimated.
if inrange(v, ci), s = '   '; else, s = '(!)'; end
end

% -------------------------------------------------------------------------
function draw_panel(ax, v, ci, sig, lbl, col, useSep, nPos, ylab, ttl)
K = numel(v);
bar(ax, 1:K, v, 0.68, 'FaceColor',col, 'EdgeColor','none'); hold(ax,'on');
lo = max(v-ci(:,1), 0); hi = max(ci(:,2)-v, 0);   % errorbar needs non-negative arms
errorbar(ax, 1:K, v, lo, hi, 'k','linestyle','none','LineWidth',0.8);
yline(ax, 0, 'k-');
if useSep
    xline(ax, nPos+0.5, '-', 'Color',[0.15 0.15 0.15], 'LineWidth',1.6);
end
set(ax,'XTick',1:K,'XTickLabel',lbl,'XTickLabelRotation',35, ...
    'TickLabelInterpreter','none','FontSize',9);
xlim(ax,[0.4 K+0.6]);
ylabel(ax, ylab, 'FontSize',9);
title(ax, ttl, 'FontSize',10,'FontWeight','bold');
grid(ax,'on'); ax.GridAlpha = 0.12; ax.Layer = 'top';

% Stars above the upper cap, with headroom made for them. A bar plot keeps its
% stars; the value itself is in the CSV.
top = max([v(:)+hi(:); 0]); bot = min([v(:)-lo(:); 0]);
pad = 0.10*max(top-bot, eps);
ylim(ax, [bot - 0.05*max(top-bot,eps), top + 1.8*pad]);
for k = 1:K
    if sig(k)
        text(ax, k, v(k)+hi(k) + 0.35*pad, '*', 'HorizontalAlignment','center', ...
            'FontSize',14,'FontWeight','bold');
    end
end
try, ax.Toolbar.Visible='off'; catch, end
end

% -------------------------------------------------------------------------
function [icc, n0, F, pv] = icc1(x, g)
% One-way random-effects ICC with unequal group sizes. NOT clamped at zero:
% MSB < MSW is a real outcome and means no detectable grouping.
x = x(:); g = g(:);
ok = isfinite(x); x = x(ok); g = g(ok);
[ug,~,gi] = unique(g);
k = numel(ug); N = numel(x);
icc = NaN; n0 = NaN; F = NaN; pv = NaN;
if k < 2 || N <= k, return; end
ni = accumarray(gi,1);
mu = accumarray(gi,x,[],@mean);
gm = mean(x);
SSB = sum(ni .* (mu - gm).^2);
SSW = sum((x - mu(gi)).^2);
MSB = SSB/(k-1); MSW = SSW/(N-k);
n0 = (N - sum(ni.^2)/N) / (k-1);
den = MSB + (n0-1)*MSW;
if den ~= 0, icc = (MSB - MSW)/den; end
if MSW > 0
    F = MSB/MSW; pv = 1 - fcdf(F, k-1, N-k);
end
end
