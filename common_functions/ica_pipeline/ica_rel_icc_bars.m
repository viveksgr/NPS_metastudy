function res = ica_rel_icc_bars(datamat_path, varargin)
% ICA_REL_ICC_BARS  One figure, two panels: between-study map reliability and
% between-arm ICC, each as a simple ranked bar chart over ALL components.
%
%   ica_rel_icc_bars('data/datamat_ica/datamat.mat')
%   ica_rel_icc_bars(ROI_MAT,'names',IC_NAMES,'thr',0.45)
%
% This is the compact version of ica_reliability_bar + ica_icc_bars. It does not
% recompute anything: it calls both with 'plot',false and draws their results
% together, so there is one implementation of each statistic.
%
%   LEFT   between-study split-half reliability. The most conservative of the
%          three granularities ica_reliability_bar can produce -- the 37 studies
%          split into disjoint halves, ICA re-run on each, maps matched by
%          |spatial corr|. "Does this component reproduce across independent
%          papers?" This is the number REL_THR applies to.
%   RIGHT  between-arm ICC. Of a component's variance across subjects, the share
%          that is between ARMS. "How non-independent are subjects within an
%          acquisition?" The clustering coefficient, not an intervention effect.
%
% ALL COMPONENTS ARE SHOWN, including any the selection drops, because the point
% of the left panel is to justify that decision -- a figure that has already
% removed the dropped component cannot show why it was removed.
%
% THE TWO PANELS ANSWER DIFFERENT QUESTIONS AND THEIR ERROR BARS ARE DIFFERENT
% OBJECTS. Reliability bars are SD ACROSS SPLITS -- how much the number moves
% with the luck of the split, which is the relevant instability for a threshold
% decision, but not an interval on a parameter. ICC bars are a 95% ARM CLUSTER
% BOOTSTRAP interval. Do not compare the two widths.
%
% ORDERING. 'sort','each' (default) ranks each panel by its own value, so each
% reads as a clean ranking -- which is what a ranked bar chart is for, and what
% makes "decreasing order" true of both. The cost is that a component is NOT in
% the same position in the two panels, so do not read across. 'sort','shared'
% puts both in the left panel's order if you would rather be able to.
%
% Name-value options:
%   'drop'      components to EXCLUDE (default {} -- show everything)
%   'names'     per-IC labels indexed by IC number
%   'thr'       dashed line on the reliability panel (default [] = none); pass
%               REL_THR so the figure shows what the cut keeps
%   'sort'      'each' (default) or 'shared'
%   'nRep'      split-half repetitions (default 15)
%   'nboot'     ICC bootstrap replicates (default 2000)
%   'basis'     'roi' (default) or 'voxel', passed to ica_reliability_bar
%   'Coverage'/'MinFrac'  defaults 95 / 0.5
%   'out'       figure stem (default outputs/fig_ica_rel_icc_bars); save_fig
%               writes .png/.fig/.pdf, plus outputs/ica_rel_icc_bars.csv
%
% See also ICA_RELIABILITY_BAR, ICA_ICC_BARS, ICA_DROP_BELOW.

p = inputParser;
addParameter(p,'drop',{});
addParameter(p,'names',{});
addParameter(p,'thr',[]);
addParameter(p,'sort','each',@(x)any(strcmpi(x,{'each','shared'})));
addParameter(p,'nRep',15);
addParameter(p,'nboot',2000);
addParameter(p,'basis','roi');
addParameter(p,'Coverage',95); addParameter(p,'MinFrac',0.5);
addParameter(p,'seed',7);
addParameter(p,'out',nps_path('outputs/fig_ica_rel_icc_bars.png'));
parse(p,varargin{:}); cfg = p.Results;
COV = {'Coverage',cfg.Coverage,'MinFrac',cfg.MinFrac};

% ---- the two statistics, each from its own function --------------------
R = ica_reliability_bar(datamat_path, cfg.basis, 'names',cfg.names, ...
    'nRep',cfg.nRep, 'splits',{'study'}, 'plot',false, 'seed',cfg.seed, COV{:});
I = ica_icc_bars(datamat_path, 'drop',cfg.drop, 'names',cfg.names, ...
    'kind','arm', 'bootunit','arm', 'nboot',cfg.nboot, 'plot',false, ...
    'seed',cfg.seed, COV{:});

% ica_reliability_bar runs over every fitted component; ica_icc_bars honours
% 'drop'. Align them on the components the ICC side actually has.
Kall = numel(R.between);
keep = I.ics(:);                      % IC numbers present in both
assert(all(keep >= 1 & keep <= Kall), 'ica_rel_icc_bars: component index mismatch');
lbl  = I.labels;
rel  = R.between(keep);   relSD = R.sd_between(keep);
icc  = I.iccArm;          iccCI = I.ci_arm_armboot;
sig  = I.sig_arm;         deff  = I.deffArm;
K    = numel(keep);

% ---- order --------------------------------------------------------------
[~, oRel] = sort(rel, 'descend');
if strcmpi(cfg.sort,'shared'), oIcc = oRel; else, [~, oIcc] = sort(icc, 'descend'); end

fprintf('\n== reliability and clustering, %d components ==\n', K);
fprintf('%-12s %22s %10s %22s %6s\n', ...
    'IC','between-study rel (SD)','kept','arm ICC [95%% boot]','DEff');
for j = oRel(:)'
    kp = '';
    if ~isempty(cfg.thr), kp = tern(rel(j) >= cfg.thr, 'keep', 'DROP'); end
    fprintf('%-12s %14.3f +-%.3f %10s %10.3f [%+.3f %+.3f] %6.2f\n', ...
        lbl{j}, rel(j), relSD(j), kp, icc(j), iccCI(j,1), iccCI(j,2), deff(j));
end
if ~isempty(cfg.thr)
    fprintf('\n   at REL_THR = %.2f: %d of %d components kept\n', ...
        cfg.thr, sum(rel >= cfg.thr), K);
end
rho = corr(rel, icc, 'type','Spearman');
fprintf('   Spearman(reliability, arm ICC) over %d components = %+.2f\n', K, rho);
fprintf(['   These are independent properties -- a component can be perfectly\n' ...
         '   reproducible and barely clustered, or the reverse.\n']);

% ---- figure -------------------------------------------------------------
figure('Position',[60 60 max(980, 88*K+320) 430],'Color','w');

ax1 = subplot(1,2,1);
bar(ax1, 1:K, rel(oRel), 0.68, 'FaceColor',[.85 .55 .35],'EdgeColor','none');
hold(ax1,'on');
errorbar(ax1, 1:K, rel(oRel), relSD(oRel), 'k','linestyle','none','LineWidth',0.8);
if ~isempty(cfg.thr)
    yline(ax1, cfg.thr, '--', 'Color',[0.25 0.25 0.25],'LineWidth',1.2, ...
        'Label',sprintf('REL\\_THR = %.2f',cfg.thr), ...
        'LabelHorizontalAlignment','left','Interpreter','tex');
end
style_panel(ax1, lbl(oRel), 'split-half reliability  (|spatial corr|)', ...
    {'BETWEEN-STUDY map reliability', 'error bars = SD across splits'});
ylim(ax1,[0 1.02]);

ax2 = subplot(1,2,2);
bar(ax2, 1:K, icc(oIcc), 0.68, 'FaceColor',[.35 .5 .78],'EdgeColor','none');
hold(ax2,'on');
lo = max(icc(oIcc)-iccCI(oIcc,1), 0); hi = max(iccCI(oIcc,2)-icc(oIcc), 0);
errorbar(ax2, 1:K, icc(oIcc), lo, hi, 'k','linestyle','none','LineWidth',0.8);
yline(ax2, 0, 'k-');
style_panel(ax2, lbl(oIcc), 'arm ICC  (between-arm share of subject variance)', ...
    {'BETWEEN-ARM clustering', 'error bars = 95% arm cluster bootstrap'});
top = max(iccCI(:,2)); pad = 0.12*max(top,eps);
ylim(ax2,[min(0,min(iccCI(:,1)))-0.02, top + 1.6*pad]);
for j = 1:K
    if sig(oIcc(j))
        text(ax2, j, iccCI(oIcc(j),2) + 0.35*pad, '*', ...
            'HorizontalAlignment','center','FontSize',13,'FontWeight','bold');
    end
end
save_fig(cfg.out);

% ---- stats out ----------------------------------------------------------
rowRel = nan(K,1); rowRel(oRel) = (1:K)';
rowIcc = nan(K,1); rowIcc(oIcc) = (1:K)';
kept = true(K,1); if ~isempty(cfg.thr), kept = rel >= cfg.thr; end
res = struct('labels',{lbl},'ics',keep,'reliability',rel,'reliabilitySD',relSD, ...
    'iccArm',icc,'iccCI',iccCI,'deff',deff,'sig',sig,'kept',kept, ...
    'orderRel',oRel(:),'orderIcc',oIcc(:),'spearman',rho);
save_stats(table(keep, string(lbl(:)), rowRel, rowIcc, rel, relSD, kept, ...
    icc, iccCI(:,1), iccCI(:,2), deff, sig, ...
    'VariableNames',{'IC','Label','rankReliability','rankICC', ...
        'betweenStudyRel','betweenStudyRel_SD','keptAtThr', ...
        'iccArm','iccArm_lo','iccArm_hi','DEff','iccSignificant'}), ...
    'outputs/ica_rel_icc_bars.csv');
end

% =========================================================================
function style_panel(ax, lbl, ylab, ttl)
K = numel(lbl);
set(ax,'XTick',1:K,'XTickLabel',lbl,'XTickLabelRotation',40, ...
    'TickLabelInterpreter','none','FontSize',9);
xlim(ax,[0.4 K+0.6]);
ylabel(ax, ylab, 'FontSize',9);
title(ax, ttl, 'FontSize',10,'FontWeight','bold');
grid(ax,'on'); ax.GridAlpha = 0.12; ax.Layer = 'top';
try, ax.Toolbar.Visible='off'; catch, end
end

function y = tern(c,a,b)
if c, y = a; else, y = b; end
end
