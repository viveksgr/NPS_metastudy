function [T, D] = plot_omnibus_f_figure(R, volInfo, armMean, cfg, varargin)
% PLOT_OMNIBUS_F_FIGURE  Subject-level violins at the omnibus-F voxels.
%
%   [T, D] = plot_omnibus_f_figure(Rcls, A.volInfo, A.armMean, cfg)
%   plot_omnibus_f_figure(..., 'ShowArms', false, 'Order', 'name')
%
% The omnibus F says the eight class means differ at 42 insula voxels. This
% shows what that looks like at subject resolution: one violin per class of the
% 1758 subjects' mean contrast over those voxels, in the style of
% plot_group_lmm, with the ARM means overlaid on top.
%
% WHAT IT IS FOR. Not the insula per se -- that result carries little
% conceptual weight on its own. The figure exists to show how little a
% univariate voxelwise analysis recovers: these are the MOST
% class-discriminating voxels in the brain (42 of 177073 survived), and even
% here class explains only ~10% of subject-level variance, and 6 of 7 ADJACENT
% class pairs are separated by |d| < 0.35 -- the visible gradient is almost
% entirely Remifentanil alone (extreme pair d = 1.44, every neighbour flat).
% Those numbers are printed on the figure and returned in D.
%
% No brain slices -- plot_blob_slices / plot_class_glm_maps cover that.
%
% TWO THINGS THIS FIGURE IS NOT, BOTH STATED ON IT
%
% 1. NOT INDEPENDENT EVIDENCE. The voxels were SELECTED because the class means
%    differ there, so of course they differ there. This is a picture of the
%    effect the omnibus already established, at finer resolution -- it is
%    descriptive, and it cannot be used to test the same hypothesis again.
%
% 2. NOT A SUBJECT-LEVEL TEST. With 1758 subjects the violins separate far
%    beyond anything their standard errors would justify, because subjects
%    within an arm are not independent units for a class contrast: class varies
%    only BETWEEN arms. The inference is the arm-level one (n = 43, df 7/35).
%    So no p-values, brackets or subject-level error bars are drawn, and the
%    arm means are shown on top precisely to keep the real evidence base --
%    3 to 11 points per class -- in view next to the hundreds of subjects.
%
% Sign: contrast is analgesia-signed (low minus high pain) and the arm-mean
% insula value correlates +0.88 with arm-mean NPS, so NEGATIVE = less pain
% response. The y axis is inverted so more analgesia is UP.
%
% Inputs
%   R        from run_class_glm (needs .F, .fCrit, .classNames, .nArmPerClass)
%   volInfo  the analysis grid volInfo
%   armMean  nVox x nArm stage-1 maps (for the arm overlay)
%   cfg      from nps_study_config (uses .Group_labels, .cl_mat, .nInterv)
%
% Options
%   'SubjVals'  nSubj x 1 precomputed subject means, with 'ArmIdx'. Default:
%               pulled from data_cell2 via extract_subject_roi_values and
%               cached (the first call takes a few minutes).
%   'ArmIdx'    nSubj x 1 arm index that goes with 'SubjVals'
%   'Cache'     cache path for the extraction
%               (default outputs/omnibusF_subject_values.mat)
%   'ShowArms'  overlay arm means (default true -- do not turn this off for a
%               published figure, it is what stops the violins from implying
%               n = 1758)
%   'Order'     'effect' (default, by class mean) or 'name'
%   'Out'       stem (default 'outputs/fig_omnibus_F')
%   'Res'       raster resolution (default 220)
%   'Verbose'   default true
%
% Output
%   T  cluster table (also written to outputs/omnibus_F_clusters.csv)
%   D  per-class summary: n arms, n subjects, arm mean, subject mean/SD
%
% See also RUN_CLASS_GLM, EXTRACT_SUBJECT_ROI_VALUES, PLOT_BLOB_SLICES,
% PLOT_GROUP_LMM.

p = inputParser;
addParameter(p,'SubjVals',[],@(x)isempty(x)||isnumeric(x));
addParameter(p,'ArmIdx',[],@(x)isempty(x)||isnumeric(x));
addParameter(p,'Cache',nps_path('outputs/omnibusF_subject_values.mat'), ...
    @(x)isempty(x)||ischar(x)||isstring(x));
addParameter(p,'ShowArms',true,@islogical);
addParameter(p,'Order','effect',@(x)any(strcmpi(x,{'effect','name'})));
addParameter(p,'Out',nps_path('outputs/fig_omnibus_F.png'),@(x)ischar(x)||isstring(x));
addParameter(p,'Res',220,@(x)isnumeric(x)&&isscalar(x));
addParameter(p,'Verbose',true,@islogical);
parse(p,varargin{:});
opt = p.Results; vb = opt.Verbose;

ica_add_toolboxes();

% ---- the surviving voxels and their clusters ----
d = R.F; d(~isfinite(d)) = 0; d(d <= R.fCrit) = 0;
iv = d > 0;
nSurv = sum(iv);
assert(nSurv > 0, 'plot_omnibus_f_figure: nothing survives F > %.3f', R.fCrit);

obj = fmri_data(image_vector('volInfo', volInfo, 'dat', d));
rg  = region(obj);
[~, ord] = sort([rg.numVox], 'descend'); rg = rg(ord);
atl = load_atlas('canlab2024_coarse_fmriprep20_2mm');
lab = resample_space(atl, obj).dat(:);

T = table();
for k = 1:numel(rg)
    ix = ismember(volInfo.xyzlist, rg(k).XYZ', 'rows');
    lv = lab(ix); lv = lv(lv > 0); nm = "(unlabelled)";
    if ~isempty(lv)
        uu = unique(lv); cc = accumarray(findgroups(lv), 1);
        [~, bb] = max(cc); nm = string(atl.labels{uu(bb)});
    end
    T = [T; table(k, rg(k).numVox, rg(k).mm_center(1), rg(k).mm_center(2), ...
        rg(k).mm_center(3), max(rg(k).Z), nm, 'VariableNames', ...
        {'cluster','nVox','x_mm','y_mm','z_mm','maxF','region'})]; %#ok<AGROW>
end

% ---- subject-level values over those voxels ----
sv = opt.SubjVals; ai = opt.ArmIdx;
if isempty(sv)
    [sv, ai] = extract_subject_roi_values(iv, cfg, 'Cache', opt.Cache, ...
        'Verbose', vb);
end
sv = double(sv(:)); ai = double(ai(:));
assert(numel(sv) == numel(ai), ...
    'plot_omnibus_f_figure: %d subject values but %d arm indices', numel(sv), numel(ai));

[g, gn] = findgroups(categorical(cellstr(string(cfg.Group_labels(:)))));
gn = cellstr(gn); nC = numel(gn);
g = g(:)';
clsOfSubj = g(ai)';                          % class of each subject

armVal = mean(double(armMean(iv,:)), 1);     % 1 x nArm, the units of inference

D = table(); muS = nan(1,nC); muA = nan(1,nC);
for c = 1:nC
    s = sv(clsOfSubj == c);
    a = armVal(g == c);
    muS(c) = mean(s,'omitnan'); muA(c) = mean(a);
    D = [D; table(string(gn{c}), R.nArmPerClass(c), numel(s), muA(c), ...
        muS(c), std(s,'omitnan'), 'VariableNames', ...
        {'class','nArms','nSubjects','armMean','subjectMean','subjectSD'})]; %#ok<AGROW>
end

% ---- the numbers this figure exists to make ----
% NOT range/SD: a range over 8 classes against a single SD is not a like-for-like
% comparison and overstates separation (1.71 here vs 0.52 for SD/SD). What is
% actually informative is how little of the SUBJECT-level variance class explains
% even at voxels hand-picked for class differences, and how completely ADJACENT
% classes overlap -- the visible gradient is almost entirely one class.
betweenSD = std(muA);
withinSD  = median(D.subjectSD, 'omitnan');
sepRatio  = betweenSD / withinSD;

ok_ = isfinite(sv);
yy = sv(ok_); cc_ = clsOfSubj(ok_);
nn = accumarray(cc_, 1); sm_ = accumarray(cc_, yy);
gm_ = sum(sm_)/sum(nn);
ssb_ = sum(nn .* (sm_./nn - gm_).^2); sst_ = sum((yy - gm_).^2);
eta2Subj = ssb_ / sst_;

% adjacent-pair Cohen d along the class ordering
[~, osrt] = sort(muA);
adjD = nan(1, nC-1);
for k = 1:nC-1
    aa = sv(clsOfSubj == osrt(k)); bb = sv(clsOfSubj == osrt(k+1));
    sp = sqrt((var(aa,'omitnan') + var(bb,'omitnan'))/2);
    adjD(k) = (mean(bb,'omitnan') - mean(aa,'omitnan')) / sp;
end
nFlat = sum(abs(adjD) <= 0.35);
nTested = sum(isfinite(R.t(:,1)));

if strcmpi(opt.Order,'effect'), [~, oc] = sort(muA, 'descend');
else,                          [~, oc] = sort(string(gn)); oc = oc(:)';
end
C = cfg.cl_mat; if size(C,1) < nC, C = lines(nC); end

% ---- draw ----
fig = figure('Color','w','Position',[50 50 1180 560]);
ax = axes('Parent',fig,'Position',[0.085 0.155 0.885 0.70]); hold(ax,'on');

wV = 0.36;
for k = 1:nC
    c = oc(k);
    s = sv(clsOfSubj == c); s = s(isfinite(s));
    if numel(s) > 4
        [f, xi] = ksdensity(s);
        f = f / max(f) * wV;
        patch(ax, [k+f, fliplr(k-f)], [xi, fliplr(xi)], C(c,:), ...
            'FaceAlpha', 0.35, 'EdgeColor', C(c,:)*0.75, 'LineWidth', 0.8);
    end
    % subject median as a short bar inside the violin
    line(ax, k+[-1 1]*wV*0.55, [1 1]*median(s,'omitnan'), ...
        'Color', C(c,:)*0.6, 'LineWidth', 1.6);

    if opt.ShowArms
        a = armVal(g == c);
        jit = (rand(RandStream('twister','Seed',7+k), numel(a),1)-0.5)*0.20;
        scatter(ax, k+jit, a, 46, C(c,:), 'filled', ...
            'MarkerEdgeColor','k', 'LineWidth', 0.7, 'MarkerFaceAlpha', 0.95);
        scatter(ax, k, muA(c), 170, C(c,:), 'filled', 'Marker','diamond', ...
            'MarkerEdgeColor','k', 'LineWidth', 1.2);
    end
end
yline(ax, 0, ':', 'Color', [.5 .5 .5]);

set(ax,'XTick',1:nC,'XTickLabel',gn(oc),'XTickLabelRotation',18, ...
    'TickLabelInterpreter','none','FontSize',10);
xlim(ax,[0.42 nC+0.58]);
set(ax,'YDir','reverse');                    % more analgesia upward
ylabel(ax, {'mean contrast over the 42 omnibus voxels', ...
    'negative = less pain response = more analgesia (up)'}, 'FontSize',10);
box(ax,'off'); grid(ax,'on');

yl = ylim(ax);
for k = 1:nC
    text(ax, k, yl(2), sprintf('%d arms\n%d subj', R.nArmPerClass(oc(k)), ...
        D.nSubjects(oc(k))), 'HorizontalAlignment','center', ...
        'VerticalAlignment','bottom','FontSize',7.5,'Color',[.4 .4 .4]);
end

if opt.ShowArms
    h1 = patch(ax, nan, nan, [.5 .5 .5], 'FaceAlpha',0.35, 'EdgeColor',[.35 .35 .35]);
    h2 = scatter(ax, nan, nan, 46, [.35 .35 .35], 'filled', 'MarkerEdgeColor','k');
    h3 = scatter(ax, nan, nan, 170, [.35 .35 .35], 'filled', 'Marker','diamond', ...
        'MarkerEdgeColor','k');
    legend(ax, [h1 h2 h3], {'subjects (kernel density)','arm means', 'class mean of arms'}, ...
        'Location','southoutside','Orientation','horizontal','Box','off','FontSize',8.5);
end

title(ax, sprintf(['What a univariate voxelwise analysis buys you: %d of %d ' ...
    'voxels (%.3f%%) survive the omnibus F\n' ...
    '\\rm\\fontsize{9.5}and even at those hand-picked voxels class explains only ' ...
    '%.1f%% of subject-level variance; %d of %d adjacent class pairs differ by ' ...
    '|d| < 0.35\n' ...
    '\\fontsize{8}Voxels were selected by that F, so this is descriptive, not ' ...
    'independent evidence. Inference is at ARM level (n = %d, df 7/35): the %d ' ...
    'subjects are not %d independent units, so no subject-level p-values.'], ...
    nSurv, nTested, 100*nSurv/nTested, 100*eta2Subj, nFlat, nC-1, ...
    sum(R.nArmPerClass), numel(sv), numel(sv)), 'FontSize',11,'FontWeight','bold');

save_fig(char(opt.Out), 'Vector', false, 'Resolution', opt.Res);
D = addvars(D, repmat(betweenSD, height(D), 1), repmat(withinSD, height(D), 1), ...
    repmat(sepRatio, height(D), 1), repmat(eta2Subj, height(D), 1), ...
    'NewVariableNames', {'betweenClassSD','medianWithinClassSubjectSD', ...
    'separationRatio','subjectEta2AtTheseVoxels'});

save_stats(T, 'outputs/omnibus_F_clusters.csv');
save_stats(D, 'outputs/omnibus_F_by_class.csv');
end
