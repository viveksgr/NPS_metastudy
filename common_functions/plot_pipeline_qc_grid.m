function [fig, Q] = plot_pipeline_qc_grid(P, cfg, varargin)
% PLOT_PIPELINE_QC_GRID  Extended-data QC: what each pipeline does to study means.
%
%   [fig, Q] = plot_pipeline_qc_grid(P, cfg)                      % 3 x 1, GM mean
%   plot_pipeline_qc_grid(P, cfg, 'Metrics', {'gm','gmsd','csf'})  % 3 x 3
%
% Rows are the preprocessing stages, columns are compartment metrics, and every
% panel shows one marker per study (mean across its subjects, 95% error bar,
% per-subject dots behind) coloured by intervention class -- the
% plotCohensD_byGroup idiom, applied to the raw quantities.
%
%   row 1  data_cell     raw
%   row 2  data_cell_sc  each subject rescaled by its L2 norm
%   row 3  data_cell2    WM/CSF shift+scale normalized (built on _sc)
%
% One column by default: the GM mean, which is where both preprocessing steps
% actually show up. Pass 'Metrics' for more (gmsd, csf, wm, gm_csf).
%
% READING IT: the L2 row pulls the study means together (sd of the study means
% 2.09 -> 0.139 on this dataset); the WM/CSF row tightens them further
% (0.139 -> 0.090), because its shift is estimated from the CSF/WM medians and
% leaves the GM mean CSF-referenced.
%
% DO NOT add gm_csf back as a "did the shift work" panel. normalize_gm_by_wm_csf
% applies its shift and scale to the WHOLE image, not just GM, so the shift
% cancels in any compartment difference: gm' - csf' = k*(gm - csf). That column
% is invariant to the shift by construction. See qc_pipeline_metrics for the
% derivation and the empirical check.
%
% ALL PANELS SHARE ONE STUDY ORDER (computed once from row 1 / column 1), so a
% study sits at the same x in all nine panels and the rows are comparable. Each
% column shares a y-axis across rows only when 'LinkY' is true; it is false by
% default because the raw row's scale is orders of magnitude off the other two
% and linking would flatten them to a line.
%
% Inputs
%   P    struct of pipeline cells, from build_contrast_objects: needs at least
%        one of .data_cell / .data_cell_sc / .data_cell2. Missing rows are
%        skipped and the grid shrinks to fit.
%        Pass [] together with 'Q' to redraw from cached metrics -- the voxel
%        cells are only needed to COMPUTE the metrics, so restyling the figure
%        does not need a rebuild (outputs/qc_pipeline_metrics.mat holds them).
%   cfg  from nps_study_config (uses .Group_labels, .ColNames, .cl_mat)
%
% Options
%   'Metrics'  which qc_pipeline_metrics fields to use as columns
%              (default {'gm'} -- means only)
%   'LinkY'    share y-limits down each column (default false)
%   'Q'        precomputed metrics struct array, to skip recomputation
%   'MaxSubjectDots' cap on drawn per-subject dots per study (default 120).
%              Cosmetic only -- markers and error bars always use every
%              subject. Without it the 461-subject arm plots as an opaque
%              stripe that dominates its panel and inflates the vector PDF.
%   'XTickFontSize' study-label font on the bottom row (default 6)
%   'Verbose'  default true
%
% Output
%   Q  1 x nRow struct array of qc_pipeline_metrics results, so the numbers
%      behind the figure can be reused or tabulated.
%
% See also QC_PIPELINE_METRICS, PLOTSTUDYMEANSBYGROUP, BUILD_DATAFRAMES.

p = inputParser;
addParameter(p,'Metrics',{'gm'},@iscellstr);
addParameter(p,'LinkY',false,@islogical);
addParameter(p,'Q',[],@(x)isempty(x)||isstruct(x));
addParameter(p,'MaxSubjectDots',120,@(x)isnumeric(x)&&isscalar(x)&&x>0);
addParameter(p,'XTickFontSize',6,@(x)isnumeric(x)&&isscalar(x));
addParameter(p,'Verbose',true,@islogical);
parse(p,varargin{:});
vb = p.Results.Verbose;
mets = p.Results.Metrics;

LABEL = struct( ...
    'gm',     'GM mean', ...
    'wm',     'WM mean', ...
    'csf',    'CSF mean', ...
    'gmsd',   'SD across GM voxels', ...
    'gm_csf', 'GM - CSF offset');

pipeFields = {'data_cell','data_cell_sc','data_cell2'};
pipeNames  = {'raw','L2-rescaled','WM/CSF-normalized'};
Qin = p.Results.Q;
if isempty(P)
    % Redraw-from-cache path: Q already holds the metrics, so the pipeline cells
    % are not needed at all. Row count comes from Q.
    assert(~isempty(Qin), ...
        'plot_pipeline_qc_grid: P is empty, so ''Q'' (cached metrics) is required.');
    nR = numel(Qin);
    assert(nR <= numel(pipeFields), ...
        'plot_pipeline_qc_grid: Q has %d entries, more than the %d known pipelines', ...
        nR, numel(pipeFields));
    pipeFields = pipeFields(1:nR); pipeNames = pipeNames(1:nR);
else
    have = cellfun(@(f) isfield(P,f) && ~isempty(P.(f)), pipeFields);
    assert(any(have), ...
        ['plot_pipeline_qc_grid: P has none of data_cell / data_cell_sc / ' ...
         'data_cell2. Build with COMPARE_PIPELINES = true to get all three.']);
    pipeFields = pipeFields(have); pipeNames = pipeNames(have);
    nR = numel(pipeFields);
end
nC = numel(mets);
if vb && nR < 3
    fprintf('[qc grid] only %d of 3 pipelines present: %s\n', nR, strjoin(pipeNames,', '));
end

% ---- metrics per pipeline ----
Q = Qin;
if isempty(Q)
    for r = 1:nR
        if vb, fprintf('[qc grid] metrics for %s...\n', pipeFields{r}); end
        Qr = qc_pipeline_metrics(P.(pipeFields{r}), 'Verbose', vb && r==1);
        if r==1, Q = Qr; else, Q(r) = Qr; end
    end
end
assert(numel(Q)==nR, 'plot_pipeline_qc_grid: Q has %d entries, expected %d', numel(Q), nR);
for m = mets
    assert(isfield(Q,m{1}), ...
        'plot_pipeline_qc_grid: qc_pipeline_metrics has no field "%s"', m{1});
end

% ---- one shared study order, from the first pipeline's first metric ----
ftmp = figure('Visible','off');
[~, order] = plotStudyMeansByGroup(Q(1).(mets{1}), cfg.Group_labels, ...
    'Colors', cfg.cl_mat, 'Axes', axes('Parent', ftmp), ...
    'Sorting', true, 'ShowSubjects', false);
close(ftmp);

% ---- the grid ----
% Width has a floor independent of the column count: a single column still
% needs room for 40+ rotated study labels and the 8-entry horizontal legend,
% which truncated at 560 px.
figW = max(1150, 560*nC);
fig = figure('Color','w','Position',[40 40 figW 330*nR]);
tl = tiledlayout(fig, nR, nC, 'TileSpacing','compact', 'Padding','compact');
AX = gobjects(nR, nC);
for r = 1:nR
    for c = 1:nC
        ax = nexttile(tl);
        AX(r,c) = ax;
        bottom = (r == nR);
        plotStudyMeansByGroup(Q(r).(mets{c}), cfg.Group_labels, ...
            'Names', cfg.ColNames, 'Colors', cfg.cl_mat, 'Axes', ax, ...
            'Order', order, 'ShowXlabel', bottom, 'ShowLegend', false, ...
            'XLabelRotation', 90, 'XTickFontSize', p.Results.XTickFontSize, ...
            'MaxSubjectDots', p.Results.MaxSubjectDots);
        if isfield(LABEL, mets{c}), ttl = LABEL.(mets{c}); else, ttl = mets{c}; end
        % The column title carries the metric, so only column 1 takes a y-label
        % and it names the pipeline -- the row label. Repeating the metric in
        % every y-label just duplicated the column title above it.
        if r == 1, title(ax, ttl, 'FontWeight','bold','Interpreter','none'); end
        if c == 1
            ylabel(ax, pipeNames{r}, 'Interpreter','none', 'FontWeight','bold');
        end
        set(ax,'FontSize',8);
    end
end

if p.Results.LinkY && nR > 1
    for c = 1:nC
        linkaxes(AX(:,c), 'y');
    end
end

% One legend for the whole grid, taken from the real class markers in panel
% (1,1) and parked in the layout's north strip. Built from those handles rather
% than fresh dummies so it cannot drift from the colours actually plotted, and
% placed via Layout.Tile so it never consumes a panel tile.
uG = categories(categorical(cellstr(string(cfg.Group_labels))));
sc = findobj(AX(1,1), 'Type','scatter');
sc = sc(~cellfun(@isempty, get(sc,'DisplayName')));
[tf, ix] = ismember(string(uG), string(get(sc,'DisplayName')));
lg = legend(AX(1,1), sc(ix(tf)), 'Orientation','horizontal', 'Box','off', 'FontSize',9);
lg.Layout.Tile = 'north';

title(tl, sprintf('Preprocessing QC: per-study means across subjects (%d studies)', ...
    numel(cfg.Group_labels)), 'FontWeight','bold');

if vb
    fprintf('[qc grid] %dx%d panels | GM %d / WM %d / CSF %d voxels\n', ...
        nR, nC, Q(1).nVox.gm, Q(1).nVox.wm, Q(1).nVox.csf);
    fprintf('%-20s %-22s %10s %10s\n','pipeline','metric','sd(study means)','mean SEM');
    for r = 1:nR
        for c = 1:nC
            sm = cellfun(@(v) mean(v,'omitnan'), Q(r).(mets{c}));
            sm2 = cellfun(@(v) std(v,'omitnan')/sqrt(max(numel(v),1)), Q(r).(mets{c}));
            fprintf('%-20s %-22s %10.4g %10.4g\n', pipeNames{r}, mets{c}, ...
                std(sm,'omitnan'), mean(sm2,'omitnan'));
        end
    end
end
end
