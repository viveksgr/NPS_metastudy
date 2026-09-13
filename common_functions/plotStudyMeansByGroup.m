function [ax, order] = plotStudyMeansByGroup(vals, groupVec, varargin)
% PLOTSTUDYMEANSBYGROUP  Per-study mean across subjects, grouped and coloured.
%
%   plotStudyMeansByGroup(vals, Group_labels)
%   plotStudyMeansByGroup(vals, Group_labels, 'Names', ColNames, 'Axes', ax)
%   [ax, order] = plotStudyMeansByGroup(vals, Group_labels, 'Colors', cl_mat)
%
% Same visual idiom as plotCohensD_byGroup -- one marker per study with a 95%
% error bar, studies blocked by intervention class with a gap between blocks,
% jittered per-subject dots behind each marker -- but plotting the raw
% per-subject quantity's study mean rather than a Cohen's d.
%
% Inputs
%   vals      1 x nStudy (or nStudy x 1) cell; vals{i} = per-subject values
%             for study i. NaNs are ignored.
%   groupVec  nStudy cellstr/string of class labels
%
% Options
%   'Names'        per-study x labels (default Var1..VarN)
%   'Colors'       nGroup x 3, rows in sorted-unique group order
%   'Axes'         axes to draw into (default new figure)
%   'Order'        display order (permutation of 1:nStudy). Pass the `order`
%                  returned by an earlier call so several panels share one
%                  x-axis -- essential when comparing pipelines side by side.
%   'Sorting'      when no Order is given, sort groups by their mean and studies
%                  within group (default true)
%   'SortDirection' 'ascend' (default) or 'descend'
%   'GroupGap'     blank slots between class blocks (default 1)
%   'ShowSubjects' jittered per-subject dots (default true)
%   'JitterWidth'  half-width of that jitter (default 0.18)
%   'CI'           error-bar multiplier on the SEM (default 1.96)
%   'YLabel' 'Title' 'ShowXlabel' 'ShowLegend' 'XLabelRotation'
%   'MarkerSize'   study marker size (default 36)
%   'XTickFontSize' font size for the study labels (default [] = leave as is)
%   'MaxSubjectDots' cap on how many per-subject dots are DRAWN per study
%                  (default Inf). Purely cosmetic: the marker and error bar
%                  always use every subject. Set it for overview grids, where a
%                  461-subject study otherwise plots as an opaque stripe that
%                  dominates the panel and bloats a vector PDF. Subsampling uses
%                  a fixed stream, so the same subjects are shown every run.
%
% See also PLOTCOHENSD_BYGROUP, QC_PIPELINE_METRICS, PLOT_PIPELINE_QC_GRID.

p = inputParser;
addParameter(p,'Names',{},@(x)iscellstr(x)||isstring(x));
addParameter(p,'Colors',[],@(x)isnumeric(x)&&(isempty(x)||size(x,2)==3));
addParameter(p,'Axes',[],@(x)isempty(x)||isgraphics(x,'axes'));
addParameter(p,'Order',[],@(x)isempty(x)||(isnumeric(x)&&isvector(x)));
addParameter(p,'Sorting',true,@islogical);
addParameter(p,'SortDirection','ascend',@(x)any(validatestring(x,{'ascend','descend'})));
addParameter(p,'GroupGap',1,@(x)isnumeric(x)&&isscalar(x)&&x>=0);
addParameter(p,'ShowSubjects',true,@islogical);
addParameter(p,'JitterWidth',0.18,@(x)isnumeric(x)&&isscalar(x)&&x>=0);
addParameter(p,'CI',1.96,@(x)isnumeric(x)&&isscalar(x)&&x>=0);
addParameter(p,'YLabel','',@(x)ischar(x)||isstring(x));
addParameter(p,'Title','',@(x)ischar(x)||isstring(x));
addParameter(p,'ShowXlabel',true,@islogical);
addParameter(p,'ShowLegend',false,@islogical);
addParameter(p,'XLabelRotation',90,@(x)isnumeric(x)&&isscalar(x));
addParameter(p,'MarkerSize',36,@(x)isnumeric(x)&&isscalar(x));
addParameter(p,'SubjectMarkerSize',8,@(x)isnumeric(x)&&isscalar(x));
addParameter(p,'SubjectAlpha',0.30,@(x)isnumeric(x)&&isscalar(x));
addParameter(p,'XTickFontSize',[],@(x)isempty(x)||(isnumeric(x)&&isscalar(x)));
addParameter(p,'MaxSubjectDots',Inf,@(x)isnumeric(x)&&isscalar(x)&&x>0);
parse(p,varargin{:});

vals = vals(:)';
n = numel(vals);
groupVec = groupVec(:);
assert(numel(groupVec)==n, ...
    'plotStudyMeansByGroup: %d value cells but %d group labels', n, numel(groupVec));

names = cellstr(p.Results.Names);
if isempty(names) || numel(names)~=n
    names = arrayfun(@(i)sprintf('Var%d',i), 1:n, 'UniformOutput', false);
end

% ---- per-study summaries ----
mu = nan(n,1); se = nan(n,1); k = nan(n,1);
for i = 1:n
    v = vals{i}(:); v = v(~isnan(v));
    k(i) = numel(v);
    if k(i) > 0, mu(i) = mean(v); end
    if k(i) > 1, se(i) = std(v)/sqrt(k(i)); end
end

grpCat = categorical(cellstr(string(groupVec)));
uG = categories(grpCat); G = numel(uG);
C = p.Results.Colors;
if isempty(C), C = lines(G); end
assert(size(C,1) >= G, ...
    'plotStudyMeansByGroup: Colors has %d rows, need %d groups', size(C,1), G);

% ---- display order ----
order = p.Results.Order;
if isempty(order)
    if p.Results.Sorting
        dirn = validatestring(p.Results.SortDirection,{'ascend','descend'});
        gs = nan(G,1);
        for g = 1:G, gs(g) = mean(mu(grpCat==uG{g}), 'omitnan'); end
        [~, gi] = sort(gs, dirn);
        order = [];
        for g = 1:G
            w = find(grpCat==uG{gi(g)});
            [~, s] = sort(mu(w), dirn, 'MissingPlacement','last');
            order = [order; w(s)];   %#ok<AGROW>
        end
    else
        order = (1:n)';
    end
else
    order = order(:);
    assert(isequal(sort(order)', 1:n), ...
        'plotStudyMeansByGroup: Order must be a permutation of 1:%d', n);
end

% ---- x positions, gap at each class boundary ----
gs_ord = grpCat(order);
x = zeros(n,1); cur = 1;
for i = 1:n
    if i>1 && gs_ord(i)~=gs_ord(i-1), cur = cur + round(p.Results.GroupGap); end
    x(i) = cur; cur = cur + 1;
end
cIdx = arrayfun(@(i) find(strcmp(string(uG), string(gs_ord(i)))), (1:n)');

% ---- draw ----
ax = p.Results.Axes;
if isempty(ax)
    fig = figure('Color','w','Position',[100 200 1250 420]);
    ax = axes('Parent',fig);
end
hold(ax,'on');

yv = mu(order); ev = se(order)*p.Results.CI;

% subject dots first, behind the markers; fixed stream so jitter is
% reproducible and identical across panels without touching the global RNG
allv = [];
if p.Results.ShowSubjects
    js = RandStream('twister','Seed',0);
    cap_n = p.Results.MaxSubjectDots;
    for i = 1:n
        v = vals{order(i)}(:); v = v(~isnan(v));
        if isempty(v), continue; end
        allv = [allv; v]; %#ok<AGROW>   % y-limits use every subject
        if numel(v) > cap_n             % thin the DRAWN dots only
            v = v(randperm(js, numel(v), round(cap_n)));
        end
        jit = (rand(js, numel(v),1)-0.5)*2*p.Results.JitterWidth;
        scatter(ax, x(i)+jit, v, p.Results.SubjectMarkerSize, C(cIdx(i),:), 'filled', ...
            'MarkerFaceAlpha', p.Results.SubjectAlpha, 'MarkerEdgeColor','none', ...
            'HandleVisibility','off');
    end
end

% error bars with explicit caps (matches plotCohensD_byGroup)
cap = 0.2;
for i = 1:n
    if ~isfinite(ev(i)), continue; end
    line(ax, [x(i) x(i)], [yv(i)-ev(i) yv(i)+ev(i)], 'Color',[.2 .2 .2],'LineWidth',1);
    line(ax, [x(i)-cap x(i)+cap], [yv(i)-ev(i) yv(i)-ev(i)], 'Color',[.2 .2 .2],'LineWidth',1);
    line(ax, [x(i)-cap x(i)+cap], [yv(i)+ev(i) yv(i)+ev(i)], 'Color',[.2 .2 .2],'LineWidth',1);
end

% study markers, one scatter per group so the legend is one entry per class
for g = 1:G
    w = find(cIdx==g);
    if ~isempty(w)
        scatter(ax, x(w), yv(w), p.Results.MarkerSize, repmat(C(g,:),numel(w),1), ...
            'filled','MarkerEdgeColor','k','DisplayName',char(uG{g}));
    end
end

xlim(ax, [min(x)-0.7, max(x)+0.7]);
lo = min([yv-ev; allv], [], 'omitnan');
hi = max([yv+ev; allv], [], 'omitnan');
if ~isfinite(lo)||~isfinite(hi)||lo==hi, lo=lo-1; hi=hi+1; end
pad = 0.08*(hi-lo+eps);
ylim(ax, [lo-pad, hi+pad]);
plot(ax, get(ax,'XLim'), [0 0], ':k', 'LineWidth', 1, 'HandleVisibility','off');

if p.Results.ShowXlabel
    set(ax,'XTick',x,'XTickLabel',names(order),'TickLabelInterpreter','none');
    xtickangle(ax, p.Results.XLabelRotation);
    if ~isempty(p.Results.XTickFontSize)
        ax.XAxis.FontSize = p.Results.XTickFontSize;
    end
else
    set(ax,'XTick',x,'XTickLabel',[]);
end
if ~isempty(char(p.Results.YLabel)), ylabel(ax, char(p.Results.YLabel)); end
if ~isempty(char(p.Results.Title))
    title(ax, char(p.Results.Title), 'Interpreter','none','FontWeight','normal');
end
if p.Results.ShowLegend, legend(ax,'Location','bestoutside','Box','off'); end
box(ax,'on'); hold(ax,'off');
end
