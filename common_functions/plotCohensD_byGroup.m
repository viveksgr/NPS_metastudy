function [fig, order] = plotCohensD_byGroup(outTbl, groupVec, varargin)
% PLOTCOHENSD_BYGROUP Plot Cohen's d (with SE) sorted by group summaries,
% with configurable horizontal spacing between groups.
%
% [fig, order] = plotCohensD_byGroup(outTbl, groupVec, 'GroupGap', 2, ...)
%
% See function body for options:
%  'GroupGap'       - integer >=0 number of blank slots inserted after each group (default 1)
%  'GroupStatistic' - 'mean' or 'median' summary used to sort groups (default 'mean')
%  'RawData'        - table/cell/matrix of per-subject values (same input given to
%                     cohensD_table_wrapper). When supplied, individual subjects are
%                     drawn as jittered dots over each bar. Subject values are
%                     standardized (x/std(x)) so their mean sits on the Cohen's d point.
%                     Columns are matched to bars by name (table var names).
%  Note: columns whose Cohen's d is undefined (all-NaN inputs, n<2) are dropped
%        entirely and take no slot on the x-axis.
%  'ShowSubjects'   - toggle subject dots (default true when RawData is given)
%  'JitterWidth'    - half-width of horizontal jitter, axis units (default 0.18)
%  'SortDirection'  - 'ascend' (default) or 'descend'; direction used to sort
%                     both groups and within-group d (only when 'Sorting' is true)
%  'Order'          - manual display order: a permutation of the plotted rows
%                     (indices into outTbl). When given it overrides 'Sorting'.
%                     Keep each group's rows contiguous in this order and the
%                     GroupGap is inserted automatically at each group boundary.

% --- parse inputs
p = inputParser;
addParameter(p,'Colors',[], @(x) isnumeric(x) && (size(x,2)==3));
addParameter(p,'MarkerSize',36,@(x)isnumeric(x)&&isscalar(x));
addParameter(p,'XLabelRotation',90,@(x)isnumeric(x)&&isscalar(x));
addParameter(p,'ErrorBarWidth',0.4,@(x)isnumeric(x)&&isscalar(x));
addParameter(p,'FigureTitle','',@ischar);
addParameter(p,'Sorting',true,@islogical);
addParameter(p,'Axes',[], @(x) isempty(x) || isgraphics(x,'axes'));
addParameter(p,'ShowLegend',true,@islogical);
addParameter(p,'ShowXlabel',true,@islogical);
addParameter(p,'GroupGap',1,@(x)isnumeric(x) && isscalar(x) && (x>=0));
addParameter(p,'GroupStatistic','mean',@(x) any(validatestring(x, {'mean','median'})));
addParameter(p,'RawData',[]);
addParameter(p,'ShowSubjects',true,@islogical);
addParameter(p,'JitterWidth',0.18,@(x)isnumeric(x)&&isscalar(x)&&x>=0);
addParameter(p,'SubjectMarkerSize',10,@(x)isnumeric(x)&&isscalar(x));
addParameter(p,'SubjectAlpha',0.35,@(x)isnumeric(x)&&isscalar(x)&&x>=0&&x<=1);
addParameter(p,'SortDirection','ascend',@(x) any(validatestring(x,{'ascend','descend'})));
addParameter(p,'Order',[],@(x) isempty(x) || (isnumeric(x) && isvector(x)));

parse(p,varargin{:});

Cuser = p.Results.Colors;
ms = p.Results.MarkerSize;
rot = p.Results.XLabelRotation;
capw = p.Results.ErrorBarWidth;
figtitle = p.Results.FigureTitle;
sorting = p.Results.Sorting;
ax_in = p.Results.Axes;
showLegend = p.Results.ShowLegend;
showXlabel = p.Results.ShowXlabel;
groupGap = round(p.Results.GroupGap);
groupStatistic = validatestring(p.Results.GroupStatistic, {'mean','median'});
rawData = p.Results.RawData;
showSubjects = p.Results.ShowSubjects && ~isempty(rawData);
jitterWidth = p.Results.JitterWidth;
subjMS = p.Results.SubjectMarkerSize;
subjAlpha = p.Results.SubjectAlpha;
sortDir = validatestring(p.Results.SortDirection,{'ascend','descend'});
userOrder = p.Results.Order;
[rawNames, rawVecs] = build_raw_list(rawData);   % ordered, in RawData column order

% --- sanity checks
nRows = height(outTbl);
if numel(groupVec) ~= nRows
    error('groupVec must be same length as number of rows in outTbl.');
end
if ~ismember('d', outTbl.Properties.VariableNames) || ~ismember('SE', outTbl.Properties.VariableNames)
    error('outTbl must contain columns named ''d'' and ''SE''.');
end

% --- drop columns with undefined d (all-NaN inputs -> n<2) so they take no
% x-axis slot at all. Keep groupVec and any positional RawData columns aligned.
keep = ~isnan(outTbl.d);
if ~any(keep)
    error('plotCohensD_byGroup:NoValidColumns', ...
        'All columns have undefined Cohen''s d (all-NaN inputs); nothing to plot.');
end
if ~all(keep)
    if numel(rawVecs) == nRows          % RawData aligned positionally -> drop same cols
        rawVecs  = rawVecs(keep);
        rawNames = rawNames(keep);
    end
    outTbl   = outTbl(keep, :);
    groupVec = groupVec(keep);
    nRows    = height(outTbl);
end

% If a manual Order was supplied, remap it through the drop so it indexes the
% surviving rows (accepts indices into either the original or post-drop table).
if ~isempty(userOrder)
    userOrder = userOrder(:);
    if numel(userOrder) == numel(keep)          % indexes original (pre-drop) rows
        origToNew = zeros(numel(keep),1);
        origToNew(keep) = 1:nRows;
        userOrder = userOrder(keep(userOrder));  % drop removed rows, preserve order
        userOrder = origToNew(userOrder);
    end
    if numel(userOrder) ~= nRows || ~isequal(sort(userOrder(:).'), 1:nRows)
        error('plotCohensD_byGroup:BadOrder', ...
            'Order must be a permutation of the %d plotted rows.', nRows);
    end
end

% build the name -> subject-vector map (after dropping, for aligned lookups)
rawMap = containers.Map('KeyType','char','ValueType','any');
for ri = 1:numel(rawNames)
    rawMap(rawNames{ri}) = rawVecs{ri};
end

% extract names
if ismember('Name', outTbl.Properties.VariableNames)
    names = outTbl.Name;
else
    if ~isempty(outTbl.Properties.RowNames)
        names = outTbl.Properties.RowNames;
    else
        names = arrayfun(@(i) sprintf('Var%d', i), (1:nRows)', 'UniformOutput', false);
    end
end

% canonical group labels (for stable colour mapping)
grpCat = categorical(groupVec);
uniqueGroups = categories(grpCat);     % canonical label order
G = numel(uniqueGroups);

% prepare colours (one per unique group)
if isempty(Cuser)
    C = lines(G);  % default palette
else
    C = Cuser;
    if size(C,1) < G
        error('Provided Colors matrix has fewer rows (%d) than number of unique groups (%d).', size(C,1), G);
    end
    C = C(1:G, :);
end

% decide the display order of rows
if ~isempty(userOrder)
    % manual order (overrides sorting); caller keeps each group's rows together
    order = userOrder(:);
elseif sorting
    % sort groups by their summary, then rows within each group by d
    groupSummaries = nan(G,1);
    for g = 1:G
        which = grpCat == uniqueGroups{g};
        switch groupStatistic
            case 'mean'
                groupSummaries(g) = mean(outTbl.d(which), 'omitnan');
            case 'median'
                groupSummaries(g) = median(outTbl.d(which), 'omitnan');
        end
    end
    [~, grpOrderIdx] = sort(groupSummaries, sortDir);

    order = zeros(0,1);
    for gi = 1:G
        which = find(grpCat == uniqueGroups{grpOrderIdx(gi)});   % indices in original table
        [~, subord] = sort(outTbl.d(which), sortDir, 'MissingPlacement','last');
        order = [order; which(subord)];
    end
else
    order = (1:nRows).';                          % keep table order as given
end
order = order(:);

% reorder table and names
Tsorted = outTbl(order, :);
names_sorted = names(order);
grp_sorted = grpCat(order);

% x positions: consecutive within each run of equal group, with groupGap blank
% slots inserted whenever the group changes between adjacent entries. This is
% driven by the display order itself, so it works for sorted OR manual orders.
xpos = zeros(numel(order),1);
current = 1;
for i = 1:numel(order)
    if i > 1 && grp_sorted(i) ~= grp_sorted(i-1)
        current = current + groupGap;             % blank slot(s) at group boundary
    end
    xpos(i) = current;
    current = current + 1;
end

% map sorted rows to canonical group colour index (stable mapping)
colorIdx = zeros(numel(order),1);
for i = 1:numel(order)
    colorIdx(i) = find(strcmp(string(uniqueGroups), string(grp_sorted(i))));
end

% --- plotting
ax = ax_in;
if isempty(ax)
    fig = figure('Color','w','Position',[100 200 1250 480]);
    ax = axes('Parent',fig);
else
    fig = ancestor(ax,'figure');
end
hold(ax,'on');

x = xpos;
y = Tsorted.d;
se = Tsorted.SE;

% --- prepare per-column standardized subject values (mean == Cohen's d)
% Match RawData columns to cohensD rows by name when the names line up; otherwise
% fall back to positional alignment (RawData columns are in the same order as the
% cohensD rows). This keeps subject dots working whether cohensD was built from a
% named table or a plain numeric matrix (e.g. Var1..VarN vs real study names).
subjVals = cell(numel(order),1);
if showSubjects
    namesAllMatch = ~isempty(rawNames) && ...
        all(cellfun(@(nm) isKey(rawMap, char(string(nm))), names));
    canPositional = (numel(rawVecs) == nRows);
    if ~namesAllMatch && ~canPositional
        warning('plotCohensD_byGroup:RawDataMismatch', ...
            ['RawData could not be matched to cohensD rows: names do not match and ' ...
             'column count (%d) differs from number of rows (%d). Subject dots skipped.'], ...
            numel(rawVecs), nRows);
    end
    for i = 1:numel(order)
        r = order(i);                 % original cohensD row index for this bar
        xi_raw = [];
        if namesAllMatch
            xi_raw = rawMap(char(string(names{r})));
        elseif canPositional
            xi_raw = rawVecs{r};
        end
        xi_raw = xi_raw(~isnan(xi_raw));
        s = std(xi_raw,0);
        if ~isempty(xi_raw) && s > 0
            subjVals{i} = xi_raw(:) / s;   % standardize so mean lands on d
        end
    end
end

% Plot jittered subject dots first (drawn behind the summary markers)
if showSubjects
    jitterStream = RandStream('twister','Seed',0); % reproducible jitter, leaves global RNG untouched
    for i = 1:numel(x)
        v = subjVals{i};
        if isempty(v); continue; end
        jit = (rand(jitterStream, numel(v), 1) - 0.5) * 2 * jitterWidth;
        gi = colorIdx(i);
        scatter(ax, x(i) + jit, v, subjMS, C(gi,:), 'filled', ...
            'MarkerFaceAlpha', subjAlpha, 'MarkerEdgeColor', 'none', ...
            'HandleVisibility', 'off');
    end
end

% Plot errorbars (custom caps) at custom x positions
for i = 1:numel(x)
    xi = x(i);
    yi = y(i);
    s = se(i)*1.96;
    % vertical line
    line(ax, [xi xi], [yi - s, yi + s], 'Color', [0.2 0.2 0.2], 'LineWidth', 1);
    % horizontal caps
    cap = capw * 0.5; % half-width (in axis units)
    line(ax, [xi-cap xi+cap], [yi - s yi - s], 'Color', [0.2 0.2 0.2], 'LineWidth', 1);
    line(ax, [xi-cap xi+cap], [yi + s yi + s], 'Color', [0.2 0.2 0.2], 'LineWidth', 1);
end

% scatter points colored by canonical-group colors (stable mapping)
for g = 1:G
    wh = find(colorIdx == g);
    if ~isempty(wh)
        scatter(ax, x(wh), y(wh), ms, repmat(C(g,:), numel(wh), 1), 'filled', 'MarkerEdgeColor', 'k');
    end
end

% Tighten x-limits so bars fill the axis (removes empty space on the x-axis)
if ~isempty(x)
    xlim(ax, [min(x) - 0.7, max(x) + 0.7]);
end

% Plot zero line
ymin = min(y - se);
ymax = max(y + se);
if showSubjects
    allv = vertcat(subjVals{:});
    if ~isempty(allv)
        ymin = min(ymin, min(allv));
        ymax = max(ymax, max(allv));
    end
end
if ymin==ymax
    ymin = ymin - 1; ymax = ymax + 1;
end
ylimPadding = 0.08 * (ymax - ymin + eps);
ylim(ax, [ymin - ylimPadding, ymax + ylimPadding]);
plot(ax, get(ax,'XLim'), [0 0], ':k', 'LineWidth', 1);

% X ticks/labels at the point locations
if showXlabel
    set(ax, 'XTick', x, 'XTickLabel', names_sorted, 'TickLabelInterpreter', 'none');
    xtickangle(rot);
else
    set(ax, 'XTick', [], 'XTickLabel', [], 'TickLabelInterpreter', 'none');
end

% labels and title
ylabel(ax, 'Cohen''s d');
if ~isempty(figtitle)
    title(ax, figtitle, 'Interpreter', 'none');
end

% Legend: use canonical group order (so legend colours are stable across calls)
legendHandles = gobjects(G,1);
legendLabels = cell(G,1);
for g = 1:G
    legendHandles(g) = scatter(ax, NaN, NaN, ms, C(g,:), 'filled', 'MarkerEdgeColor', 'k');
    legendLabels{g} = sprintf('%s', string(uniqueGroups{g}));
end
if showLegend
    legend(ax, legendHandles, legendLabels, 'Location', 'bestoutside');
end

box(ax,'on');
grid(ax,'off');
hold(ax,'off');

% return order as column vector
order = order(:);

end

%%%%%%%%%%% helper: build_raw_list %%%%%%%%%%%
function [names, vecs] = build_raw_list(rawData)
% Return ordered column names and numeric subject vectors, matching
% cohensD_table_wrapper's normalization (table columns, cell-of-vectors, or
% numeric matrix). Order matches the source columns, so callers can align
% positionally when names differ.
names = {};
vecs  = {};
if isempty(rawData)
    return
end
if istable(rawData)
    vn = rawData.Properties.VariableNames;
    for i = 1:numel(vn)
        col = rawData.(vn{i});
        if iscell(col) && numel(col)==1 && isnumeric(col{1})
            names{end+1,1} = vn{i};           %#ok<AGROW>
            vecs{end+1,1}  = col{1}(:);        %#ok<AGROW>
        elseif isnumeric(col)
            names{end+1,1} = vn{i};           %#ok<AGROW>
            vecs{end+1,1}  = col(:);          %#ok<AGROW>
        end
    end
elseif iscell(rawData)
    for i = 1:numel(rawData)
        if isnumeric(rawData{i})
            names{end+1,1} = sprintf('Var%d', i);  %#ok<AGROW>
            vecs{end+1,1}  = rawData{i}(:);         %#ok<AGROW>
        end
    end
elseif isnumeric(rawData)
    for i = 1:size(rawData,2)
        names{end+1,1} = sprintf('Var%d', i);  %#ok<AGROW>
        vecs{end+1,1}  = rawData(:,i);          %#ok<AGROW>
    end
end
end
