function [fig, summary] = plotGroupSubjectPie(cohensD, groupVec, cl_mat, varargin)
% plotGroupSubjectPie  Pie chart of the number of subjects in each intervention
%   group, derived from a Cohen's d table and the study->group assignment.
%
%   [fig, summary] = plotGroupSubjectPie(cohensD, groupVec, cl_mat)
%
%   Inputs
%     cohensD  - table from cohensD_table_wrapper (needs an 'n' column giving
%                the subject count per study/condition = per row).
%     groupVec - group label per row of cohensD (cell/categorical/numeric),
%                same length as height(cohensD).
%     cl_mat   - Nx3 RGB colors. Row g colors the g-th group, using the same
%                canonical order as plotCohensD_byGroup (categorical order).
%
%   Name-value options
%     'ShowLegend' - show a group legend (default true).
%     'FigureTitle'- title string (default 'Subjects per intervention group').
%     'SortSlices' - order slices by descending subject count (default false;
%                    keep canonical group order so colors stay stable).
%
%   Output
%     summary  - table of Group, nSubjects, nStudies, Percent (canonical order).

    p = inputParser;
    addParameter(p,'ShowLegend',true,@(x)islogical(x)&&isscalar(x));
    addParameter(p,'FigureTitle','Subjects per intervention group',@(x)ischar(x)||isstring(x));
    addParameter(p,'SortSlices',false,@(x)islogical(x)&&isscalar(x));
    parse(p,varargin{:});
    showLegend = p.Results.ShowLegend;
    figtitle   = char(p.Results.FigureTitle);
    sortSlices = p.Results.SortSlices;

    if ~ismember('n', cohensD.Properties.VariableNames)
        error('plotGroupSubjectPie:NoN','cohensD must have an ''n'' column (subject count per row).');
    end
    nPerRow = cohensD.n(:);
    if numel(groupVec) ~= numel(nPerRow)
        error('plotGroupSubjectPie:LenMismatch', ...
            'groupVec length (%d) must equal height(cohensD) (%d).', numel(groupVec), numel(nPerRow));
    end

    % canonical group order (matches plotCohensD_byGroup colour mapping)
    grpCat = categorical(groupVec);
    groups = categories(grpCat);
    G = numel(groups);
    if size(cl_mat,1) < G
        error('plotGroupSubjectPie:Colors', ...
            'cl_mat has %d rows but there are %d groups.', size(cl_mat,1), G);
    end

    nSubj  = zeros(G,1);
    nStudy = zeros(G,1);
    for g = 1:G
        sel = (grpCat == groups{g});
        nSubj(g)  = sum(nPerRow(sel), 'omitnan');
        nStudy(g) = sum(sel & nPerRow > 0);      % studies actually contributing subjects
    end
    pct = 100 * nSubj / sum(nSubj);

    summary = table(string(groups(:)), nSubj, nStudy, pct, ...
        'VariableNames', {'Group','nSubjects','nStudies','Percent'});

    % order of slices (colors always follow their group)
    ord = (1:G).';
    if sortSlices
        [~,ord] = sort(nSubj,'descend');
    end
    valG    = nSubj(ord);
    colG    = cl_mat(ord,:);
    nameG   = groups(ord);
    keep    = valG > 0;                           % pie() ignores zeros; drop for clean labels
    valG = valG(keep); colG = colG(keep,:); nameG = nameG(keep);

    % --- draw
    fig = figure('Color','w','Position',[200 200 560 460]);
    ax  = axes('Parent',fig);
    h   = pie(ax, valG);

    % h alternates patch,text,patch,text,... -> color patches, relabel text
    patches = findobj(h,'Type','patch');
    txts    = findobj(h,'Type','text');
    for k = 1:numel(valG)
        set(patches(k), 'FaceColor', colG(k,:), 'EdgeColor','w', 'LineWidth',1);
    end
    % text handles are in the same slice order as valG
    % for k = 1:numel(txts)
    %     set(txts(k), 'String', sprintf('%s\n%d (%.1f%%)', nameG{k}, valG(k), 100*valG(k)/sum(valG)), ...
    %         'FontSize', 9, 'Interpreter','none', 'HorizontalAlignment','center');
    % end

    title(ax, sprintf('%s  (N = %d)', figtitle, sum(valG)), 'Interpreter','none');
    if showLegend
        lh = gobjects(numel(valG),1);
        hold(ax,'on');
        for k = 1:numel(valG)
            lh(k) = patch(ax, NaN, NaN, colG(k,:), 'EdgeColor','none');
        end
        legend(ax, lh, nameG, 'Location','eastoutside', 'Interpreter','none');
        hold(ax,'off');
    end
    axis(ax,'equal');
end
