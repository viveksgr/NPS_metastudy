function plotICNullspace(R, ttl, varargin)
% plotICNullspace  Differentiation per component, BEFORE and AFTER removing
%                  the relief axis -- two panels in the same style.
%
%   plotICNullspace(R, 'Before vs after removing the relief axis')
%   plotICNullspace(R, ttl, 'Drop', {'IC10'})
%
%   R   - struct from run_ic_nullspace
%   ttl - overall title
%
% LEFT  = full components.  RIGHT = the same components after the readout axis
% is projected out in the whitened metric and the residual mapped back to IC
% coordinates. Both panels use the identical statistic, scale and ordering, so
% a bar is read by comparing it with its twin.
%
% ORDERING is by DECREASING differentiation in the LEFT panel, and the right
% panel reuses it. Sorting each panel independently would make the two
% impossible to compare bar-for-bar, which is the only thing the figure is for.
%
% PER BAR: dashed = that component's own arm-shuffle null 97.5th percentile,
% dotted = its 2.5th; error bars = within-arm subject bootstrap (spread only,
% NOT the test); stars = two-tailed permutation test against that panel's own
% null.
%
% WHAT TO READ. A bar that stays above its line from left to right carries
% intervention information that is NOT the relief axis. One that collapses was
% riding it. One that GROWS was being suppressed by it. But the eye is not the
% test: whether a change is real is `p_delta` in the table, a direct paired
% test on the drop -- "significant on the left, not on the right" is the
% difference-between-significances fallacy and says nothing on its own.
%
% Options
%   'Drop'  cellstr of components to omit (e.g. {'IC10'} for the noise one)
%   'Sort'  'desc' (default) | 'none'
%
% See also RUN_IC_NULLSPACE, PLOTICDIFFERENTIATION.

    p = inputParser;
    addParameter(p,'Drop',{},@(x)iscellstr(x)||isstring(x)||ischar(x));
    addParameter(p,'Sort','desc',@(x)any(strcmpi(x,{'desc','none'})));
    parse(p,varargin{:});
    drop = cellstr(p.Results.Drop);

    keep = ~ismember(R.coords(:), drop);
    idx  = find(keep);

    nm = cell(numel(idx),1);
    for q = 1:numel(idx)
        j = idx(q);
        if isempty(R.labels{j}), nm{q} = R.coords{j};
        else,                    nm{q} = sprintf('%s %s', R.coords{j}, R.labels{j});
        end
    end

    yF = R.DiffFull(idx); yN = R.DiffNull(idx);
    if strcmpi(p.Results.Sort,'desc')
        [~,o] = sort(yF,'descend');           % left panel sets the order
    else
        o = (1:numel(idx))';
    end
    idx = idx(o); nm = nm(o);

    if isfield(R,'statLabel'), yLab = R.statLabel; else, yLab = 'differentiation (RMS |d|)'; end
    hasCI = isfield(R,'sdFull') && ~all(isnan(R.sdFull));
    P = struct();
    P(1).y=R.DiffFull(idx); P(1).hi=R.NullFull95(idx); P(1).lo=R.NullFull025(idx);
    P(1).p=R.pFull(idx);    P(1).ttl='full components';
    P(2).y=R.DiffNull(idx); P(2).hi=R.NullNull95(idx); P(2).lo=R.NullNull025(idx);
    P(2).p=R.pNull(idx);    P(2).ttl='relief axis removed (null space)';
    if hasCI
        P(1).cl=R.ciFullLo(idx); P(1).ch=R.ciFullHi(idx);
        P(2).cl=R.ciNullLo(idx); P(2).ch=R.ciNullHi(idx);
    end

    % one shared y-range, or the panels cannot be compared by eye
    allv = [P(1).y; P(2).y; P(1).hi; P(2).hi];
    if hasCI, allv = [allv; P(1).ch; P(2).ch]; end
    ymax = max(allv); pad = 0.08*ymax;

    nB = numel(idx);
    figure('Position',[0.5 0.5 1020 400]);
    for k = 1:2
        subplot(1,2,k); hold on;
        set(gca,'Position',get(gca,'Position').*[1 1 1 0.78] + [0 0.14 0 0]);
        for j = 1:nB
            if     P(k).p(j) <= 0.05 && P(k).y(j) > P(k).hi(j), c = [0.78 0.25 0.15];
            elseif P(k).p(j) <= 0.05,                            c = [0.20 0.45 0.70];
            else,                                                c = [0.72 0.72 0.72];
            end
            bar(j, P(k).y(j), 0.66, 'FaceColor', c, 'EdgeColor','k');
        end
        if hasCI
            errorbar(1:nB, P(k).y, P(k).y-P(k).cl, P(k).ch-P(k).y, 'k', ...
                'linestyle','none','LineWidth',1.1,'CapSize',5);
        end
        hN = gobjects(0);
        for j = 1:nB
            h = plot([j-0.36 j+0.36],[P(k).hi(j) P(k).hi(j)],'k--','LineWidth',1.3);
            plot([j-0.36 j+0.36],[P(k).lo(j) P(k).lo(j)],':','Color',[0.4 0.4 0.4], ...
                'LineWidth',1.1);
            if isempty(hN), hN = h; end
        end
        for j = 1:nB
            st = pStars(P(k).p(j));
            if isempty(st), continue; end
            top = P(k).y(j); if hasCI, top = max(top, P(k).ch(j)); end
            text(j, top+0.18*pad, st,'HorizontalAlignment','center', ...
                'VerticalAlignment','bottom','FontWeight','bold','Color','r');
        end
        set(gca,'XTick',1:nB,'XTickLabel',nm,'XTickLabelRotation',40, ...
            'TickLabelInterpreter','none');
        xlim([0.4 nB+0.6]); ylim([0 ymax+2.2*pad]);
        ylabel(yLab);
        title(P(k).ttl,'FontSize',9,'FontWeight','normal');
        if k==1
            legend(hN,'own null 97.5 pct','Location','northeast','Box','off','FontSize',7.5);
        end
        box off;
    end
    sgtitle(ttl,'FontWeight','bold','Interpreter','none');
end

% -------------------------------------------------------------------------
function s = pStars(p)
    if     isnan(p),  s = '';
    elseif p < 0.001, s = '***';
    elseif p < 0.01,  s = '**';
    elseif p < 0.05,  s = '*';
    else,             s = '';
    end
end
