function plotICReliability(R, ttl, varargin)
% plotICReliability  Bar plot of per-component arm-level ICC vs its null.
%
%   plotICReliability(R, 'Component reliability')
%   plotICReliability(R, ttl, 'sortBars', true)
%
%   R   - struct from run_ic_reliability
%   ttl - title
%
% WHAT IS DRAWN
%   bar            arm-level ICC(1) for that component
%   error bar      95% interval from the SUBJECT bootstrap (subjects resampled
%                  within each arm, arm sizes preserved)
%   dashed segment that component's own subject-reshuffle null 95th percentile
%                  -- the detection threshold. The null is centred at ~0, so
%                  this line is the height an ICC has to clear to count as
%                  reproducible arm-level structure at all.
%   asterisks      the PERMUTATION test vs that component's own null. This,
%                  not the error bar, is the significance statement. The
%                  permutation null is 2-3x narrower than the bootstrap
%                  sampling distribution, so a component can be many null SDs
%                  above chance while its bootstrap bar still crosses zero
%                  (IC5 visual). See run_ic_reliability.
%   hatched/pale   components the reliability selection DROPPED are drawn in a
%                  muted colour and labelled, not hidden: whether a dropped
%                  component measures anything is precisely the question here.
%
% This is a reliability screen, NOT a class-discrimination test. A component
% can be highly reliable and still not differ between interventions (thalamus
% and PAG here), which is a substantive result about shared machinery rather
% than a reason to discard it. See run_ic_reliability.
%
% Options
%   'sortBars'  false (default) keeps IC order; true sorts descending by ICC
%   'yLabel'    default 'arm-level ICC(1)'
%
% See also RUN_IC_RELIABILITY.

    p = inputParser;
    addParameter(p,'sortBars',false,@(x)islogical(x)&&isscalar(x));
    addParameter(p,'yLabel','arm-level ICC(1)',@(x)ischar(x)||isstring(x));
    parse(p,varargin{:});

    icc = R.ICC(:); lo = R.ciLo(:); hi = R.ciHi(:);
    thr = R.nullP95(:); pv = R.p(:); kept = logical(R.kept(:));
    nV = numel(icc);

    nm = cell(nV,1);
    for j = 1:nV
        if isempty(R.labels{j}), nm{j} = R.coords{j};
        else,                    nm{j} = sprintf('%s %s', R.coords{j}, R.labels{j});
        end
        if ~kept(j), nm{j} = [nm{j} ' (dropped)']; end
    end

    ord = (1:nV)';
    if p.Results.sortBars, [~,ord] = sort(icc,'descend'); end
    icc=icc(ord); lo=lo(ord); hi=hi(ord); thr=thr(ord); pv=pv(ord);
    kept=kept(ord); nm=nm(ord);

    figure('Position',[0.5 0.5 640 340]); hold on;
    colKeep = [0.20 0.40 0.70];
    colDrop = [0.72 0.72 0.72];
    for j = 1:nV
        c = colKeep; if ~kept(j), c = colDrop; end
        bar(j, icc(j), 0.68, 'FaceColor', c, 'EdgeColor','k');
    end

    errorbar(1:nV, icc, icc-lo, hi-icc, 'k', 'linestyle','none', ...
        'LineWidth',1.2, 'CapSize',6);

    hN = gobjects(0);
    for j = 1:nV
        h = plot([j-0.36 j+0.36],[thr(j) thr(j)],'k--','LineWidth',1.3);
        if isempty(hN), hN = h; end
    end

    ymax = max([hi; thr]); ymin = min([0; lo]);
    pad = 0.06*(ymax-ymin);
    for j = 1:nV
        s = pStars(pv(j));
        if isempty(s), continue; end
        text(j, hi(j)+0.25*pad, s, 'HorizontalAlignment','center', ...
            'VerticalAlignment','bottom','FontWeight','bold','Color','r');
    end

    set(gca,'XTick',1:nV,'XTickLabel',nm,'XTickLabelRotation',35, ...
            'TickLabelInterpreter','none');
    xlim([0.4 nV+0.6]); ylim([min(0,ymin-pad) ymax+2.2*pad]);
    ylabel(p.Results.yLabel);
    xlabel(sprintf(['dashed = subject-reshuffle null p95 (null mean ~0)  |  ' ...
        'stars = permutation test  |  error bars = subject bootstrap, ' ...
        'NOT a test vs 0  |  %d arms, %d rows'], R.nArm, R.nRow), 'FontSize',7.5);
    legend(hN,'null p95 (detection threshold)','Location','northoutside', ...
        'Orientation','horizontal','Box','off');
    title(ttl,'Interpreter','none'); box off; hold off;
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
