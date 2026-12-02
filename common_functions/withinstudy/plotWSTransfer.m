function fh = plotWSTransfer(R, ttl)
% PLOTWSTRANSFER  Within-person effect of a between-study decoder, per study.
%
% One panel per space. Filled circle = paired dz (to-arm minus from-arm score,
% +-95% bootstrap CI), stars from the sign-flip p. Hollow square = unpaired
% Hedges g (shown for every study; the only estimate for unverified pairings),
% stars from the arm-shuffle p. Diamond = pooled paired dz. Positive = the arm
% scored as the intervention it actually is.

T = R.Table; P = R.Pooled; sp = unique(T.space,'stable');
fh = figure('Color','w','Position',[100 100 420*numel(sp) 380]);
for q = 1:numel(sp)
    ax = subplot(1,numel(sp),q); hold(ax,'on');
    t = T(T.space==sp(q),:); nS = height(t); y = nS:-1:1;
    for i = 1:nS
        plot(ax, t.g(i), y(i)+0.15, 's', 'MarkerEdgeColor',[.45 .45 .45], 'MarkerSize',7);
        text(ax, t.g(i), y(i)+0.38, stars(t.pArm(i)), 'Color',[.45 .45 .45], ...
            'HorizontalAlignment','center','FontSize',9);
        if t.paired(i)
            plot(ax, [t.dz_lo(i) t.dz_hi(i)], [y(i) y(i)]-0.15, '-', 'Color',[0 .3 .6], 'LineWidth',1.5);
            plot(ax, t.dz(i), y(i)-0.15, 'o', 'MarkerFaceColor',[0 .3 .6], 'MarkerEdgeColor','none', 'MarkerSize',7);
            text(ax, t.dz_hi(i), y(i)-0.15, ['  ' stars(t.pFlip(i))], 'Color',[0 .3 .6], 'FontSize',10);
        end
    end
    pp = P(P.space==sp(q),:);
    if ~isempty(pp)
        plot(ax, [pp.dz_lo pp.dz_hi], [0 0], '-', 'Color','k', 'LineWidth',2);
        plot(ax, pp.dz, 0, 'd', 'MarkerFaceColor','k', 'MarkerEdgeColor','none', 'MarkerSize',9);
        text(ax, pp.dz_hi, 0, ['  ' stars(pp.pFlip)], 'FontSize',10);
    end
    xline(ax, 0, ':');
    lab = strcat(t.paper, " (", t.from, ">", t.to, ")");
    lab(~t.paired) = lab(~t.paired) + " [unpaired]";
    set(ax,'YTick',0:nS,'YTickLabel',[ "Pooled (paired)"; flipud(lab)], 'TickLabelInterpreter','none');
    ylim(ax,[-0.7 nS+0.7]); xlabel(ax,'effect size (dz paired, g unpaired)');
    title(ax, sprintf('%s space', sp(q)), 'Interpreter','none');
end
sgtitle(fh, ttl, 'Interpreter','none');
end

function s = stars(p)
    if p < .001, s = '***'; elseif p < .01, s = '**'; elseif p < .05, s = '*'; else, s = ''; end
end
