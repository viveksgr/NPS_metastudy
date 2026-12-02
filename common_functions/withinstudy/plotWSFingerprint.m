function fh = plotWSFingerprint(R, ttl)
% PLOTWSFINGERPRINT  Cross-arm trait congruence and identification, per subspace.
%
% Panel A: congruence (per-dimension cross-arm similarity) for full / null /
% readout, per study and pooled. Grey bars behind null and readout = 95% range
% of the dimension-matched RANDOM subspace (k-1 dims after removing a random
% direction; one random direction). The comparison that matters is each marker
% against its own grey bar. Stars = pairing-shuffle p.
% Panel B: identification accuracy, chance marked per study (1/n). ID accuracy
% is NOT dimension-fair, so compare null with its grey bar, not with readout.

T = R.Table; st = unique(T.study,'stable'); nS = numel(st);
SP = ["full","null","readout"]; col = [0 0 0; .1 .45 .75; .8 .35 .1]; off = [-0.22 0 0.22];
fh = figure('Color','w','Position',[100 100 1000 420]);
for panel = 1:2
    ax = subplot(1,2,panel); hold(ax,'on');
    for i = 1:nS
        for q = 1:numel(SP)
            r = T(T.study==st(i) & T.space==SP(q),:);
            if isempty(r), continue; end
            x = i + off(q);
            if panel==1
                if ~isnan(r.rand_lo)
                    patch(ax, x+[-.08 .08 .08 -.08], [r.rand_lo r.rand_lo r.rand_hi r.rand_hi], ...
                        [.85 .85 .85], 'EdgeColor','none');
                end
                plot(ax, x, r.cong, 'o', 'MarkerFaceColor',col(q,:), 'MarkerEdgeColor','none', 'MarkerSize',7);
                text(ax, x, r.cong, stars(r.p_cong), 'VerticalAlignment','bottom', ...
                    'HorizontalAlignment','center', 'FontSize',9, 'Color',col(q,:));
            else
                plot(ax, x, r.idAcc, 'o', 'MarkerFaceColor',col(q,:), 'MarkerEdgeColor','none', 'MarkerSize',7);
                text(ax, x, r.idAcc, stars(r.p_id), 'VerticalAlignment','bottom', ...
                    'HorizontalAlignment','center', 'FontSize',9, 'Color',col(q,:));
                if q==1, plot(ax, i+[-.35 .35], r.idChance*[1 1], 'k:'); end
            end
        end
        rr = T(T.study==st(i) & T.space=="roi",:);
        if ~isempty(rr) && panel==1
            plot(ax, i+0.38, rr.cong, 'x', 'Color',[.5 .5 .5], 'MarkerSize',8, 'LineWidth',1.2);
        end
    end
    yline(ax, 0, ':');
    set(ax,'XTick',1:nS,'XTickLabel',st,'TickLabelInterpreter','none'); xtickangle(ax,30);
    xlim(ax,[0.4 nS+0.6]);
    if panel==1
        ylabel(ax,'cross-arm congruence'); title(ax,'A  trait congruence (grey = random subspace 95%, x = ROI)');
    else
        ylabel(ax,'identification accuracy'); title(ax,'B  fingerprint identification (dotted = chance)');
    end
end
h = gobjects(3,1);
for q = 1:3, h(q) = plot(ax, NaN, NaN, 'o', 'MarkerFaceColor',col(q,:), 'MarkerEdgeColor','none'); end
legend(ax, h, cellstr(SP), 'Location','northeast');
sgtitle(fh, ttl, 'Interpreter','none');
end

function s = stars(p)
    if p < .001, s = '***'; elseif p < .01, s = '**'; elseif p < .05, s = '*'; else, s = ''; end
end
