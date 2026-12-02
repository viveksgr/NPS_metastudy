function plotICNullspaceLoco(R, ttl, varargin)
% plotICNullspaceLoco  What null-space decoding NEEDS: the drop in above-floor
%                      pairwise accuracy when each component is left out.
%
% Two bars per component, from run_ic_nullspace_loco:
%   dark   full space        drop when the component is removed
%   light  null space        the same, after the relief axis is projected out
%                            (the component removed BEFORE the projection; see
%                            run_ic_nullspace_loco for why it cannot be after)
%
% Sorted by the null-space drop. Positive = decoding is worse without the
% component. Error bars = +-1 PAIRED bootstrap SE (every run resamples the
% same studies, so the SE is of the difference itself); stars = two-tailed
% paired permutation p on the drop. A bar near zero means the remaining
% components carry the same information -- redundancy, not uninformativeness.
%
%   plotICNullspaceLoco(R, 'What null-space decoding needs')
%
% See also RUN_IC_NULLSPACE_LOCO, PLOTICNULLSPACEMAP.

k = numel(R.coords);
nm = cell(k,1);
for j = 1:k
    if isempty(R.labels{j}), nm{j} = R.coords{j};
    else,                    nm{j} = sprintf('%s %s', R.coords{j}, R.labels{j});
    end
end
[~,o] = sort(R.dropNull,'descend');
dF = R.dropFull(o); sF = R.seFull(o); pF = R.pFull(o);
dN = R.dropNull(o); sN = R.seNull(o); pN = R.pNull(o); nm = nm(o);

cF = [0.40 0.42 0.47]; cN = [0.55 0.78 0.72];
figure('Position',[0.5 0.5 680 380]);
axes('Position',[0.11 0.30 0.86 0.52]); hold on;
w = 0.19;
h = gobjects(2,1);
for j = 1:k
    h(1) = bar(j-w, dF(j), w*1.75, 'FaceColor',cF, 'EdgeColor','k');
    h(2) = bar(j+w, dN(j), w*1.75, 'FaceColor',cN, 'EdgeColor','k');
end
errorbar((1:k)-w, dF, sF, 'k','LineStyle','none','LineWidth',1.0,'CapSize',3);
errorbar((1:k)+w, dN, sN, 'k','LineStyle','none','LineWidth',1.0,'CapSize',3);
plot([0.4 k+0.6],[0 0],'k-','LineWidth',0.8);

yAll = [dF+sF; dF-sF; dN+sN; dN-sN];
yl = [min(yAll) max(yAll)]; pad = 0.12*diff(yl);
for j = 1:k
    put_star(j-w, dF(j), sF(j), pF(j), pad);
    put_star(j+w, dN(j), sN(j), pN(j), pad);
end
set(gca,'XTick',1:k,'XTickLabel',nm,'XTickLabelRotation',40,'TickLabelInterpreter','none');
xlim([0.4 k+0.6]); ylim([yl(1)-1.6*pad, yl(2)+1.6*pad]);
ylabel({'drop in above-floor accuracy','when the component is removed'});
title(ttl,'Interpreter','none');
legend(h, {'full space','null space (relief axis removed)'}, 'Location','northoutside', ...
    'Orientation','horizontal','Box','off','FontSize',8);
box off; hold off;
end

function put_star(x, d, se, p, pad)
    if     isnan(p),  s = '';
    elseif p < 0.001, s = '***';
    elseif p < 0.01,  s = '**';
    elseif p < 0.05,  s = '*';
    else,             s = '';
    end
    if isempty(s), return; end
    if d >= 0, text(x, d+se+0.15*pad, s,'HorizontalAlignment','center', ...
            'VerticalAlignment','bottom','FontWeight','bold','FontSize',8);
    else,      text(x, d-se-0.15*pad, s,'HorizontalAlignment','center', ...
            'VerticalAlignment','top','FontWeight','bold','FontSize',8);
    end
end
