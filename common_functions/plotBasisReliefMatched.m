function plotBasisReliefMatched(R, ttl)
% plotBasisReliefMatched  Relief-matched pairwise decoding by basis, against
%                         the N-matched control, from run_basis_reliefmatched.
%
% Two bars per basis, each the EXCESS over its own arm-level permutation floor:
%   dark   N-matched     all subjects, training thinned to the per-band size
%   light  relief-matched   every comparison within one band of actual relief
% Error bars = +-1 study-bootstrap SE. Stars on a bar = that condition above its
% own floor (permutation p). A star above a pair = the paired permutation test
% of relief-matched vs N-matched; no star there means matching on relief cost
% nothing detectable beyond the loss of training data.
%
%   plotBasisReliefMatched(R, 'Relief-matched decoding by basis')
%
% See also RUN_BASIS_RELIEFMATCHED, PLOTBASISCOMPARE.

nB = numel(R.names);
eN = R.excess(:,2); sN = R.se(:,2); pN = R.p(:,2);
eS = R.excess(:,3); sS = R.se(:,3); pS = R.p(:,3);
sN(isnan(sN)) = 0; sS(isnan(sS)) = 0;
lab = arrayfun(@(b) sprintf('%s (%d)', R.names{b}, R.dims(b)), 1:nB, 'UniformOutput', false);

cN = [0.40 0.42 0.47]; cS = [0.55 0.78 0.72];
figure('Position',[0.5 0.5 560 380]);
axes('Position',[0.13 0.24 0.83 0.58]); hold on;
w = 0.19; h = gobjects(2,1);
for b = 1:nB
    h(1) = bar(b-w, eN(b), w*1.75, 'FaceColor',cN, 'EdgeColor','k');
    h(2) = bar(b+w, eS(b), w*1.75, 'FaceColor',cS, 'EdgeColor','k');
end
errorbar((1:nB)-w, eN, sN, 'k','LineStyle','none','LineWidth',1.0,'CapSize',3);
errorbar((1:nB)+w, eS, sS, 'k','LineStyle','none','LineWidth',1.0,'CapSize',3);
plot([0.4 nB+0.6],[0 0],'k-','LineWidth',0.8);
yAll = [eN+sN; eN-sN; eS+sS; eS-sS];
yl = [min([0; yAll]) max(yAll)]; pad = 0.12*diff(yl);
for b = 1:nB
    star(b-w, eN(b), sN(b), pN(b), pad);
    star(b+w, eS(b), sS(b), pS(b), pad);
    s = stars(R.pDiff(b));
    if ~isempty(s)
        top = max([eN(b)+sN(b), eS(b)+sS(b)]) + 1.3*pad;
        plot([b-w b-w b+w b+w], [top-0.3*pad top top top-0.3*pad], 'k-', 'LineWidth',0.8);
        text(b, top, s, 'HorizontalAlignment','center','VerticalAlignment','bottom', ...
            'FontWeight','bold','FontSize',8);
    end
end
set(gca,'XTick',1:nB,'XTickLabel',lab,'XTickLabelRotation',15,'TickLabelInterpreter','none');
xlim([0.4 nB+0.6]); ylim([yl(1)-1.4*pad, yl(2)+2.6*pad]);
ylabel({'pairwise decoding','above own floor'});
title(ttl,'Interpreter','none');
legend(h, {'N-matched (all subjects, thinned)','relief-matched (within relief bands)'}, ...
    'Location','northoutside','Orientation','horizontal','Box','off','FontSize',8);
box off; hold off;
end

function star(x, d, se, p, pad)
    s = stars(p); if isempty(s), return; end
    if d >= 0, text(x, d+se+0.15*pad, s,'HorizontalAlignment','center', ...
            'VerticalAlignment','bottom','FontWeight','bold','FontSize',8);
    else,      text(x, d-se-0.15*pad, s,'HorizontalAlignment','center', ...
            'VerticalAlignment','top','FontWeight','bold','FontSize',8);
    end
end

function s = stars(p)
    if     isnan(p),  s = '';
    elseif p < 0.001, s = '***';
    elseif p < 0.01,  s = '**';
    elseif p < 0.05,  s = '*';
    else,             s = '';
    end
end
