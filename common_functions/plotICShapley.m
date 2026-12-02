function plotICShapley(R, ttl, varargin)
% plotICShapley  Each component's Shapley SHARE of pairwise decoding, full
%                space (dark) and null space (light), from run_ic_shapley.
%
% A share is phi_j / v(all): the fraction of the space's above-floor decoding
% signal attributable to component j, with information shared between
% components SPLIT among them (not double-counted as in d, not zeroed as in
% leave-one-out). Shares sum to 100% within each space; a negative share means
% that, on average over subsets, adding the component made decoding worse.
%
% Sorted by the null-space share. Stars = two-tailed paired permutation p on
% phi_j (every subset shares the same label shuffles).
%
% ERROR BARS ('ErrorBar'):
%   'phi' (default)  +-1 bootstrap SE of phi_j, divided by the OBSERVED total:
%                    the Shapley value's own uncertainty on the share scale,
%                    and the quantity the p-value tests.
%   'ratio'          +-1 bootstrap SE of the share itself (each draw's phi over
%                    that draw's total). Honest but nearly uninformative here:
%                    the null-space total is small and noisy (0.069 +- 0.020),
%                    so resamples whose total approaches zero inflate every
%                    share (motor 52% +- 44%) -- uncertainty in the
%                    DENOMINATOR, not in the component.
%
%   plotICShapley(R, 'Fair share of decoding')
%   plotICShapley(R, ttl, 'ErrorBar','ratio')
%
% See also RUN_IC_SHAPLEY, PLOTICNULLSPACEMAP.

p = inputParser;
addParameter(p,'ErrorBar','phi',@(x)any(strcmpi(x,{'phi','ratio'})));
parse(p,varargin{:});
k = numel(R.coords);
nm = cell(k,1);
for j = 1:k
    if isempty(R.labels{j}), nm{j} = R.coords{j};
    else,                    nm{j} = sprintf('%s %s', R.coords{j}, R.labels{j});
    end
end
[~,o] = sort(R.shareNull,'descend');
if strcmpi(p.Results.ErrorBar,'ratio')
    eFall = R.seShareFull; eNall = R.seShareNull;
else
    eFall = R.seFull / R.vFull(end); eNall = R.seNull / R.vNull(end);
end
sF = 100*R.shareFull(o); eF = 100*eFall(o); pF = R.pFull(o);
sN = 100*R.shareNull(o); eN = 100*eNall(o); pN = R.pNull(o); nm = nm(o);
eF(isnan(eF)) = 0; eN(isnan(eN)) = 0;

cF = [0.40 0.42 0.47]; cN = [0.55 0.78 0.72];
figure('Position',[0.5 0.5 680 380]);
axes('Position',[0.11 0.30 0.86 0.52]); hold on;
w = 0.19; h = gobjects(2,1);
for j = 1:k
    h(1) = bar(j-w, sF(j), w*1.75, 'FaceColor',cF, 'EdgeColor','k');
    h(2) = bar(j+w, sN(j), w*1.75, 'FaceColor',cN, 'EdgeColor','k');
end
errorbar((1:k)-w, sF, eF, 'k','LineStyle','none','LineWidth',1.0,'CapSize',3);
errorbar((1:k)+w, sN, eN, 'k','LineStyle','none','LineWidth',1.0,'CapSize',3);
plot([0.4 k+0.6],[0 0],'k-','LineWidth',0.8);
yAll = [sF+eF; sF-eF; sN+eN; sN-eN];
yl = [min([0; yAll]) max(yAll)]; pad = 0.12*diff(yl);
for j = 1:k
    put_star(j-w, sF(j), eF(j), pF(j), pad);
    put_star(j+w, sN(j), eN(j), pN(j), pad);
end
set(gca,'XTick',1:k,'XTickLabel',nm,'XTickLabelRotation',40,'TickLabelInterpreter','none');
xlim([0.4 k+0.6]); ylim([yl(1)-1.6*pad, yl(2)+1.6*pad]);
ylabel({'Shapley share of', 'above-floor decoding (%)'});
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
