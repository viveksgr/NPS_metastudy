function plotReadoutWeights(R, ttl)
% plotReadoutWeights  Bar plot of the standardized readout weights (one bar per
%   neural dimension) with cluster-bootstrap CIs. NPS/SIIPS are highlighted so
%   "is the readout just NPS?" can be read straight off the figure.
%
%   plotReadoutWeights(R)                 % R from run_readout_weights
%   plotReadoutWeights(R, 'Readout weights (C5)')

    if nargin < 2 || isempty(ttl), ttl = 'Readout weights'; end
    C = R.C; k = numel(C); w = R.w; ci = R.ci;

    figure('Position',[50 50 max(480,95*k) 340]); hold on;
    yline(0,'k-','LineWidth',0.8);

    % grey bars; NPS/SIIPS coloured to flag the pain-signature coordinates
    cols = repmat([0.6 0.6 0.6], k, 1);
    for j = 1:k
        if     strcmpi(C{j},'NPS'),   cols(j,:) = [0.80 0.15 0.15];
        elseif strcmpi(C{j},'SIIPS'), cols(j,:) = [0.90 0.55 0.10];
        end
    end
    for j = 1:k, bar(j, w(j), 'FaceColor', cols(j,:), 'EdgeColor','k'); end

    neg = w - ci(:,1); pos = ci(:,2) - w;
    errorbar(1:k, w, neg, pos, 'k', 'linestyle','none','LineWidth',1.1,'CapSize',7);

    set(gca,'XTick',1:k,'XTickLabel',C,'TickLabelInterpreter','none');
    xlim([0.4 k+0.6]);
    lo = min([ci(:,1); 0]); hi = max([ci(:,2); 0]); pad = 0.12*(hi-lo);
    ylim([lo-pad hi+pad]);
    ylabel('standardized weight (\beta on relief)');
    title(ttl,'Interpreter','none'); box off;

    % annotate the functional NPS check, NOT just the joint weight -- the joint
    % NPS weight is near zero only because NPS is collinear with the other
    % coordinates, so on its own it would badly mislead.
    inps = find(strcmpi(C,'NPS'),1);
    if ~isempty(inps)
        if isfield(R,'corr_aNPS') && ~isnan(R.corr_aNPS)
            msg = sprintf(['NPS joint |w| = %.0f%% (collinearity)\n' ...
                           'corr(axis, NPS) = %+.2f\n' ...
                           'R^2 NPS-only %.2f of %.2f (%.0f%%)'], ...
                          100*R.share(inps), R.corr_aNPS, R.R2_npsonly, R.R2, ...
                          100*R.R2_npsonly/R.R2);
        else
            msg = sprintf('NPS = %.0f%% of \\Sigma|w|   (R^2=%.2f)', 100*R.share(inps), R.R2);
        end
        text(0.98, 0.03, msg, 'Units','normalized', ...
             'HorizontalAlignment','right','VerticalAlignment','bottom', ...
             'FontSize',8,'FontWeight','bold','Color',[0.55 0.1 0.1]);
    end
    hold off;
end
