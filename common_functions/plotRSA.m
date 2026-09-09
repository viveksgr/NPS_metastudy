function plotRSA(R, ttl)
% plotRSA  Visualise the neural RDM from run_rsa: the 8x8 dissimilarity
%          heatmap next to a within-vs-between distance bar comparison.
%
%   plotRSA(R)
%   plotRSA(R, 'Neural RDM across interventions (C5)')
%
%   R   - struct from run_rsa (needs RDM, GRP, onDiag/offDiag, on/offDist,
%         gap, pPerm, metric).
%   ttl - title string (optional).

    if nargin < 2 || isempty(ttl), ttl = 'Neural RDM across interventions'; end
    GRP = R.GRP; nG = numel(GRP);

    figure('Position',[50 50 920 400]);

    % ---------------- heatmap ----------------
    subplot(1,2,1);
    imagesc(R.RDM); axis square; colorbar; colormap(gca, "sky");
    set(gca,'XTick',1:nG,'XTickLabel',GRP,'XTickLabelRotation',45, ...
            'YTick',1:nG,'YTickLabel',GRP,'TickLabelInterpreter','none');
    title(sprintf('%s\n(%s dist, diag = within-group floor)', ttl, R.metric), ...
          'Interpreter','none','FontSize',10);

    % ---------------- within vs between ----------------
    subplot(1,2,2); hold on;
    mu = [R.onDiag, R.offDiag];
    ci = [prctile(R.onDist,[2.5 97.5]); prctile(R.offDist,[2.5 97.5])];
    neg = mu(:) - ci(:,1); pos = ci(:,2) - mu(:);
    cols = [0.60 0.60 0.60; 0.20 0.40 0.70];
    for i = 1:2, bar(i, mu(i), 'FaceColor', cols(i,:), 'EdgeColor','k'); end
    errorbar(1:2, mu, neg', pos', 'k', 'linestyle','none','LineWidth',1.2,'CapSize',8);

    yr = max(mu + pos');
    st = pStars(R.pPerm);
    plot([1 1 2 2],[yr*1.05 yr*1.12 yr*1.12 yr*1.05],'k-','LineWidth',1);
    text(1.5, yr*1.13, sprintf('%s  (gap=%.3f, perm p=%.3f)', st, R.gap, R.pPerm), ...
         'HorizontalAlignment','center','VerticalAlignment','bottom','FontWeight','bold');

    set(gca,'XTick',1:2,'XTickLabel',{'within (diag)','between (off-diag)'}, ...
            'XTickLabelRotation',15,'TickLabelInterpreter','none');
    xlim([0.4 2.6]); ylim([0 yr*1.25]);
    ylabel('mean squared distance'); box off;
    title('within- vs between-intervention distance','FontSize',10);
end

function s = pStars(p)
    if     isnan(p),  s = 'n.s.';
    elseif p < 0.001, s = '***';
    elseif p < 0.01,  s = '**';
    elseif p < 0.05,  s = '*';
    else,             s = 'n.s.';
    end
end
