function fh = plotWSSwitch(R, ttl)
% PLOTWSSWITCH  Cosine between crossover switch vectors, full and null space.
% Heatmaps carry NO text (project rule); values and p are in R.Pairs / the CSV.

fh = figure('Color','w','Position',[100 100 1000 430]);
n = 256; t = linspace(0,1,n/2)';
cmap = [[t t ones(n/2,1)]; [ones(n/2,1) flipud(t) flipud(t)]];   % blue-white-red
M = {R.cosFull, R.cosNull}; nm = {'full space','null space (relief axis removed)'};
for i = 1:2
    ax = subplot(1,2,i);
    A = M{i}; A(logical(eye(size(A)))) = NaN;
    imagesc(ax, A, 'AlphaData', ~isnan(A)); axis(ax,'square');
    colormap(ax, cmap); clim(ax,[-1 1]); colorbar(ax);
    set(ax,'XTick',1:numel(R.labels),'XTickLabel',R.labels,'YTick',1:numel(R.labels), ...
        'YTickLabel',R.labels,'TickLabelInterpreter','none','Color',[.9 .9 .9]);
    xtickangle(ax,40); title(ax, nm{i});
end
sgtitle(fh, ttl, 'Interpreter','none');
end
