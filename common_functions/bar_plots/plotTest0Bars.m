function plotTest0Bars(R, ttl, varargin)
% plotTest0Bars  Per-relief-band Test-0 decoding, with a leading "overall" bar.
%
% The first (dark) bar is the decode over ALL relief levels at once (unbanded,
% not relief-matched); the remaining bars are the within-band, relief-matched
% decodes. By default the y-axis is the permutation z-score
%       z = (observed - mean(null)) / std(null)
% so bands with different class counts (different chance / df) and the 8-class
% overall bar are directly comparable. Pass 'Metric','acc' for the raw
% study-mean balanced accuracy with per-study dots and a chance line instead.
%
%   plotTest0Bars(R, 'Test 0 by band - random CV')          % R from run_test0_decode
%   plotTest0Bars(R, ttl, 'Metric','acc')
%
%   R    - the full struct from run_test0_decode (uses R.byBand and R.overall).
%          A bare byBand table is also accepted (no overall bar then).
%   ttl  - title string.
%
%   Name-value options:
%     'Metric'   - 'z' (default) or 'acc'.
%     'yLabel'   - y-axis label (default depends on Metric).
%     'dotAlpha' - marker alpha for per-study dots in 'acc' mode (default 0.5).

    p = inputParser;
    addParameter(p, 'Metric', 'z', @(x) any(strcmpi(x,{'z','acc'})));
    addParameter(p, 'yLabel', '', @(x) ischar(x)||isstring(x));
    addParameter(p, 'dotAlpha', 0.5, @(x) isnumeric(x)&&isscalar(x));
    parse(p, varargin{:});
    metric = lower(p.Results.Metric);

    if isstruct(R) && isfield(R,'byBand')
        B = R.byBand; ov = R.overall;
    else
        B = R; ov = [];                          % bare table, no overall bar
    end

    % fall back to accuracy if z is unavailable (N_PERM=0)
    if strcmp(metric,'z') && (~ismember('z',B.Properties.VariableNames) || all(isnan(B.z)))
        warning('plotTest0Bars:noZ','no permutation z-scores (N_PERM=0); plotting accuracy.');
        metric = 'acc';
    end

    ovGrey = [0.40 0.40 0.40]; grey = [0.62 0.62 0.62];

    % assemble bars: overall first (if present), then bands
    labels = {}; cols = []; isOverall = [];
    if ~isempty(ov)
        labels{end+1} = 'Overall (all levels)'; cols(end+1,:) = ovGrey; isOverall(end+1) = true; %#ok<AGROW>
    end
    ok = ~isnan(B.BA_studymean);
    Bk = B(ok,:);
    for i = 1:height(Bk)
        labels{end+1} = sprintf('band %d (relief %+.2f, %d cls)', ...
            Bk.band(i), Bk.reliefMid(i), Bk.nClasses(i)); %#ok<AGROW>
        cols(end+1,:) = grey; isOverall(end+1) = false; %#ok<AGROW>
    end
    n = numel(labels);
    if n == 0, warning('plotTest0Bars:empty','nothing to plot'); return; end

    figure('Position',[0.5 0.5 max(500,95*n) 330]); hold on;

    if strcmp(metric,'z')
        % ------- z-score bars -------
        % error bar = observed study-mean SEM expressed in null-SD units
        yv = []; pv = []; ev = [];
        if ~isempty(ov)
            yv(end+1,1)=ov.z; pv(end+1,1)=ov.p; ev(end+1,1)=ov.SE/max(ov.null_std,eps);
        end
        yv = [yv; Bk.z]; pv = [pv; Bk.p]; ev = [ev; Bk.BA_se ./ max(Bk.null_std,eps)];

        for i = 1:n, bar(i, yv(i), 'FaceColor', cols(i,:), 'EdgeColor','k'); end
        for i = 1:n
            if ~isnan(ev(i))
                errorbar(i, yv(i), ev(i), 'k', 'LineStyle','none','LineWidth',1.2,'CapSize',6);
            end
        end
        plot([0.4 n+0.6], [0 0], '-', 'Color', [0.8 0.8 0.8], 'LineWidth', 1); % null level
        zc = 1.645;                                                            % one-sided p<.05
        hSig = plot([0.4 n+0.6], [zc zc], 'k--', 'LineWidth', 1.2);

        ymax = max([yv+arrayfun(@nz,ev); zc],[],'omitnan'); ymin = min([yv; 0],[],'omitnan');
        off = 0.03*max(ymax-ymin, eps);
        for i = 1:n
            s = pStars(pv(i)); if isempty(s), continue; end
            text(i, max(yv(i)+nz(ev(i)),0) + off, s, 'Color','r', 'HorizontalAlignment','center', ...
                 'VerticalAlignment','bottom', 'FontWeight','bold', 'FontSize',14);
        end
        yl = p.Results.yLabel; if isempty(yl), yl = 'Decoding z (vs permutation null)'; end
        ylabel(yl);
        ylim([min(ymin,0)-0.05*abs(ymin) , ymax + 0.14*max(ymax-ymin,eps)]);
        legend(hSig, {'p<.05 (one-sided, z=1.64)'}, 'Location','northoutside','Box','off');

    else
        % ------- accuracy bars (study-mean + SEM + per-study dots) -------
        yv=[]; sev=[]; dots={}; chance=[]; pv=[];
        if ~isempty(ov)
            yv(end+1,1)=ov.studymean; sev(end+1,1)=ov.SE; dots{end+1,1}=ov.perStudy;
            chance(end+1,1)=ov.Chance; pv(end+1,1)=ov.p;
        end
        yv=[yv; Bk.BA_studymean]; sev=[sev; Bk.BA_se]; dots=[dots; Bk.perStudy];
        chance=[chance; Bk.Chance]; pv=[pv; Bk.p];

        for i = 1:n, bar(i, yv(i), 'FaceColor', cols(i,:), 'EdgeColor','k'); end
        xj = @(nn) (rand(nn,1)-0.5)*0.26;
        for i = 1:n
            d = dots{i}(:); if isempty(d), continue; end
            scatter(i + xj(numel(d)), d, 14, cols(i,:)*0.7, 'filled', ...
                'MarkerFaceAlpha', p.Results.dotAlpha, 'MarkerEdgeColor','none');
        end
        for i = 1:n
            if ~isnan(sev(i))
                errorbar(i, yv(i), sev(i), 'k', 'LineStyle','none','LineWidth',1.2,'CapSize',6);
            end
        end
        hw = 0.42; hCh = gobjects(1);
        for i = 1:n
            h = plot([i-hw i+hw], [chance(i) chance(i)], 'k--','LineWidth',1.2);
            if i==1, hCh = h; end
        end
        allv = [yv; yv+arrayfun(@nz,sev); vertcat(dots{:}); chance];
        ymax = max(allv,[],'omitnan'); off = 0.03*max(ymax,eps);
        for i = 1:n
            s = pStars(pv(i)); if isempty(s), continue; end
            top = max([yv(i)+nz(sev(i)); dots{i}(:)],[],'omitnan');
            text(i, top+off, s, 'Color','r','HorizontalAlignment','center', ...
                 'VerticalAlignment','bottom','FontWeight','bold','FontSize',14);
        end
        yl = p.Results.yLabel; if isempty(yl), yl = 'Balanced accuracy'; end
        ylabel(yl); ylim([0, ymax + 0.14*max(ymax,eps)]);
        if isgraphics(hCh)
            legend(hCh, {'chance (1/nClasses)'}, 'Location','northoutside','Box','off');
        end
    end

    set(gca, 'XTick', 1:n, 'XTickLabel', labels, 'XTickLabelRotation', 30, ...
             'TickLabelInterpreter','none');
    xlim([0.4 n+0.6]);
    title(ttl, 'Interpreter','none');
    box off; hold off;
end

function y = nz(x), if isnan(x), y = 0; else, y = x; end, end

function s = pStars(p)
    if     isnan(p),  s = '';
    elseif p < 0.001, s = '***';
    elseif p < 0.01,  s = '**';
    elseif p < 0.05,  s = '*';
    else,             s = '';
    end
end
