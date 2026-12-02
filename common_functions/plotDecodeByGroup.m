function plotDecodeByGroup(R, cl_mat, ttl, varargin)
% plotDecodeByGroup  Bar plot of basic LDA decoding accuracy: one grey bar for
%                    overall accuracy, then one coloured bar per intervention
%                    (within-group recall). Bars are the mean across studies,
%                    error bars the SEM across studies, and each faded dot is
%                    one study's value. Asterisks mark the study-mean exceeding
%                    the dashed floor -- a permutation test when
%                    run_decode_study supplied one (R.PermFloor), else the
%                    original one-sided t-test against analytic chance.
%
%   plotDecodeByGroup(R, cl_mat, 'Decode study - LOSO')
%   plotDecodeByGroup(R, cl_mat, ttl, 'sortBars', true)
%
%   R       - struct from run_decode_study (GRP, AccMean, AccSE, OverallMean,
%             OverallSE, studyOverall, studyByGroup, Chance).
%   cl_mat  - nGx3 RGB, one row per group in run_decode_study's GRP order.
%   ttl     - title string.
%
%   Name-value options:
%     'sortBars' - false (default) keeps native group order (so LOSO and CV
%                  figures are comparable bar-for-bar). true sorts the coloured
%                  group bars ascending by mean recall; the overall bar stays
%                  first.
%     'yLabel'   - y-axis label.
%     'dotAlpha' - marker face alpha for the per-study dots (default 0.5).
%
%   Styling follows common_functions/plotTest0ByGroup.m.

    p = inputParser;
    addParameter(p, 'sortBars', false, @(x) islogical(x) && isscalar(x));
    addParameter(p, 'yLabel', 'Decoding accuracy', @(x) ischar(x)||isstring(x));
    addParameter(p, 'dotAlpha', 0.5, @(x) isnumeric(x)&&isscalar(x));
    % 'p95' (default) draws each bar's null 95th PERCENTILE -- the height it
    % actually has to clear for p<.05 -- plus a faint line at the null mean.
    % 'mean' restores the old behaviour of drawing only the mean, which is a
    % descriptive floor and NOT a decision threshold: a bar can sit far above
    % the null mean and still be non-significant if that null is wide
    % (Remifentanil: bar 0.182, null mean 0.110, but null p95 0.212, p=.11).
    addParameter(p, 'FloorStat', 'p95', @(x) any(strcmpi(x,{'p95','mean'})));
    parse(p, varargin{:});
    sortBars = p.Results.sortBars;

    accM   = R.AccMean(:);
    accSE  = R.AccSE(:);
    names  = string(R.GRP(:));
    nG     = numel(accM);
    dots   = R.studyByGroup;      % 1xnG cell of per-study values

    % Prefer the permutation floor over the analytic 1/nG line when
    % run_decode_study computed one: it is where this pipeline actually sits,
    % and its p-values make no normality assumption about study proportions.
    % Falls back to analytic chance + t-test for older result structs.
    usePerm = isfield(R,'PermFloor') && ~isnan(R.PermFloor);
    if usePerm
        % pGrpUsed is the canonical "p the figure shows" field; pGrpPerm is the
        % fallback for structs saved before it existed.
        if isfield(R,'pGrpUsed'), pGrp = R.pGrpUsed(:); else, pGrp = R.pGrpPerm(:); end
        if isfield(R,'pOverallUsed'), pOver = R.pOverallUsed; else, pOver = R.pOverallPerm; end
        meanGrp  = R.PermFloorGrp(:);
        meanOver = R.PermFloor;
        % the threshold, when the raw null draws were kept. The two decoders
        % name them differently -- run_decode_study: PermGrp/PermOverall;
        % run_decode_pairwise: PermNullGrp/PermNullOverall -- and this used to
        % check only the first, so the PAIRWISE figure silently fell back to
        % the null MEAN while the 8-way figure drew the 95th percentile: the
        % same dashed line meant two different things in two figures.
        [nullG, nullO] = perm_draws(R);
        useP95 = strcmpi(p.Results.FloorStat,'p95') && ~isempty(nullG);
        if useP95
            floGrp  = prctile(nullG, 95, 1)';
            floOver = prctile(nullO, 95);
            floTxt  = sprintf('null 95th pct (%s-level) = the p<.05 threshold', R.PermScheme);
        else
            floGrp  = meanGrp; floOver = meanOver;
            floTxt  = sprintf('permutation floor, null MEAN (%s-level)', R.PermScheme);
        end
    else
        pGrp    = R.pGrp(:);
        pOver   = R.pOverall;
        floGrp  = repmat(R.Chance, nG, 1);
        floOver = R.Chance;
        meanGrp = floGrp; meanOver = floOver; useP95 = false;
        floTxt  = sprintf('chance (1/%d)', nG);
    end

    if size(cl_mat,1) < nG
        error('cl_mat must have at least %d rows (one per group).', nG);
    end

    ord = (1:nG)';
    if sortBars
        [~, ord] = sort(accM, 'ascend'); ord = ord(:);
    end
    accMS  = accM(ord);
    accSES = accSE(ord);
    meanGrpS = meanGrp(ord);
    pGrpS  = pGrp(ord);
    floGrpS= floGrp(ord);
    namesS = names(ord);
    clS    = cl_mat(ord,:);
    dotsS  = dots(ord);

    figure('Position',[0.5 0.5 520 320]); hold on;

    grey = [0.6 0.6 0.6];
    % --- overall bar at x = 1 ---
    bar(1, R.OverallMean, 'FaceColor', grey, 'EdgeColor', 'k');
    % --- per-group bars at x = 2 .. nG+1 ---
    for i = 1:nG
        bar(i+1, accMS(i), 'FaceColor', clS(i,:), 'EdgeColor', 'k');
    end

    % --- per-study dots (each dot = one study), x-jittered ---
    xj = @(nn) (rand(nn,1)-0.5)*0.26;
    yo = R.studyOverall(:);
    scatter(1 + xj(numel(yo)), yo, 16, grey*0.7, 'filled', ...
        'MarkerFaceAlpha', p.Results.dotAlpha, 'MarkerEdgeColor','none');
    for i = 1:nG
        yv = dotsS{i}(:);
        if isempty(yv), continue; end
        scatter((i+1) + xj(numel(yv)), yv, 16, clS(i,:)*0.7, 'filled', ...
            'MarkerFaceAlpha', p.Results.dotAlpha, 'MarkerEdgeColor','none');
    end

    % --- SEM error bars (drawn on top of bars & dots) ---
    errorbar(1, R.OverallMean, R.OverallSE, 'k', 'LineStyle','none', ...
        'LineWidth', 1.2, 'CapSize', 6);
    for i = 1:nG
        if ~isnan(accSES(i))
            errorbar(i+1, accMS(i), accSES(i), 'k', 'LineStyle','none', ...
                'LineWidth', 1.2, 'CapSize', 6);
        end
    end

    % --- floor: one dashed segment per bar (per-group floors can differ
    % slightly under permutation, since each group's recall has its own null) ---
    hCh = plot([0.6 1.4], [floOver floOver], 'k--', 'LineWidth', 1.2);
    hMu = gobjects(0);
    if useP95
        hMu = plot([0.6 1.4],[meanOver meanOver],':','Color',[0.55 0.55 0.55], ...
            'LineWidth',1.1);
    end
    for i = 1:nG
        plot([i+0.6 i+1.4], [floGrpS(i) floGrpS(i)], 'k--', 'LineWidth', 1.2);
        if useP95
            plot([i+0.6 i+1.4],[meanGrpS(i) meanGrpS(i)],':', ...
                'Color',[0.55 0.55 0.55],'LineWidth',1.1);
        end
    end

    % y-limit from bars + dots + SE caps
    allv = [R.OverallMean + nz(R.OverallSE); accMS + nz(accSES); ...
            yo; vertcat(dotsS{:}); floGrpS; floOver; 1];
    ymax = max(allv, [], 'omitnan');
    off  = 0.03 * ymax;

    % --- significance asterisks (study-mean > chance) above the SE cap ---
    so = pStars(pOver);
    if ~isempty(so)
        top = max([R.OverallMean + nz(R.OverallSE); yo], [], 'omitnan');
        text(1, top + off, so, 'HorizontalAlignment','center', ...
             'VerticalAlignment','bottom', 'FontWeight','bold');
    end
    for i = 1:nG
        s = pStars(pGrpS(i));
        if isempty(s), continue; end
        top = max([accMS(i) + nz(accSES(i)); dotsS{i}(:)], [], 'omitnan');
        text(i+1, top + off, s, 'HorizontalAlignment','center', ...
             'VerticalAlignment','bottom', 'FontWeight','bold');
    end

    set(gca, 'XTick', 1:nG+1, 'XTickLabel', ['Overall'; cellstr(namesS)], ...
             'XTickLabelRotation', 45, 'TickLabelInterpreter', 'none');
    xlim([0.4 nG+1.6]);
    % ylim([0, min(1.08, ymax + 0.10)]);
    ylabel(p.Results.yLabel);
    title(ttl, 'Interpreter','none');
    if useP95
        legend([hCh hMu],{floTxt,'null mean (descriptive floor)'}, ...
            'Location','northoutside','Orientation','horizontal','Box','off','FontSize',8);
    else
        legend(hCh, floTxt, ...
            'Location','northoutside','Orientation','horizontal','Box','off');
    end
    box off;
    hold off;
end

function [nullG, nullO] = perm_draws(R)
% Raw permutation draws under either decoder's field names; [] if not kept.
    nullG = []; nullO = [];
    if isfield(R,'PermGrp') && ~isempty(R.PermGrp)
        nullG = R.PermGrp;      nullO = R.PermOverall;         % run_decode_study
    elseif isfield(R,'PermNullGrp') && ~isempty(R.PermNullGrp)
        nullG = R.PermNullGrp;  nullO = R.PermNullOverall;     % run_decode_pairwise
    end
end

function y = nz(x), y = x; y(isnan(y)) = 0; end

function s = pStars(p)
    if     isnan(p),  s = '';
    elseif p < 0.001, s = '***';
    elseif p < 0.01,  s = '**';
    elseif p < 0.05,  s = '*';
    else,             s = '';
    end
end
