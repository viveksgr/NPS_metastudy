function plotTest0ByGroup(R, cl_mat, ttl, varargin)
% plotTest0ByGroup  Bar plot of per-group Test-0 decoding accuracy (relief-
%                   matched). Bars are the mean recall across studies, error
%                   bars the SEM across studies, and each faded dot is one
%                   study's recall for that intervention. A dashed line marks
%                   chance; asterisks mark a one-sided t-test that the study-
%                   mean exceeds chance.
%
%   plotTest0ByGroup(R, cl_mat, 'Test 0 - leave-one-study-out')
%   plotTest0ByGroup(R, cl_mat, ttl, 'sortBars', true)
%
%   R       - table from run_test0_bygroup (Group, AccMean, AccSE, StudyVals,
%             pGrp, Chance).
%   cl_mat  - Nx3 RGB, one row per group in the ORIGINAL (unsorted) R order.
%   ttl     - title string.
%
%   Name-value options:
%     'sortBars' - false (default) keeps the native group order so that the
%                  CV and LOSO figures are directly comparable bar-for-bar.
%                  true sorts ascending by mean accuracy.
%     'yLabel'   - y-axis label.
%     'dotAlpha' - marker face alpha for the per-study dots (default 0.5).

    p = inputParser;
    addParameter(p, 'sortBars', false, @(x) islogical(x) && isscalar(x));
    addParameter(p, 'yLabel', 'Decoding accuracy (per-group recall)', @(x) ischar(x)||isstring(x));
    addParameter(p, 'dotAlpha', 0.5, @(x) isnumeric(x)&&isscalar(x));
    parse(p, varargin{:});
    sortBars = p.Results.sortBars;

    acc   = R.AccMean;
    se    = R.AccSE;
    pval  = R.pGrp;
    dots  = R.StudyVals;
    names = string(R.Group);
    chance = R.Chance(1);
    n     = numel(acc);

    if size(cl_mat,1) < n
        error('cl_mat must have at least %d rows (one per group).', n);
    end

    if sortBars
        [~, idx] = sort(acc, 'ascend'); idx = idx(:);
        acc = acc(idx); se = se(idx); pval = pval(idx);
        dots = dots(idx); names = names(idx); cl_mat = cl_mat(idx,:);
    end

    figure('Position',[0.5 0.5 460 300]); hold on;

    for i = 1:n
        bar(i, acc(i), 'FaceColor', cl_mat(i,:), 'EdgeColor', 'k');
    end

    % per-study dots (each dot = one study), x-jittered & faded
    xj = @(nn) (rand(nn,1)-0.5)*0.26;
    for i = 1:n
        yv = dots{i}(:);
        if isempty(yv), continue; end
        scatter(i + xj(numel(yv)), yv, 16, cl_mat(i,:)*0.7, 'filled', ...
            'MarkerFaceAlpha', p.Results.dotAlpha, 'MarkerEdgeColor','none');
    end

    % SEM error bars
    for i = 1:n
        if ~isnan(se(i))
            errorbar(i, acc(i), se(i), 'k', 'LineStyle','none', ...
                'LineWidth', 1.2, 'CapSize', 6);
        end
    end

    % chance line
    hCh = plot([0.4 n+0.6], [chance chance], 'k--', 'LineWidth', 1.2);

    % significance asterisks (study-mean > chance) above the SE cap / dots
    allv = [acc; acc+arrayfun(@nz,se); vertcat(dots{:}); chance];
    ymax = max(allv,[],'omitnan');
    off  = 0.03 * ymax;
    for i = 1:n
        stars = pStars(pval(i));
        if isempty(stars), continue; end
        top = max([acc(i)+nz(se(i)); dots{i}(:)], [], 'omitnan');
        text(i, top + off, stars, 'Color', 'r', ...
             'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom', ...
             'FontWeight', 'bold');
    end

    set(gca, 'XTick', 1:n, 'XTickLabel', cellstr(names), ...
             'XTickLabelRotation', 45, ...
             'TickLabelInterpreter', 'none');
    xlim([0.4 n+0.6]);
    ylim([0, ymax + 0.12*ymax]);
    ylabel(p.Results.yLabel);
    title(ttl, 'Interpreter','none');
    legend(hCh, {'chance'}, 'Location','northoutside','Orientation','horizontal','Box','off');
    box off;
    hold off;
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
