function plotFixedEffects(stats, cl_mat2, varargin)
% plotFixedEffects  Bar plot of fixed-effect betas with SE error bars,
%                   sorted by descending beta, optionally with subject-level
%                   partial residuals overlaid as jittered dots.
%
%   plotFixedEffects(stats, cl_mat2)
%   plotFixedEffects(stats, cl_mat2, 'specialIntercept', false)
%   plotFixedEffects(stats, cl_mat2, 'Model', lme)                      % bars + subject dots
%   plotFixedEffects(stats, cl_mat2, 'Model', lme, 'PlotType', 'violin')% violins + beta/CI
%
%   stats   - struct/dataset returned by fixedEffects (must have .Estimate,
%             .SE/.Lower/.Upper, .pValue and .Name fields/columns).
%   cl_mat2 - Nx3 matrix of RGB colors, one row per coefficient (in the
%             original, unsorted order from stats).
%
%   Name-value options:
%     'SortDirection'    - 'descend' (default) orders bars from the largest beta
%                          to the smallest; 'ascend' orders most-negative first.
%                          Use 'ascend' for pain-signature outcomes so the
%                          analgesic end leads, matching an analgesia-oriented
%                          panel beside it.
%
%     'Parent'           - target axes. When given, the panel is drawn into that
%                          axes instead of a new figure, so several can be
%                          tiled (see fig_lmm_covariate_grid).
%
%     'specialIntercept' - if true (default), keep the first coefficient in
%                          first position and color it gray. If false, sort
%                          all coefficients together. Colors are always
%                          reordered with their original coefficient rows.
%
%     'PlotType'        - 'bar' (default) or 'violin'. 'violin' replaces the
%                          bars with a kernel-density violin of each group's
%                          subject partial residuals (requires 'Model'), and
%                          overlays the fixed-effect beta as a point with its
%                          CI error bar. Subject dots default OFF in violin
%                          mode (the violin already shows the distribution);
%                          set 'ShowSubjects', true to add them back.
%     'ViolinWidth'     - max half-width of a violin (default 0.40)
%     'ViolinAlpha'     - violin fill opacity 0..1 (default 0.55)
%
%     'Model'            - the fitted LinearMixedModel (from fitlme). When
%                          supplied, subject-level dots are overlaid on each
%                          bar. Because the bars are partially-pooled fixed
%                          effects (not raw group means), we cannot plot raw
%                          values. Instead we plot PARTIAL RESIDUALS:
%                              adj_i = y_i - (fittedCond_i - fittedMarg_i)
%                          i.e. each subject's response with the random
%                          (study) effect removed. For a one-hot group
%                          indicator, the mean of adj_i over that group's
%                          subjects equals the fixed-effect beta exactly, so
%                          the dot cloud is centered on the bar. Coefficients
%                          matched to stats rows by name; a coefficient whose
%                          fixed-effects design column is not a 0/1 group
%                          indicator (e.g. an intercept or continuous term)
%                          gets no dots.
%     'ShowSubjects'    - toggle dots (default true when Model is given)
%     'JitterWidth'     - half-width of horizontal jitter (default 0.28)
%     'SubjectMarkerSize'- marker area for dots (default 8)
%     'SubjectAlpha'    - dot opacity 0..1 (default 0.30). With partial
%                          opacity, overlapping dots composite, so denser
%                          regions of the cloud read as more saturated.
%     'SubjectColor'    - RGB for dots. Default [] => color each group's dots
%                          with that bar's color (from cl_mat2). Pass a 1x3
%                          RGB to force a single color for all dots instead.

    p = inputParser;
    addParameter(p, 'specialIntercept', true, @(x) islogical(x) && isscalar(x));
    addParameter(p, 'PlotType', 'bar', @(x) any(validatestring(x, {'bar','violin'})));
    addParameter(p, 'Model', [], @(x) isempty(x) || isa(x,'LinearMixedModel'));
    addParameter(p, 'ShowSubjects', true, @(x) islogical(x) && isscalar(x));
    addParameter(p, 'JitterWidth', 0.28, @(x) isnumeric(x)&&isscalar(x)&&x>=0);
    addParameter(p, 'SubjectMarkerSize', 8, @(x) isnumeric(x)&&isscalar(x));
    addParameter(p, 'SubjectAlpha', 0.30, @(x) isnumeric(x)&&isscalar(x)&&x>=0&&x<=1);
    addParameter(p, 'SubjectColor', [], @(x) isempty(x) || (isnumeric(x)&&isequal(size(x),[1 3])));
    addParameter(p, 'ViolinWidth', 0.40, @(x) isnumeric(x)&&isscalar(x)&&x>0);
    addParameter(p, 'ViolinAlpha', 0.55, @(x) isnumeric(x)&&isscalar(x)&&x>=0&&x<=1);
    % Draw into an existing axes instead of opening a new figure, so these
    % panels can be tiled. Everything below works off gca, so making the
    % target current is all that is needed.
    addParameter(p, 'Parent', [], @(x) isempty(x) || isgraphics(x,'axes'));
    % Which end of the scale leads. 'descend' (default) puts the largest beta
    % first; 'ascend' puts the most negative first, which is what you want
    % when the outcome is a pain signature and the analgesic effects are the
    % negative ones.
    addParameter(p, 'SortDirection', 'descend', ...
        @(x) any(validatestring(x, {'ascend','descend'})));
    parse(p, varargin{:});
    parentAx     = p.Results.Parent;
    sortDir      = validatestring(p.Results.SortDirection, {'ascend','descend'});
    specialIntercept = p.Results.specialIntercept;
    plotType     = validatestring(p.Results.PlotType, {'bar','violin'});
    mdl          = p.Results.Model;
    jitterWidth  = p.Results.JitterWidth;
    subjMS       = p.Results.SubjectMarkerSize;
    subjAlpha    = p.Results.SubjectAlpha;
    subjColor    = p.Results.SubjectColor;
    violinWidth  = p.Results.ViolinWidth;
    violinAlpha  = p.Results.ViolinAlpha;

    isViolin = strcmp(plotType, 'violin');
    if isViolin && isempty(mdl)
        error('plotFixedEffects:ViolinNeedsModel', ...
            'PlotType ''violin'' requires the fitted model via ''Model'' (to build subject partial residuals).');
    end
    % Violins already show the distribution, so dots default OFF in violin mode
    % (unless the caller explicitly asked for them). Bars keep dots on by default.
    userSetShow = ~ismember('ShowSubjects', p.UsingDefaults);
    if isViolin && ~userSetShow
        showSubjects = false;
    else
        showSubjects = p.Results.ShowSubjects && ~isempty(mdl);
    end
    % subject partial residuals are needed for either dots or violins
    needSubj = ~isempty(mdl) && (showSubjects || isViolin);

    betas = stats.Estimate;
    lo    = stats.Lower;
    up    = stats.Upper;
    pval  = stats.pValue;
    names = stats.Name;
    n     = numel(betas);

    if size(cl_mat2,1) < n
        error('cl_mat2 must have at least %d rows (one per coefficient).', n);
    end

    % --- compute per-coefficient subject partial residuals (original order)
    subjVals = cell(n,1);
    if needSubj
        subjVals = computePartialResiduals(mdl, names);
    end

    originalIdx = (1:n)';
    if specialIntercept
        % The intercept stays pinned in first position; the rest sort under it,
        % and 'descend' here means the same thing as below once reversed.
        [~, sortIdx] = sort(betas(2:end), flipDir(sortDir));
        idx = [1; sortIdx(:) + 1];
    else
        [~, idx] = sort(betas, sortDir);
        idx = idx(:);
    end

    betas    = betas(idx);
    lo       = lo(idx);
    up       = up(idx);
    pval     = pval(idx);
    names    = names(idx);
    cl_mat2  = cl_mat2(idx,:);
    subjVals = subjVals(idx);
    originalIdx = originalIdx(idx);

    if specialIntercept
        cl_mat2(originalIdx == 1,:) = [0.5 0.5 0.5];
    end

    negLen = betas - lo;
    posLen = up - betas;
    cf = 1.6;
    if isempty(parentAx)
        figure('Position',[0.5 0.5 cf*320 cf*240]);
    else
        axes(parentAx); %#ok<LAXES>  -- make the caller's tile current
    end
    hold on;
    if isViolin
        % violin = KDE of subject partial residuals, clipped to observed range
        for i = 1:n
            v = subjVals{i};
            if numel(v) < 2 || std(v) == 0, continue; end
            xq = linspace(min(v), max(v), 100);
            f  = ksdensity(v, xq);
            hw = (f / max(f)) * violinWidth;          % half-width, same max per violin
            patch([i - hw, fliplr(i + hw)], [xq, fliplr(xq)], cl_mat2(i,:), ...
                  'FaceAlpha', violinAlpha, 'EdgeColor', [0.3 0.3 0.3], 'LineWidth', 0.5);
        end
        yline(0)
    else
        for i = 1:n
            bar(i, betas(i), 'FaceColor', cl_mat2(i,:), 'EdgeColor', 'k');
        end
    end

    % subject dots (drawn over bars/violins, under the error bars)
    if showSubjects
        jitterStream = RandStream('twister','Seed',0); % reproducible, leaves global RNG alone
        for i = 1:n
            v = subjVals{i};
            if isempty(v), continue; end
            jit = (rand(jitterStream, numel(v), 1) - 0.5) * 2 * jitterWidth;
            if isempty(subjColor)
                dotCol = cl_mat2(i,:);     % match this bar's color
            else
                dotCol = subjColor;         % single color override
            end
            scatter(i + jit, v, subjMS, dotCol, 'filled', ...
                'MarkerFaceAlpha', subjAlpha, 'MarkerEdgeColor', 'none');
        end
    end

    errorbar(1:n, betas, negLen, posLen, 'k', 'linestyle', 'none', 'LineWidth', 1.2, 'CapSize', 8);
    if isViolin
        % mark the fixed-effect estimate (bars convey it via height; violins need a point)
        plot(1:n, betas, 'o', 'MarkerFaceColor', 'k', 'MarkerEdgeColor', 'w', ...
             'MarkerSize', 5, 'LineStyle', 'none');
    end

    % --- y range: include CIs and (if present) the subject/violin spread
    allLo = min(lo);
    allUp = max(up);
    if needSubj
        allv = vertcat(subjVals{:});
        if ~isempty(allv)
            allLo = min(allLo, min(allv));
            allUp = max(allUp, max(allv));
        end
    end
    yr     = allUp - allLo;
    offset = 0.03 * yr;

    for i = 1:n
        stars = pStars(pval(i));
        if isempty(stars), continue; end
        % place stars clear of both the CI and the dot cloud
        topRef = up(i); botRef = lo(i);
        if ~isempty(subjVals{i})
            topRef = max(topRef, max(subjVals{i}));
            botRef = min(botRef, min(subjVals{i}));
        end
        if betas(i) >= 0
            text(i, topRef + offset, stars, 'Color', 'r', ...
                 'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom', ...
                 'FontWeight', 'bold');
        else
            text(i, botRef - offset, stars, 'Color', 'r', ...
                 'HorizontalAlignment', 'center', 'VerticalAlignment', 'top', ...
                 'FontWeight', 'bold');
        end
    end

    set(gca, 'XTick', 1:n, 'XTickLabel', names, ...
             'XTickLabelRotation', 45, ...
             'TickLabelInterpreter', 'none');

    pad = 0.10 * yr;
    ylim([allLo - pad, allUp + pad]);
    ylabel('\beta (fixed effect)');
    box off;
    hold off;
end

function subjVals = computePartialResiduals(mdl, names)
% Per-coefficient partial residuals: adj_i = y_i - (fittedCond_i - fittedMarg_i).
% For a one-hot group indicator column the mean over the group's subjects
% equals the fixed-effect beta. Coefficients are matched to `names` by name;
% non-indicator columns (intercept / continuous) return [] (no dots).
    n = numel(names);
    subjVals = cell(n,1);

    yc  = fitted(mdl,'Conditional',true);   % X*beta + Z*b
    ym  = fitted(mdl,'Conditional',false);  % X*beta
    y   = response(mdl);                     % response actually used in the fit
    adj = y - (yc - ym);                     % remove the random (study) effect

    Xf     = designMatrix(mdl,'Fixed');      % rows aligned with y/adj
    cnames = mdl.CoefficientNames;

    warnedNonIndicator = false;
    for k = 1:n
        nm  = char(string(names{k}));
        col = find(strcmp(cnames, nm), 1);
        if isempty(col)
            continue                         % coefficient not in model -> no dots
        end
        cv = Xf(:,col);
        uv = unique(cv(~isnan(cv)));
        isBinary = all(ismember(uv, [0 1]));
        if isBinary && any(cv == 1) && ~all(cv == 1)
            subjVals{k} = adj(cv == 1);
        elseif ~warnedNonIndicator
            warning('plotFixedEffects:NonIndicatorTerm', ...
                ['Coefficient ''%s'' is not a 0/1 group indicator; subject dots ' ...
                 'are only defined for group-indicator terms and are skipped for it.'], nm);
            warnedNonIndicator = true;
        end
    end
end

function s = pStars(p)
    if     p < 0.001, s = '***';
    elseif p < 0.01,  s = '**';
    elseif p < 0.05,  s = '*';
    else,             s = '';
    end
end

function d = flipDir(d)
% specialIntercept sorts the non-intercept terms with the opposite keyword
% from the main branch (it always has), so honour SortDirection by flipping.
if strcmp(d,'descend'), d = 'ascend'; else, d = 'descend'; end
end
