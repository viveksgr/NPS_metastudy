function plotInteractionSlopes(stats, cl_mat2, varargin)
% plotInteractionSlopes  Partial-regression ("added variable") panels for the
%   continuous-by-group interaction terms of a LinearMixedModel.
%
%   plotInteractionSlopes(stats, cl_mat2, 'Model', lme)
%
%   For a term like  Group:SIIPS  the fixed-effect coefficient is a SLOPE, so
%   there is no single per-subject value that averages to it (unlike a 0/1
%   group indicator). The honest "data behind the slope" is a partial-
%   regression scatter: for each group, plot every subject's study-adjusted
%   response against the covariate, with the fitted line whose slope is the
%   interaction beta.
%
%   For a subject in group g (each subject is in exactly one group):
%       adj_i = y_i - (fittedCond_i - fittedMarg_i)          % remove random study effect
%             = beta0_g + beta1_g * cov_i + e_i
%   so plotting adj_i vs cov_i gives points scattered about the line
%       y = beta0_g + beta1_g * x
%   where beta0_g is the group main effect and beta1_g is the interaction.
%   The CI band is built from the fixed-effect coefficient covariance.
%
%   Inputs
%     stats   - fixedEffects output rows for the interaction terms to plot
%               (e.g. stats(9:end,:)); needs .Name, .Estimate, .pValue.
%     cl_mat2 - Nx3 RGB, one row per passed term (same order as stats rows).
%
%   Name-value options
%     'Model'      - fitted LinearMixedModel (required).
%     'Covariate'  - name of the continuous covariate (default: auto-detected
%                    as the interaction token that is not a 0/1 group main effect).
%     'Sorting'    - sort panels by slope ascending (default false: keep order).
%     'Cols'       - number of columns in the panel grid (default min(4,N)).
%     'MarkerSize' - scatter marker area (default 8).
%     'Alpha'      - scatter opacity 0..1 (default 0.30).
%     'ShowCI'     - draw the slope CI band (default true).

    p = inputParser;
    addParameter(p, 'Model', [], @(x) isa(x,'LinearMixedModel'));
    addParameter(p, 'Covariate', '', @(x) ischar(x) || isstring(x));
    addParameter(p, 'Sorting', false, @(x) islogical(x)&&isscalar(x));
    addParameter(p, 'Cols', [], @(x) isempty(x) || (isnumeric(x)&&isscalar(x)&&x>=1));
    addParameter(p, 'MarkerSize', 8, @(x) isnumeric(x)&&isscalar(x));
    addParameter(p, 'Alpha', 0.30, @(x) isnumeric(x)&&isscalar(x)&&x>=0&&x<=1);
    addParameter(p, 'ShowCI', true, @(x) islogical(x)&&isscalar(x));
    parse(p, varargin{:});
    mdl    = p.Results.Model;
    covName= char(p.Results.Covariate);
    sorting= p.Results.Sorting;
    ncols  = p.Results.Cols;
    ms     = p.Results.MarkerSize;
    alpha  = p.Results.Alpha;
    showCI = p.Results.ShowCI;

    if isempty(mdl)
        error('plotInteractionSlopes:NeedModel','''Model'' (the fitted lme) is required.');
    end

    names = cellstr(string(stats.Name));
    n     = numel(names);
    if size(cl_mat2,1) < n
        error('cl_mat2 must have at least %d rows.', n);
    end
    if isfield(stats,'pValue') || (istable(stats) && ismember('pValue', stats.Properties.VariableNames))
        pvals = stats.pValue;
    else
        pvals = nan(n,1);
    end

    % --- model-derived quantities (rows aligned across all of these)
    allNames = mdl.CoefficientNames;
    allB     = mdl.Coefficients.Estimate(:);
    Cov      = mdl.CoefficientCovariance;
    Xf       = designMatrix(mdl,'Fixed');
    yc       = fitted(mdl,'Conditional',true);
    ym       = fitted(mdl,'Conditional',false);
    adj      = response(mdl) - (yc - ym);      % study-adjusted response
    tcrit    = tinv(0.975, mdl.DFE);

    % --- assemble per-term plotting data
    D = struct('name',{},'group',{},'x',{},'y',{},'b0',{},'b1',{},'i0',{},'i1',{},'p',{},'col',{});
    for k = 1:n
        nm = names{k};
        [grpTok, cvTok] = parseInteraction(nm, allNames, Xf, covName);
        if isempty(grpTok)
            warning('plotInteractionSlopes:Unparsed', ...
                'Could not identify a 0/1 group factor in term ''%s''; skipped.', nm);
            continue
        end
        if isempty(covName), covName = cvTok; end   % lock in on first detection

        i0 = find(strcmp(allNames, grpTok), 1);      % group main effect
        i1 = find(strcmp(allNames, nm), 1);          % interaction term
        if isempty(i0) || isempty(i1), continue; end

        members = Xf(:,i0) == 1;
        x = Xf(members, i1);                         % = covariate value for members
        y = adj(members);
        good = ~isnan(x) & ~isnan(y);

        D(end+1) = struct('name',nm,'group',grpTok, ...
            'x',x(good),'y',y(good),'b0',allB(i0),'b1',allB(i1), ...
            'i0',i0,'i1',i1,'p',pvals(k),'col',cl_mat2(k,:));  %#ok<AGROW>
    end

    m = numel(D);
    if m == 0
        error('plotInteractionSlopes:NothingToPlot','No interaction terms could be plotted.');
    end
    if sorting
        [~,so] = sort([D.b1],'ascend'); D = D(so);
    end

    % --- layout
    if isempty(ncols), ncols = min(4, m); end
    nrows = ceil(m / ncols);
    figure('Color','w','Position',[100 100 260*ncols 230*nrows]);
    tl = tiledlayout(nrows, ncols, 'TileSpacing','compact', 'Padding','compact');

    for j = 1:m
        ax = nexttile(tl); hold(ax,'on');
        d = D(j);

        % CI band + fitted line across the group's covariate range
        if numel(d.x) >= 2 && range(d.x) > 0
            xs = linspace(min(d.x), max(d.x), 100).';
            yhat = d.b0 + d.b1 * xs;
            if showCI
                vv = Cov(d.i0,d.i0) + xs.^2 * Cov(d.i1,d.i1) + 2*xs * Cov(d.i0,d.i1);
                band = tcrit * sqrt(max(vv,0));
                patch(ax, [xs; flipud(xs)], [yhat+band; flipud(yhat-band)], d.col, ...
                    'FaceAlpha', 0.18, 'EdgeColor','none');
            end
            plot(ax, xs, yhat, '-', 'Color', d.col*0.6, 'LineWidth', 2);
        end

        % subject points
        scatter(ax, d.x, d.y, ms, d.col, 'filled', ...
            'MarkerFaceAlpha', alpha, 'MarkerEdgeColor','none');

        yline(ax, 0, ':', 'Color',[0.6 0.6 0.6]);
        title(ax, sprintf('%s  (\\beta=%.2f%s)', d.group, d.b1, pStars(d.p)), ...
            'Interpreter','tex', 'FontWeight','normal');
        box(ax,'off');
        hold(ax,'off');
    end

    xlabel(tl, covName, 'Interpreter','none');
    ylabel(tl, 'adjusted NPS');
end

% ---------- helpers ----------
function [grpTok, covTok] = parseInteraction(name, allNames, Xf, covName)
% Identify which token of an "A:B" interaction is the 0/1 group factor and
% which is the continuous covariate.
    grpTok = ''; covTok = '';
    parts = strsplit(name, ':');
    for t = 1:numel(parts)
        tok = parts{t};
        if ~isempty(covName) && strcmp(tok, covName)
            covTok = tok; continue
        end
        j = find(strcmp(allNames, tok), 1);   % is it a standalone main-effect coefficient?
        isBinaryMain = ~isempty(j) && all(ismember(unique(Xf(~isnan(Xf(:,j)),j)), [0 1]));
        if isBinaryMain
            grpTok = tok;
        else
            covTok = tok;
        end
    end
end

function s = pStars(p)
    if     isnan(p),  s = '';
    elseif p < 0.001, s = ' ***';
    elseif p < 0.01,  s = ' **';
    elseif p < 0.05,  s = ' *';
    else,             s = '';
    end
end
