function plotTest2DimFair(R, ttl, varargin)
% plotTest2DimFair  Three-bar summary of the dimension-fair (2-class) Test 2.
%
%   plotTest2DimFair(R, ttl)
%   plotTest2DimFair(R, ttl, 'Dots', false)
%   plotTest2DimFair(R, ttl, 'Sets', {'full','null','readout','null1'})
%
%   R    - struct from run_test2_dimfair (needs BA, agg, boot, perm, sets,
%          dims, usable, target)
%   ttl  - figure title
%
% WHAT THE BARS ARE
%   full        decode from all k whitened coordinates        (everything)
%   null        decode from the k-1 directions orthogonal to w (everything
%               EXCEPT the relief the readout predicts)
%   readout     decode from the position along w alone        (predicted
%               relief and nothing else)
%   full_strat  full model with every comparison made WITHIN a band of actual
%               relief, i.e. Test 0 (only in run_test02_pairwise results)
%   full_nmatch full model with training thinned to the per-band size -- the
%               control that makes full_strat interpretable, since full_strat
%               also sees less data
%
% Bar height is out-of-fold BALANCED ACCURACY averaged over the 2-class
% targets (intervention pairs, or each intervention vs the rest). Chance is
% 0.5 because every target is a two-class problem -- which is the whole point
% of this version: in the 8-way run_test2 a 1-D feature cannot clear the floor
% no matter what it contains, so `readout` there was uninterpretable.
%
% WHAT THE LINES AND MARKS ARE
%   dashed segment over each bar   that feature set's own permutation floor
%                                  (group labels shuffled, geometry unchanged)
%   solid grey line at 0.5         analytic chance for a 2-class problem
%   error bars                     bootstrap-over-studies 95% interval
%   asterisks                      vs that set's permutation floor
%   faint dots                     one per target, to show the spread the
%                                  bar is averaging over
%
% READING IT HONESTLY
%   - The y-axis is truncated near chance; these are small effects (~0.53-0.56
%     against 0.50) and a 0-based axis would render all three bars identical.
%     The chance line is drawn solid so the truncation cannot be missed.
%   - Do NOT compare the `null` and `readout` bar HEIGHTS to each other: they
%     use k-1 and 1 dimensions respectively, so the gap conflates subspace
%     identity with dimensionality. Each bar against its own dashed floor is
%     the comparison this figure supports. For the dimension-matched contrasts
%     (readout vs a random 1-D direction, null vs a random (k-1)-D subspace)
%     see R.cmp / the *_contrasts.csv written by run_displays.
%
% Styling follows common_functions/plotTest2Acc.m.
%
% See also RUN_TEST2_DIMFAIR, PLOTTEST2ACC.

    p = inputParser;
    addParameter(p,'Dots',true,@(x)islogical(x)&&isscalar(x));
    addParameter(p,'Sets',{'full','null','readout'},@(x)iscellstr(x)||isstring(x));
    parse(p,varargin{:});
    showDots = p.Results.Dots;
    want = cellstr(p.Results.Sets);

    NICE = struct('full','full (all %d ICs)', ...
                  'null','null space (%d dims)', ...
                  'readout','readout axis (1 dim)', ...
                  'null1','best null dir (1 dim)', ...
                  'full1','best dir (1 dim)', ...
                  'full_strat','full, relief-matched (%d)', ...
                  'full_nmatch','full, N-matched (%d)');

    idx = cellfun(@(s) find(strcmp(R.sets,s),1), want, 'UniformOutput',false);
    miss = want(cellfun(@isempty, idx));
    assert(isempty(miss), 'plotTest2DimFair: R has no feature set(s): %s', strjoin(miss,', '));
    idx = cell2mat(idx);
    n = numel(idx);

    mu = R.agg(idx)';
    lo = zeros(n,1); hi = zeros(n,1); flo = nan(n,1); pv = nan(n,1);
    for i = 1:n
        ci = prctile(R.boot(:,idx(i)), [2.5 97.5]);
        lo(i) = mu(i)-ci(1); hi(i) = ci(2)-mu(i);
        pcol = R.perm(:,idx(i)); pcol = pcol(~isnan(pcol));
        if ~isempty(pcol)
            flo(i) = mean(pcol);
            pv(i)  = (1+sum(pcol >= mu(i)))/(numel(pcol)+1);
        end
    end

    lab = cell(n,1);
    for i = 1:n
        s = R.sets{idx(i)};
        if isfield(NICE,s), lab{i} = sprintf(NICE.(s), R.dims(idx(i)));
        else,               lab{i} = s;
        end
    end

    dots = R.BA(R.usable, idx);

    figure('Position',[0.5 0.5 460 330]); hold on;
    % Colour by WHAT the bar is, not by its position, so the same condition
    % keeps its colour whichever subset of sets is plotted.
    CMAP = struct('full',[0.35 0.35 0.35], 'full_strat',[0.45 0.65 0.40], ...
                  'full_nmatch',[0.60 0.60 0.60], 'null',[0.20 0.40 0.70], ...
                  'readout',[0.80 0.45 0.15], 'null1',[0.45 0.60 0.80], ...
                  'full1',[0.50 0.50 0.50]);
    for i = 1:n
        nm = R.sets{idx(i)};
        if isfield(CMAP,nm), fc = CMAP.(nm); else, fc = [0.5 0.5 0.5]; end
        bar(i, mu(i), 0.62, 'FaceColor', fc, 'EdgeColor','k');
    end

    % analytic chance first, so it sits behind the bars' annotations
    hC = plot([0.4 n+0.6],[0.5 0.5],'-','Color',[0.55 0.55 0.55],'LineWidth',1.1);

    if showDots
        for i = 1:n
            y = dots(:,i); y = y(~isnan(y));
            x = i + (rand(numel(y),1)-0.5)*0.30;
            scatter(x, y, 16, [0.25 0.25 0.25], 'filled', ...
                'MarkerFaceAlpha', 0.28, 'MarkerEdgeColor','none');
        end
    end

    errorbar(1:n, mu, lo, hi, 'k','linestyle','none','LineWidth',1.2,'CapSize',8);

    hF = gobjects(0);
    for i = 1:n
        if isnan(flo(i)), continue; end
        h = plot([i-0.34 i+0.34],[flo(i) flo(i)],'k--','LineWidth',1.3);
        if isempty(hF), hF = h; end
    end

    % axis limits from everything actually drawn, then the stars on top
    allY = [mu+hi; mu-lo; dots(:); flo(~isnan(flo)); 0.5];
    ymin = min(allY,[],'omitnan'); ymax = max(allY,[],'omitnan');
    pad  = max(0.02, 0.10*(ymax-ymin));
    ylo  = min(0.48, ymin-pad); yhi = ymax + 2.2*pad;

    for i = 1:n
        s = pStars(pv(i));
        if isempty(s), continue; end
        text(i, mu(i)+hi(i)+0.35*pad, s, 'Color','r', ...
            'HorizontalAlignment','center','VerticalAlignment','bottom','FontWeight','bold');
    end

    set(gca,'XTick',1:n,'XTickLabel',lab,'XTickLabelRotation',20, ...
            'TickLabelInterpreter','none');
    xlim([0.4 n+0.6]); ylim([ylo yhi]);
    ylabel('balanced accuracy (out of fold)');
    switch lower(R.target)
        case 'onevsrest', tname = 'one-vs-rest';
        case 'pairwise',  tname = 'intervention-pair';
        otherwise,        tname = R.target;
    end
    xlabel(sprintf('%d %s targets | %s', sum(R.usable), tname, upper(R.mode)));
    if ~isempty(hF)
        legend([hF hC], {'permutation floor','chance (0.5)'}, ...
            'Location','northoutside','Orientation','horizontal','Box','off');
    else
        legend(hC, 'chance (0.5)','Location','northoutside','Box','off');
    end
    title(ttl,'Interpreter','none'); box off; hold off;
end

% -------------------------------------------------------------------------
function s = pStars(p)
    if isnan(p),      s = '';
    elseif p < 0.001, s = '***';
    elseif p < 0.01,  s = '**';
    elseif p < 0.05,  s = '*';
    else,             s = '';
    end
end
