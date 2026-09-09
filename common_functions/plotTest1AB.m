function plotTest1AB(R, cl_mat, ttl, varargin)
% plotTest1AB  Bar plots of the Test-1 separation split: on-axis (a) vs
%              null-space (b) squared separation, with SE across pairs.
%
%   plotTest1AB(R, cl_mat, ttl)                      % overall: 2 bars
%   plotTest1AB(R, cl_mat, ttl, 'byGroup', true)     % per intervention
%
%   R      - struct returned by run_test1 (needs pairs, permA/permB, pAg/pBg)
%   cl_mat - Nx3 RGB, one row per intervention (GRP order), used in byGroup mode.
%
%   Asterisks mark significance against the PERMUTATION NOISE FLOOR (labels
%   shuffled), i.e. "is this component larger than sampling noise produces".
%   NB this figure therefore speaks to whether a and b are individually real,
%   NOT to whether the null space is enriched relative to the readout axis -
%   that comparison needs the isotropy/per-dimension reference (see run_test1
%   benchmark 2), which is deliberately not drawn here.
%
%   Styling follows common_functions/plotFixedEffects.m.

    p = inputParser;
    addParameter(p, 'byGroup', false, @(x) islogical(x) && isscalar(x));
    addParameter(p, 'GRP', {});
    parse(p, varargin{:});
    byGroup = p.Results.byGroup;
    GRP = p.Results.GRP;
    if isempty(GRP)
        if isfield(R,'GRP'), GRP = R.GRP;
        else, GRP = {'Cognitive','Conditioning','Control','Mindfulness', ...
                     'Placebo','Placebo_C','Remifentanil','Social'};
        end
    end

    P = R.pairs;
    aAll = [P.a]'; bAll = [P.b]';

    if ~byGroup
        % ---------- overall: mean a vs mean b ----------
        mu = [mean(aAll), mean(bAll)];
        se = [sem(aAll),  sem(bAll)];
        pv = [getfielddef(R,'pA',NaN), getfielddef(R,'pB',NaN)];

        figure('Position',[0.5 0.5 400 280]); hold on;
        cols = [0.45 0.45 0.45; 0.20 0.40 0.70];
        for i = 1:2
            bar(i, mu(i), 'FaceColor', cols(i,:), 'EdgeColor','k');
        end
        errorbar(1:2, mu, se, 'k', 'linestyle','none', 'LineWidth',1.2, 'CapSize',8);

        yr = max(mu+se);
        % per-bar significance vs the permutation NOISE FLOOR (is each real?)
        for i = 1:2
            s = pStars(pv(i));
            if isempty(s), continue; end
            text(i, mu(i)+se(i)+0.04*yr, s, 'Color','r', ...
                 'HorizontalAlignment','center','VerticalAlignment','bottom', ...
                 'FontWeight','bold');
        end

        % --- between-bar test: is the null space MORE than the axis? ---
        % Compared PER DIMENSION. Raw b>a is expected under isotropy alone
        % (b spans k-1 dims => b ~ (k-1)*a), so the honest statistic is the
        % per-dimension enrichment ratio r=[b/(k-1)]/a vs its permutation null.
        k  = local_k(R);
        r  = getfielddef(R,'r',NaN);
        pR = getfielddef(R,'pR',NaN);

        % bracket sits just above the bars and carries the per-dimension verdict
        ybr = yr*1.12;
        plot([1 1 2 2],[yr*1.03 ybr ybr yr*1.03],'k-','LineWidth',1);
        text(1.5, ybr*1.03, sprintf('null-space vs axis (per dim):\nr=%.2f, p=%.3f%s', ...
             r, pR, sig_word(r,pR)), 'HorizontalAlignment','center', ...
             'VerticalAlignment','bottom','FontWeight','bold','FontSize',9);

        % isotropy (dimension-counting) reference: what b would be if the null
        % space were an undifferentiated random subspace of dimension k-1.
        ytopAll = ybr*1.10;
        if ~isnan(k)
            iso = (k-1)*mean(aAll);
            plot([1.55 2.45],[iso iso],'--','Color',[0.55 0.1 0.1],'LineWidth',1.4);
            text(2.0, iso, sprintf('isotropy: b would reach (k-1)\\timesa here'), ...
                 'Color',[0.55 0.1 0.1],'HorizontalAlignment','center', ...
                 'VerticalAlignment','bottom','FontSize',8);
            ytopAll = max(ytopAll, iso*1.14);
        end

        set(gca,'XTick',1:2,'XTickLabel',{'on-axis (a)','null-space (b)'}, ...
                'XTickLabelRotation',45,'TickLabelInterpreter','none');
        xlim([0.4 2.9]); ylim([0 ytopAll]);
        ylabel('squared separation');
        title(ttl,'Interpreter','none'); box off; hold off;

    else
        % ---------- per intervention ----------
        n = numel(GRP);
        mA = nan(n,1); sA = nan(n,1); mB = nan(n,1); sB = nan(n,1); cnt = zeros(n,1);
        for i = 1:n
            m = strcmp({P.g1}, GRP{i}) | strcmp({P.g2}, GRP{i});
            if ~any(m), continue; end
            cnt(i) = sum(m);
            mA(i) = mean(aAll(m)); sA(i) = sem(aAll(m));
            mB(i) = mean(bAll(m)); sB(i) = sem(bAll(m));
        end
        idx = find(cnt > 0);
        pAg = getfielddef(R,'pAg',nan(n,1));
        pBg = getfielddef(R,'pBg',nan(n,1));

        figure('Position',[0.5 0.5 620 340]); hold on;
        w = 0.38;
        hA = gobjects(1); hB = gobjects(1);
        for q = 1:numel(idx)
            i = idx(q); col = cl_mat(i,:);
            h1 = bar(q-w/2, mA(i), w, 'FaceColor', 1-0.45*(1-col), 'EdgeColor','k');
            h2 = bar(q+w/2, mB(i), w, 'FaceColor', col, 'EdgeColor','k');
            if q==1, hA = h1; hB = h2; end
        end
        errorbar((1:numel(idx))-w/2, mA(idx), sA(idx), 'k','linestyle','none', ...
                 'LineWidth',1.1,'CapSize',5);
        errorbar((1:numel(idx))+w/2, mB(idx), sB(idx), 'k','linestyle','none', ...
                 'LineWidth',1.1,'CapSize',5);

        yr = max([mA(idx)+sA(idx); mB(idx)+sB(idx)]);
        for q = 1:numel(idx)
            i = idx(q);
            put_star(q-w/2, mA(i), sA(i), pAg(i), yr);
            put_star(q+w/2, mB(i), sB(i), pBg(i), yr);
        end

        % --- per-group between-bar test (per-dimension enrichment r) ---
        k = local_k(R);
        permAg = getfielddef(R,'permAg',[]); permBg = getfielddef(R,'permBg',[]);
        for q = 1:numel(idx)
            i = idx(q);
            if isnan(k) || isnan(mA(i)) || mA(i)==0, continue; end
            rg = (mB(i)/(k-1)) / mA(i);                 % per-dim null/axis ratio
            pg = NaN;
            if ~isempty(permAg) && size(permAg,2) >= i
                rn = (permBg(:,i)/(k-1)) ./ permAg(:,i);
                rn = rn(isfinite(rn));
                if ~isempty(rn), pg = (1 + sum(rn >= rg)) / (numel(rn)+1); end
            end
            top = max(mA(i)+sA(i), mB(i)+sB(i)) + 0.09*yr;
            st = ''; if ~isnan(pg) && pg < 0.05 && rg > 1, st = '*'; end
            text(q, top, sprintf('r=%.2f%s', rg, st), 'HorizontalAlignment','center', ...
                 'VerticalAlignment','bottom','FontSize',8,'Color',[0.2 0.2 0.2]);
        end

        set(gca,'XTick',1:numel(idx),'XTickLabel',GRP(idx), ...
                'XTickLabelRotation',45,'TickLabelInterpreter','none');
        xlim([0.4 numel(idx)+0.6]); ylim([0 yr*1.34]);
        ylabel('squared separation');
        legend([hA hB], {'on-axis (a)','null-space (b)'}, ...
               'Location','northoutside','Orientation','horizontal','Box','off');
        title(ttl,'Interpreter','none'); box off; hold off;
    end
end

function put_star(x, mu, se, pv, yr)
    s = pStars(pv);
    if isempty(s), return; end
    if isnan(se), se = 0; end
    text(x, mu+se+0.03*yr, s, 'Color','r', 'HorizontalAlignment','center', ...
         'VerticalAlignment','bottom', 'FontWeight','bold', 'FontSize', 9);
end

function s = pStars(p)
    if     isnan(p),  s = '';
    elseif p < 0.001, s = '***';
    elseif p < 0.01,  s = '**';
    elseif p < 0.05,  s = '*';
    else,             s = '';
    end
end

function v = getfielddef(S, f, d)
    if isfield(S,f), v = S.(f); else, v = d; end
end

function s = sem(x)
    x = x(~isnan(x));
    if numel(x) < 2, s = NaN; else, s = std(x)/sqrt(numel(x)); end
end

function k = local_k(R)
% number of coordinates (so null-space dim = k-1)
    k = NaN;
    if isfield(R,'k') && ~isempty(R.k), k = R.k;
    elseif isfield(R,'cfg') && isfield(R.cfg,'COORDS'), k = numel(R.cfg.COORDS);
    end
end

function w = sig_word(r,p)
% one-word verdict for the per-dimension enrichment test
    if isnan(r) || isnan(p), w = '';
    elseif p < 0.05 && r > 1, w = '  (enriched)';
    else,                     w = '  (not enriched)';
    end
end
