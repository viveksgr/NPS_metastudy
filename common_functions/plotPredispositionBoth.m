function plotPredispositionBoth(Rc, cl_mat, GRP, ttl)
% plotPredispositionBoth  Predisposition scatter for BOTH interventions of each
%   crossover study: does a subject's OFF-arm loading on an intervention predict
%   their ON-arm loading on that same intervention?
%
%   Layout: 2 rows x nS columns.
%     row 1 = the A intervention of each study (x=P(A|other arm), y=P(A|A arm))
%     row 2 = the B intervention of each study (x=P(B|other arm), y=P(B|B arm))
%   So a 3-study set gives 6 panels.
%
%   plotPredispositionBoth(Rc, cl_mat, GRP, 'Predisposition (old 3 studies)')
%
%   Rc     - struct array from run_mixture_withinsubj (needs pBA,pAA,pAB,pBB,A,B)
%   cl_mat - Nx3 RGB, one row per intervention (GRP order)
%   GRP    - intervention names in cl_mat row order

    if nargin < 4 || isempty(ttl), ttl = 'Predisposition: off-arm vs on-arm loading'; end
    if nargin < 3 || isempty(GRP)
        GRP = {'Cognitive','Conditioning','Control','Mindfulness', ...
               'Placebo','Placebo_C','Remifentanil','Social'};
    end
    nS = numel(Rc);

    figure('Position',[40 40 330*nS 620]);
    zz = []; ww = []; slopes = [];          % Fisher-z pool + per-panel slopes
    for i = 1:nS
        % --- row 1: intervention A ---
        subplot(2, nS, i);
        [rA,~,nA,sA] = panel(Rc(i).pBA, Rc(i).pAA, Rc(i).A, Rc(i).study, cl_mat, GRP);
        zz(end+1) = atanh(rA); ww(end+1) = nA-3; slopes(end+1) = sA; %#ok<AGROW>
        % --- row 2: intervention B ---
        subplot(2, nS, nS+i);
        [rB,~,nB,sB] = panel(Rc(i).pAB, Rc(i).pBB, Rc(i).B, Rc(i).study, cl_mat, GRP);
        zz(end+1) = atanh(rB); ww(end+1) = nB-3; slopes(end+1) = sB; %#ok<AGROW>
    end

    % pooled group stat (fixed-effect over all 2*nS correlations shown)
    ok = isfinite(zz) & isfinite(ww) & ww>0; zz=zz(ok); ww=ww(ok);
    zb = sum(zz.*ww)/sum(ww); se = 1/sqrt(sum(ww));
    rp = tanh(zb); ci = tanh([zb-1.96*se, zb+1.96*se]);
    pp = 2*(1-normcdf(abs(zb/se)));
    if pp < 0.001, pstr = 'p < 0.001'; else, pstr = sprintf('p = %.3f', pp); end

    % nonparametric group test: one-sample signed-rank that the per-panel
    % regression slopes are systematically > 0 (one-sided).
    sl = slopes(isfinite(slopes)); psr = NaN;
    if numel(sl) >= 2 && ~all(sl==sl(1))
        try, psr = signrank(sl, 0, 'tail', 'right'); catch, psr = NaN; end
    end
    if isnan(psr), srstr = 'n/a'; else, srstr = sprintf('p = %.3f', psr); end

    sgtitle(sprintf(['%s\npooled (both sides, fixed-effect): r = %+.2f  [%+.2f, %+.2f],  %s' ...
        '\nsigned-rank of %d panel slopes > 0:  %s (1-sided)'], ...
        ttl, rp, ci(1), ci(2), pstr, numel(sl), srstr), 'FontWeight','bold');
end

function [r,p,n,slope] = panel(x, y, interv, study, cl_mat, GRP)
    col = [0.4 0.4 0.4];
    j = find(strcmp(GRP, interv), 1);
    if ~isempty(j), col = cl_mat(j,:); end
    [r,p] = corr(x, y); n = numel(x);

    hold on;
    scatter(x, y, 44, col, 'filled', 'MarkerFaceAlpha',0.7, 'MarkerEdgeColor','k');
    b = polyfit(x, y, 1); xx = linspace(min(x), max(x), 50); slope = b(1);
    plot(xx, polyval(b,xx), '-', 'Color', col*0.7, 'LineWidth', 2.5);

    st = ''; if p<.001, st='***'; elseif p<.01, st='**'; elseif p<.05, st='*'; end
    xlabel(sprintf('off-arm  P(%s | other arm)', interv), 'Interpreter','none');
    ylabel(sprintf('on-arm  P(%s | %s arm)', interv, interv), 'Interpreter','none');
    title(sprintf('study %s: %s\nr=%+.2f %s (p=%.3f, n=%d)', study, interv, r, st, p, numel(x)), ...
          'Interpreter','none', 'FontSize', 9);
    axis square; box off; grid on;
end
