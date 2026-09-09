function [R, p, rall] = plotCrossArmDecodingStability(Rc, cl_mat, GRP, ttl)
% plotCrossArmDecodingStability  Cross-arm stability of the 8-class decoding
%   weights in the crossover studies.
%
% For each crossover study and each of the 8 intervention classes, correlate
% the decoder's per-subject loading on that class in arm A vs arm B (the SAME
% subjects, index-paired). So each study yields 8 correlations -> an
% nStudy x 8 matrix. Tests all correlations jointly against 0 with a one-sample
% Wilcoxon signed-rank (one-sided, > 0), and draws a stacked bar per study with
% the 8 interventions colored by cl_mat.
%
%   [R,p] = plotCrossArmDecodingStability(Rc, cl_mat, GRP, ttl)
%     Rc     - struct array from run_mixture_withinsubj (needs PA, PB, names, study)
%     cl_mat - 8x3 RGB, one row per intervention (GRP order)
%     GRP    - intervention names in cl_mat order
%     R      - nStudy x 8 matrix of cross-arm correlations (NaN if unavailable)
%     p      - signed-rank p (all finite correlations vs 0, one-sided > 0)

    if nargin<4 || isempty(ttl), ttl='Cross-arm decoding-weight stability'; end
    if nargin<3 || isempty(GRP)
        GRP={'Cognitive','Conditioning','Control','Mindfulness', ...
             'Placebo','Placebo_C','Remifentanil','Social'};
    end
    nS=numel(Rc); nG=numel(GRP);

    % ---- nStudy x 8 cross-arm correlations ----
    R=nan(nS,nG);
    for i=1:nS
        PA=Rc(i).PA; PB=Rc(i).PB; names=string(Rc(i).names);
        if size(PA,1)<3, continue; end
        for c=1:numel(names)
            g=find(strcmp(GRP, char(names(c))),1);
            if isempty(g), continue; end
            R(i,g)=corr(PA(:,c), PB(:,c));
        end
    end
    rall=R(isfinite(R));

    % ---- signed-rank of the 40 correlations vs 0 (one-sided > 0) ----
    p=NaN;
    if numel(rall)>=2 && ~all(rall==rall(1))
        try, p=signrank(rall, 0, 'tail','right'); catch, p=NaN; end
    end

    % ---- stacked bar: x = study, stacked segments = 8 interventions ----
    figure('Position',[60 60 760 470]);
    Rp=R; Rp(~isfinite(Rp))=0;
    hb=bar(1:nS, Rp, 'stacked', 'EdgeColor','k', 'LineWidth',0.4);
    for g=1:nG, hb(g).FaceColor=cl_mat(g,:); end
    yline(0,'k-','LineWidth',1);

    % single-line labels (newline-containing tick labels get split across ticks)
    xl=arrayfun(@(r) sprintf('study %s: %s/%s', char(string(r.study)), r.A, r.B), Rc, 'UniformOutput',false);
    set(gca,'XTick',1:nS,'XTickLabel',xl,'XTickLabelRotation',18,'TickLabelInterpreter','none');
    xlim([0.4 nS+0.6]);
    ylabel('cross-arm correlation (stacked over interventions)');
    legend(hb, GRP, 'Location','eastoutside','Interpreter','none','Box','off');
    if isnan(p), pstr='p = n/a'; elseif p<0.001, pstr='p < 0.001'; else, pstr=sprintf('p = %.3f',p); end
    title(sprintf('%s\nsigned-rank of %d cross-arm correlations > 0:  %s   (median r = %+.2f)', ...
        ttl, numel(rall), pstr, median(rall)), 'Interpreter','none');
    box off;
end
