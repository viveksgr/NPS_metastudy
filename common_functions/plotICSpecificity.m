function plotICSpecificity(R, ttl, varargin)
% plotICSpecificity  Two-axis map of components: reliable? differentiating?
%
%   plotICSpecificity(R, 'Component specificity')
%
%   R   - struct from run_ic_specificity
%   ttl - title
%
% LEFT PANEL -- the two-axis plot that answers "specific or common?"
%   x  arm-level ICC(1)  : does the component measure anything reproducible
%                          (vertical dashed line = subject-reshuffle null p95)
%   y  RMS(d) across the classes : do interventions differ along it
%                          (horizontal dashed line = arm-shuffle null p95)
%   marker size  participation ratio PR -- the effective number of
%                interventions the component separates. SMALL marker = low PR
%                = specific to few interventions; LARGE = spread over many.
%
%   The quadrant names are the result. Upper right = intervention-related.
%   LOWER RIGHT = COMMON FACTOR: reliably measured, same across every
%   intervention. That quadrant is a finding, not a bin for rejects.
%   Left of the vertical line = too unreliable to place.
%
% RIGHT PANEL -- PR per component against its own null, so "specific" and
%   "uniform" can be read per component rather than inferred from marker size.
%
% Point labels are component names; this is a scatter, not an image plot, so
% labelling the points is the only way to read it (cf. the no-text rule, which
% is about drawing on the pixels of a heatmap/matrix/montage).
%
% See also RUN_IC_SPECIFICITY.

    p = inputParser;
    addParameter(p,'Q',[],@(x)isempty(x)||isnumeric(x));
    parse(p,varargin{:});

    nC = numel(R.coords);
    x = R.ICCarm(:); pr = R.PR(:);
    % Y IS THE EXCESS OVER EACH COMPONENT'S OWN NULL, not the raw RMS(d).
    % Components differ a lot in how big their null is (a high-variance
    % component like insula has a high noise floor), so a single horizontal
    % line drawn against RAW magnitude contradicts the per-component verdicts:
    % points would sit in the wrong shaded region relative to their own colour.
    % Subtracting each component's own null p95 makes the line at 0 exact for
    % every one of them, and incidentally rescales the story -- insula's raw
    % 0.397 is much less impressive once its own 0.350 floor is removed.
    y = R.Diff(:) - R.DiffNull95(:);
    xthr = mean(R.rel.nullP95);            % reliability threshold (near-identical)

    nm = cell(nC,1);
    for j = 1:nC
        if isempty(R.labels{j}), nm{j} = R.coords{j};
        else,                    nm{j} = sprintf('%s %s', R.coords{j}, R.labels{j});
        end
    end

    colMap = containers.Map( ...
        {'intervention-related','common factor','undetermined','uninformative'}, ...
        {[0.78 0.25 0.15], [0.20 0.45 0.70], [0.72 0.72 0.72], [0.88 0.88 0.88]});

    figure('Position',[0.5 0.5 980 420]);

    % ---------------- left: the two-axis map ----------------
    subplot(1,2,1); hold on;
    pad = 0.25*max(abs(y));
    xl = [0 max(x)*1.18]; yl = [min(y)-pad max(y)+pad];
    patch([xthr xl(2) xl(2) xthr],[0 0 yl(2) yl(2)], ...
        [0.98 0.93 0.91],'EdgeColor','none');
    patch([xthr xl(2) xl(2) xthr],[yl(1) yl(1) 0 0], ...
        [0.91 0.95 0.99],'EdgeColor','none');

    sz = 40 + 220*(pr-min(pr))/max(eps, range(pr));
    for j = 1:nC
        c = colMap(R.class{j});
        scatter(x(j), y(j), sz(j), c, 'filled', 'MarkerFaceAlpha',0.75, ...
            'MarkerEdgeColor','k');
        text(x(j)+0.004, y(j), nm{j}, 'FontSize',7.5,'Interpreter','none');
    end
    hV = plot([xthr xthr], yl, 'k--','LineWidth',1.1);
    hH = plot(xl, [0 0], 'k--','LineWidth',1.1);
    xlim(xl); ylim(yl);
    xlabel('arm-level ICC(1)   (reliability)');
    ylabel('RMS signed d MINUS its own null p95   (differentiation)');
    text(xl(2)*0.99, yl(2)*0.90,'intervention-related','HorizontalAlignment','right', ...
        'FontSize',8,'Color',[0.6 0.2 0.1],'FontWeight','bold');
    text(xl(2)*0.99, yl(1)*0.80,'below own null','HorizontalAlignment','right', ...
        'FontSize',8,'Color',[0.15 0.35 0.6],'FontWeight','bold');
    legend([hV hH],{'reliability null p95','own differentiation null'}, ...
        'Location','southwest','Box','off','FontSize',7.5);
    title('marker size = PR (effective no. of interventions)','FontSize',8.5, ...
        'FontWeight','normal');
    box off;

    % ---------------- right: PR vs its own null ----------------
    subplot(1,2,2); hold on;
    % ascending PR, so the specific components sit on the left and the
    % uniformly-involved ones on the right -- the axis then reads as a
    % specificity ordering rather than as IC index.
    [~,so] = sort(pr,'ascend');
    prS = pr(so); nullS = R.PRnullMean(so); nmS = nm(so); clsS = R.class(so);
    for j = 1:nC
        c = colMap(clsS{j});
        bar(j, prS(j), 0.66, 'FaceColor', c, 'EdgeColor','k', 'FaceAlpha',0.85);
        plot([j-0.36 j+0.36],[nullS(j) nullS(j)],'k--','LineWidth',1.2);
    end
    set(gca,'XTick',1:nC,'XTickLabel',nmS,'XTickLabelRotation',45, ...
        'TickLabelInterpreter','none');
    xlim([0.4 nC+0.6]); ylim([0 R.nG*1.05]);
    ylabel('participation ratio (effective no. of interventions)');
    xlabel(sprintf(['sorted by PR  |  dashed = that component''s own null PR  |  ' ...
        '1 = specific to one intervention, %d = all equally'], R.nG), 'FontSize',8);
    title('concentration of the profile','FontSize',8.5,'FontWeight','normal');
    box off;

    sgtitle(ttl,'FontWeight','bold','Interpreter','none');
end
