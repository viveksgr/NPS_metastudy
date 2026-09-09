function M = plotDecodeConfusion(R, ttl, varargin)
% plotDecodeConfusion  8x8 confusion matrix for the basic intervention decode.
%
% Built from the out-of-fold predictions in a run_decode_study result: rows are
% the TRUE intervention, columns the PREDICTED intervention, over scored
% subjects only. The diagonal is per-group recall (matches plotDecodeByGroup).
%
%   plotDecodeConfusion(R, 'Confusion - LOSO')
%   M = plotDecodeConfusion(R, ttl, 'Norm','row')
%
%   R    - struct from run_decode_study (GRP, yhat, ytrue, scored).
%   ttl  - title string.
%
%   Name-value options:
%     'Norm'     - 'row'  (default) each row normalised to sum 1 -> recall;
%                  'col'  each column normalised -> precision;
%                  'none' raw counts.
%     'Cmap'     - colormap name/matrix (default a white->blue ramp).
%     'Annotate' - overlay the numeric value in each cell (default false).
%     'CLim'     - colour-axis limits (default [0 max(M)] for contrast; pass
%                  [0 1] for the literal proportion scale).
%
% Returns M, the (possibly normalised) confusion matrix (nG x nG).

    p = inputParser;
    addParameter(p, 'Norm', 'row', @(x) any(strcmpi(x,{'row','col','none'})));
    addParameter(p, 'Cmap', [], @(x) ischar(x)||isnumeric(x)||isstring(x));
    addParameter(p, 'Annotate', false, @(x) islogical(x)&&isscalar(x));
    addParameter(p, 'CLim', [], @(x) isnumeric(x)&&(isempty(x)||numel(x)==2));
    parse(p, varargin{:});
    nrm = lower(p.Results.Norm);

    GRP    = string(R.GRP(:));
    nG     = numel(GRP);
    scored = R.scored(:);
    ytrue  = string(R.ytrue(:));
    yhat   = string(R.yhat(:));

    % ---- raw counts over scored subjects ----
    C = zeros(nG,nG);
    for a = 1:nG
        ta = scored & (ytrue==GRP(a));
        for b = 1:nG
            C(a,b) = sum(ta & (yhat==GRP(b)));
        end
    end
    rowN = sum(C,2);          % scored N per true class
    colN = sum(C,1);          % predicted N per class

    % ---- normalise for display ----
    switch nrm
        case 'row'
            M = C ./ max(rowN,1);
            cbl = 'proportion of true class (recall on diagonal)';
        case 'col'
            M = C ./ max(colN,1);
            cbl = 'proportion of predicted class (precision on diagonal)';
        otherwise
            M = C;
            cbl = 'count';
    end
    if ~isempty(p.Results.CLim)
        clim = p.Results.CLim;
    else
        clim = [0 max(M(:))];         % scale to data range for contrast
        if clim(2) <= 0, clim(2) = 1; end
    end

    if isempty(p.Results.Cmap)
        cmap = parula;               % match the RDM heatmap in plotRSA
    else
        cmap = p.Results.Cmap;
    end

    figure('Position',[0.5 0.5 560 500]);
    imagesc(M, clim); colormap(cmap); axis square; hold on;
    cb = colorbar; cb.Label.String = cbl;

    % ---- optional cell annotations ----
    if p.Results.Annotate
        thr = clim(1) + 0.55*(clim(2)-clim(1));   % switch text to white on dark
        for a = 1:nG
            for b = 1:nG
                if strcmpi(nrm,'none')
                    s = sprintf('%d', C(a,b));
                else
                    s = sprintf('%.2f', M(a,b));
                end
                tc = 'k'; if M(a,b) > thr, tc = 'w'; end
                text(b, a, s, 'HorizontalAlignment','center', ...
                     'VerticalAlignment','middle', 'FontSize',8, 'Color',tc);
            end
        end
    end

    % ---- diagonal highlight ----
    for a = 1:nG
        rectangle('Position',[a-0.5 a-0.5 1 1],'EdgeColor','k','LineWidth',1.4);
    end

    set(gca,'XTick',1:nG,'XTickLabel',cellstr(GRP),'XTickLabelRotation',45, ...
            'YTick',1:nG,'YTickLabel',cellstr(GRP), ...
            'TickLabelInterpreter','none','TickLength',[0 0]);
    xlabel('predicted intervention'); ylabel('true intervention');
    title(ttl,'Interpreter','none');
    box on; hold off;
end
