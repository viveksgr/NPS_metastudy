function plotPerICMatrix(R, ttl, varargin)
% plotPerICMatrix  Component x class map: which component separates which class.
%
%   plotPerICMatrix(R, 'Per-component discriminability')
%   plotPerICMatrix(R, ttl, 'Mode','raw', 'Fade',false)
%
%   R   - struct from run_decode_per_ic
%   ttl - title
%
% ROWS are components, labelled `IC3 insula (.15)` where the number in
% brackets is that component's arm-level ICC. It sits in the tick label on
% purpose: a cell in a low-ICC row should not carry an interpretive claim
% however strong its colour, and keeping the reliability next to the row name
% makes that impossible to overlook.
%
% COLUMNS are intervention classes. Each cell is that component's mean
% balanced accuracy over the 7 pairs the class takes part in, decoded from
% that ONE component alone (so every cell is 1-dimensional and cells are
% directly comparable -- no cell can win on dimensionality).
%
% COLOUR is balanced accuracy MINUS that cell's own permutation floor
% ('Mode','above', default), because the floor is not 0.5 and varies by cell.
% 'Mode','raw' colours raw balanced accuracy centred on 0.5 instead.
%
% SIGNIFICANCE IS SHOWN BY OPACITY, NOT BY TEXT. Cells surviving FDR across
% the whole grid are drawn at full opacity; the rest are faded. Nothing is
% printed on the image -- the numbers, p-values and q-values are in
% R.TableClass / the CSV. Set 'Fade',false to disable the fading.
%
% Options
%   'Mode'  'above' (default) | 'raw'
%   'Fade'  true (default): fade cells that do not survive FDR
%   'CLim'  colour limits; default symmetric about the centre from the data
%
% See also RUN_DECODE_PER_IC, PLOTDECODEPAIRWISEMATRIX.

    p = inputParser;
    addParameter(p,'Mode','above',@(x)any(strcmpi(x,{'above','raw'})));
    addParameter(p,'Fade',true,@(x)islogical(x)&&isscalar(x));
    % BH is the default. It works on p-values, each already referenced to its
    % own cell null, so it is automatically studentised -- unlike a max-stat on
    % a raw statistic, which is set by the widest-null cells and can never pass
    % a narrow-null one however extreme its own evidence.
    addParameter(p,'Correction','bh',@(x)any(strcmpi(x,{'fwer','bh'})));
    addParameter(p,'CBLabel','',@(x)ischar(x)||isstring(x));
    addParameter(p,'CLim',[],@(x)isnumeric(x)&&(isempty(x)||numel(x)==2));
    parse(p,varargin{:});
    mode = lower(p.Results.Mode);

    GRP = R.GRP; nC = numel(R.coords); nG = numel(GRP);
    switch mode
        case 'above'
            V = R.BAclass - R.FLclass; ctr = 0;
            cbl = 'balanced accuracy above own permutation floor';
        case 'raw'
            V = R.BAclass; ctr = 0.5;
            cbl = 'balanced accuracy (1 component, 2-class)';
    end

    if ~isempty(p.Results.CLim)
        cl = p.Results.CLim;
    else
        r = max(abs(V(:)-ctr),[],'omitnan');
        if isempty(r) || r==0 || isnan(r), r = 0.05; end
        cl = [ctr-r, ctr+r];
    end

    % row labels carry the component's reliability
    rowlab = cell(nC,1);
    for i = 1:nC
        lb = R.labels{i};
        if isempty(lb), rowlab{i} = sprintf('%s (%.2f)', R.coords{i}, R.ICC(i));
        else,           rowlab{i} = sprintf('%s %s (%.2f)', R.coords{i}, lb, R.ICC(i));
        end
    end

    figure('Position',[0.5 0.5 620 430]);
    im = imagesc(V, cl);
    colormap(diverging_bwr(256)); hold on;
    set(gca,'Color',[0.88 0.88 0.88]);

    % Fade only makes sense when SOMETHING survives. If nothing does, an
    % all-faded map reads as "uniformly nothing here", which is a different
    % and wronger claim than "no cell clears correction" -- so fall back to
    % full opacity and say so in the label instead.
    useFwer = strcmpi(p.Results.Correction,'fwer') && isfield(R,'sigFWER');
    if useFwer
        sig = R.sigFWER; bestq = min(R.Pfwer(:)); cname = 'max-stat FWER';
    else
        sig = R.sigClass; bestq = min(R.Qclass(:)); cname = 'BH-FDR';
    end
    anySig = any(sig(:));
    doFade = p.Results.Fade && anySig;
    A = ones(nC,nG);
    if doFade, A(~sig) = 0.32; end
    A(isnan(V)) = 0;
    set(im,'AlphaData',A);

    if ~isempty(p.Results.CBLabel), cbl = char(p.Results.CBLabel); end
    cb = colorbar; cb.Label.String = cbl;
    set(gca,'XTick',1:nG,'XTickLabel',GRP,'XTickLabelRotation',45, ...
            'YTick',1:nC,'YTickLabel',rowlab, ...
            'TickLabelInterpreter','none','TickLength',[0 0]);
    ylabel('component (arm-level ICC in brackets)');
    if doFade
        xlabel(sprintf('full opacity = survives %s at %.2f across all %d cells; faded = not', ...
            cname, R.cfg.Q, nC*nG), 'FontSize',8);
    elseif p.Results.Fade
        xlabel(sprintf('NO cell survives %s at %.2f across the %d cells (best %.2f); uncorrected p in the CSV', ...
            cname, R.cfg.Q, nC*nG, bestq), 'FontSize',8);
    end
    title(ttl,'Interpreter','none'); box on; hold off;
end

% -------------------------------------------------------------------------
function C = diverging_bwr(n)
    m = ceil(n/2);
    lo = [linspace(0.13,1,m)', linspace(0.32,1,m)', linspace(0.60,1,m)'];
    hi = [linspace(1,0.70,n-m)', linspace(1,0.10,n-m)', linspace(1,0.15,n-m)'];
    C = [lo; hi];
end
