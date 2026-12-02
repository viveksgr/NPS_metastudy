function M = plotDecodePairwiseMatrix(R, ttl, varargin)
% plotDecodePairwiseMatrix  8x8 discriminability matrix: the pairwise analogue
%                           of a confusion matrix.
%
%   plotDecodePairwiseMatrix(R, '...')
%   M = plotDecodePairwiseMatrix(R, ttl, 'Mode','above', 'Order','cluster')
%
%   R   - struct from run_decode_pairwise (GRP, PairI, PairJ, PairBA,
%         PairFloor, PairP)
%   ttl - title string
%
% HOW TO READ IT, AND HOW IT DIFFERS FROM A CONFUSION MATRIX
%   A confusion matrix (plotDecodeConfusion) is asymmetric: cell (i,j) is how
%   often true class i was CALLED j by one 8-way decoder. That only exists if
%   there is a single multiclass decision rule.
%
%   Here every pair has its own 2-class decoder, so there is no "called j"
%   count. What the matrix holds instead is, per cell, the balanced accuracy of
%   separating i from j -- symmetric by construction, since separating i from j
%   is the same problem as separating j from i. So:
%
%     HIGH cell  = the two interventions are neurally distinguishable
%     LOW  cell  = they are CONFUSABLE (this is the confusion-matrix reading:
%                  near the floor means the decoder cannot tell them apart)
%
%   It therefore reads like the off-diagonal of a confusion matrix, with
%   "confusable" as low rather than high.
%
%   THE DIAGONAL IS BLANK, not zero. "How distinguishable is Placebo from
%   Placebo" has no pairwise decoder. The meaningful diagonal would be a
%   within-group noise floor (split a group in half and try to separate the
%   halves, which should land at chance) -- run_rsa already computes that
%   matched-N within-group floor, so it is not duplicated here.
%
% Options
%   'Mode'     'acc'   (default) raw balanced accuracy, colour centred on 0.5
%              'above' balanced accuracy MINUS that pair's own permutation
%                      floor, centred on 0. Slightly more honest, because the
%                      floors are not exactly 0.5 (they run ~0.46-0.49), but
%                      harder to read off as an accuracy.
%   'Order'    'none'    (default) nps_group_names order, so the matrix lines
%                        up bar-for-bar with the other decode figures
%              'cluster' hierarchical clustering with the accuracies as
%                        distances (high accuracy = far apart), which puts
%                        mutually confusable interventions next to each other
%   'Annotate' false (default) -- NO TEXT INSIDE THE IMAGE. Set true to print
%              the value in each cell; the numbers live in
%              outputs/decode/decode_pairwise_pairs.csv instead, so the figure
%              stays a clean image.
%   'Stars'    false (default), same reason. Set true to mark cells significant
%              against their OWN permutation floor (per-pair p, uncorrected
%              across the 28 pairs).
%   'CLim'     colour limits; default symmetric about the centre from the data
%
% Returns M, the nG x nG matrix actually plotted (NaN on the diagonal, and in
% the row/column order used).
%
% See also RUN_DECODE_PAIRWISE, PLOTDECODECONFUSION, PLOTRSA.

    p = inputParser;
    addParameter(p,'Mode','acc',@(x)any(strcmpi(x,{'acc','above'})));
    addParameter(p,'Order','none',@(x)any(strcmpi(x,{'none','cluster'})));
    addParameter(p,'Annotate',false,@(x)islogical(x)&&isscalar(x));
    addParameter(p,'Stars',false,@(x)islogical(x)&&isscalar(x));
    addParameter(p,'CLim',[],@(x)isnumeric(x)&&(isempty(x)||numel(x)==2));
    parse(p,varargin{:});
    mode = lower(p.Results.Mode);

    GRP = string(R.GRP(:)); nG = numel(GRP);
    assert(isfield(R,'PairI') && isfield(R,'PairJ'), ...
        ['plotDecodePairwiseMatrix: R has no PairI/PairJ. Re-run ' ...
         'run_decode_pairwise -- older result structs did not store the ' ...
         'pair indices.']);

    % ---- fill the symmetric matrix ----
    Acc = nan(nG); Flo = nan(nG); Pv = nan(nG);
    for q = 1:numel(R.PairBA)
        a = R.PairI(q); b = R.PairJ(q);
        Acc(a,b) = R.PairBA(q);  Acc(b,a) = R.PairBA(q);
        if isfield(R,'PairFloor'), Flo(a,b) = R.PairFloor(q); Flo(b,a) = R.PairFloor(q); end
        if isfield(R,'PairP'),     Pv(a,b)  = R.PairP(q);     Pv(b,a)  = R.PairP(q);     end
    end

    switch mode
        case 'acc'
            V = Acc; ctr = 0.5;
            cbl = 'pairwise balanced accuracy';
        case 'above'
            V = Acc - Flo; ctr = 0;
            cbl = 'balanced accuracy above own permutation floor';
    end

    % ---- ordering ----
    ord = (1:nG)';
    if strcmpi(p.Results.Order,'cluster')
        % Distance = accuracy: easy to separate -> far apart. The diagonal is
        % NaN and linkage will not take that, so it is set to the minimum
        % (a group is maximally close to itself).
        Dm = Acc; Dm(isnan(Dm)) = min(Acc(:),[],'omitnan');
        Dm = (Dm+Dm')/2; Dm(1:nG+1:end) = 0;
        try
            ord = optimalleaforder(linkage(squareform(Dm,'tovector'),'average'), Dm)';
        catch
            ord = (1:nG)';
            warning('plotDecodePairwiseMatrix:cluster','clustering failed; native order used');
        end
    end
    M = V(ord,ord); Ma = Acc(ord,ord); Mp = Pv(ord,ord); names = GRP(ord);

    % ---- symmetric colour limits about the centre ----
    if ~isempty(p.Results.CLim)
        cl = p.Results.CLim;
    else
        r = max(abs(M(:)-ctr),[],'omitnan');
        if isempty(r) || r == 0 || isnan(r), r = 0.1; end
        cl = [ctr-r, ctr+r];
    end

    % Extra height: the rotated tick labels plus the xlabel need the room, and
    % axis square would otherwise push the xlabel off the canvas.
    figure('Position',[0.5 0.5 600 610]);
    % Diverging blue-white-red so the centre (chance / the floor) is white and
    % the sign of the deviation is immediately visible -- some pairs really do
    % fall below their floor.
    imagesc(M, cl);
    set(gca,'Color',[0.88 0.88 0.88]);          % shows through the NaN diagonal
    set(findobj(gca,'Type','image'),'AlphaData',~isnan(M));
    colormap(diverging_bwr(256)); axis square; hold on;
    % colormap('sky'); axis square; hold on;
    cb = colorbar; cb.Label.String = cbl;

    % ---- cell text ----
    if p.Results.Annotate || p.Results.Stars
        thr = 0.62*(cl(2)-cl(1))/2;             % white text on saturated cells
        for a = 1:nG
            for b = 1:nG
                if a == b || isnan(M(a,b)), continue; end
                s = '';
                if p.Results.Annotate
                    if strcmp(mode,'acc'), s = sprintf('%.2f', Ma(a,b));
                    else,                  s = sprintf('%+.2f', M(a,b));
                    end
                end
                if p.Results.Stars
                    st = pStars(Mp(a,b));
                    if ~isempty(st), s = [s newline st]; end   %#ok<AGROW>
                end
                if isempty(s), continue; end
                tc = 'k'; if abs(M(a,b)-mean(cl)) > thr, tc = 'w'; end
                text(b, a, s, 'HorizontalAlignment','center', ...
                     'VerticalAlignment','middle','FontSize',7.5,'Color',tc);
            end
        end
    end

    % ---- grey out the diagonal explicitly so it reads as "not defined" ----
    for a = 1:nG
        rectangle('Position',[a-0.5 a-0.5 1 1], ...
            'FaceColor',[0.88 0.88 0.88],'EdgeColor',[0.6 0.6 0.6]);
    end

    set(gca,'XTick',1:nG,'XTickLabel',cellstr(names),'XTickLabelRotation',45, ...
            'YTick',1:nG,'YTickLabel',cellstr(names), ...
            'TickLabelInterpreter','none','TickLength',[0 0]);
    title(ttl,'Interpreter','none');
    if strcmp(mode,'acc')
        sub = sprintf('white = 0.50   |   per-pair permutation floors %.2f-%.2f', ...
            min(Flo(:),[],'omitnan'), max(Flo(:),[],'omitnan'));
    else
        sub = 'white = that pair''s own permutation floor';
    end
    xlabel(sub,'FontSize',8);
    box on; hold off;
end

% -------------------------------------------------------------------------
function C = diverging_bwr(n)
% Blue -> white -> red. Built here rather than pulled from a toolbox so the
% figure looks the same on any install.
    m = ceil(n/2);
    lo = [linspace(0.13,1,m)', linspace(0.32,1,m)', linspace(0.60,1,m)'];
    hi = [linspace(1,0.70,n-m)', linspace(1,0.10,n-m)', linspace(1,0.15,n-m)'];
    C = [lo; hi];
end

function s = pStars(p)
    if     isnan(p),  s = '';
    elseif p < 0.001, s = '***';
    elseif p < 0.01,  s = '**';
    elseif p < 0.05,  s = '*';
    else,             s = '';
    end
end
