function class_slice_grid(R, volInfo, varargin)
% CLASS_SLICE_GRID  One sagittal + axial slice pair per intervention class.
%
%   class_slice_grid(R, volInfo)                       % top 1% of |diff|
%   class_slice_grid(R, volInfo, 'Threshold','p')      % p < 0.05 uncorrected
%   class_slice_grid(R, volInfo, 'Coords', C)          % C = nClass x 3 mm
%
% The 2 x nClass companion to plot_class_glm_maps: same per-class "this class vs
% all other arms" contrasts from run_class_glm, but as one compact publication
% figure instead of eight montages. Same visual idiom as ica_slice_grid.
%
% SHARED COLOUR SCALE, unlike ica_slice_grid. ICs are in arbitrary units so each
% panel there is scaled to its own range; these maps are all mean differences in
% the SAME contrast units, so one scale across panels is both possible and
% necessary -- per-panel scaling would make Placebo+C (max |diff| 0.53) look as
% strong as Remifentanil (2.09). Each panel's own threshold is printed beneath
% it, since with 'top' the cut-off is per-class.
%
% THRESHOLDS ARE EXPLORATORY AND THE TITLE SAYS SO. Nothing survives FWE on the
% difference in this dataset (best: Remifentanil 2.09 vs threshold 2.24), so
% neither option here is an inference. 'top' is the safer of the two:
%   'top'  per-class top TopPct of |diff|. Robust -- no variance estimate.
%   'p'    p < PThresh uncorrected, from the Welch t. Use with care: with 3-arm
%          classes the within-class SD can collapse and inflate t (see
%          run_class_glm). Milder at p<.05 than in the extreme tail, but it
%          still lets a few variance accidents in, and the surviving voxel
%          count is then not comparable across classes of different size.
%
% Sign: contrast is analgesia-signed (low minus high pain) and correlates +0.88
% with arm-mean NPS, so BLUE (negative) = less pain response = more analgesia.
%
% Inputs
%   R        from run_class_glm (needs .diff, .p, .classNames, .nArmPerClass)
%   volInfo  the ANALYSIS grid volInfo (from arm_mean_maps.mat / data_cell2)
%
% Options
%   'Threshold' 'top' (default) | 'p' | numeric |diff|
%   'TopPct'    percent kept by 'top' (default 1)
%   'PThresh'   p cut-off for 'p' (default 0.05)
%   'Classes'   subset / order of class names (default all, as in R)
%   'Coords'    nClass x 3 mm slice coords; NaN row = auto-pick that class
%   'Out'       stem (default 'outputs/fig_class_slice_grid.png')
%   'Res'       raster resolution (default 180)
%
% Writes the figure via save_fig (.png/.fig/.pdf) and the slice table via
% save_stats to outputs/class_slice_grid.csv.
%
% See also RUN_CLASS_GLM, PLOT_CLASS_GLM_MAPS, ICA_SLICE_GRID.

p = inputParser;
addParameter(p,'Threshold','top',@(x)ischar(x)||isstring(x)||isnumeric(x));
addParameter(p,'TopPct',1,@(x)isnumeric(x)&&isscalar(x)&&x>0&&x<100);
addParameter(p,'PThresh',0.05,@(x)isnumeric(x)&&isscalar(x)&&x>0&&x<1);
addParameter(p,'Classes',{},@(x)iscellstr(x)||isstring(x)||isempty(x));
addParameter(p,'Coords',[],@(x)isempty(x)||(isnumeric(x)&&size(x,2)==3));
addParameter(p,'Out',nps_path('outputs/fig_class_slice_grid.png'),@(x)ischar(x)||isstring(x));
addParameter(p,'Res',180,@(x)isnumeric(x)&&isscalar(x));
parse(p,varargin{:});
cfg = p.Results;

ica_add_toolboxes();

want = cellstr(cfg.Classes);
if isscalar(want) && isempty(want{1}), want = {}; end
if isempty(want), want = R.classNames; end
missing = setdiff(want, R.classNames);
assert(isempty(missing), 'class_slice_grid: unknown class(es): %s', ...
    strjoin(missing, ', '));
K = numel(want);

% ---- per-class thresholded maps ----
objs = cell(K,1); mmC = nan(K,3); thrV = nan(K,1); nSurv = nan(K,1);
how = '';
for j = 1:K
    c  = find(strcmp(R.classNames, want{j}), 1);
    d  = double(R.diff(:,c));
    d(~isfinite(d)) = 0;

    if isnumeric(cfg.Threshold)
        thr = abs(cfg.Threshold); how = sprintf('|diff| > %.3g', thr);
        d(abs(d) < thr) = 0;
    else
        switch lower(char(cfg.Threshold))
            case 'top'
                a = abs(d(d ~= 0));
                thr = prctile(a, 100 - cfg.TopPct);
                how = sprintf('EXPLORATORY per-class top %g%% of |diff|', cfg.TopPct);
                d(abs(d) < thr) = 0;
            case 'p'
                pv = R.p(:,c);
                keepv = isfinite(pv) & pv < cfg.PThresh;
                thr = min(abs(d(keepv)));
                if isempty(thr), thr = Inf; end
                how = sprintf('EXPLORATORY p < %g uncorrected', cfg.PThresh);
                d(~keepv) = 0;
            otherwise
                error('class_slice_grid: Threshold must be ''top'', ''p'' or a number');
        end
    end
    thrV(j) = thr; nSurv(j) = sum(d ~= 0);

    o = image_vector('volInfo', volInfo, 'dat', d);
    objs{j} = o;

    if ~isempty(cfg.Coords) && j <= size(cfg.Coords,1) && all(~isnan(cfg.Coords(j,:)))
        mmC(j,:) = cfg.Coords(j,:);
    else
        [~, mi] = max(abs(d));
        vox = double(o.volInfo.xyzlist(mi,:));
        mm  = (double(o.volInfo.mat) * [vox(:); 1])';
        mmC(j,:) = mm(1:3);
    end
end

% ---- one scale for every panel ----
% Split point is the SMALLEST per-class threshold so no class's surviving voxels
% fall inside the colourless band; each map is already zeroed below its own.
Mall = max(cellfun(@(o) max(abs(double(o.dat))), objs));
thrMin = min(thrV(isfinite(thrV)));
if isempty(thrMin) || ~isfinite(thrMin) || thrMin >= Mall, thrMin = 0.98*Mall; end
cr = [-Mall, -thrMin, thrMin, Mall];
scol = {[0 0 1] [0 1 1] [1 .5 0] [1 1 0]};   % blue-cyan neg / orange-yellow pos

% ---- draw ----
figure('Position',[20 20 190*K 520],'Color','w');
gap = 0.004; lm = 0.006; colw = (1 - 2*lm - (K-1)*gap)/K;
ySag = 0.535; yAx = 0.085; hRow = 0.40;
for j = 1:K
    x = lm + (j-1)*(colw+gap); o = objs{j}; mm = mmC(j,:);
    r = region(o);

    axS = axes('Position',[x ySag colw hRow]);
    d1 = fmridisplay; d1 = montage(d1,'sagittal','wh_slice',mm,'onerow', ...
        'existing_axes',axS,'nofigure','noverbose');
    if ~isempty(r), addblobs(d1,r,'splitcolor',scol,'cmaprange',cr,'noverbose'); end

    axA = axes('Position',[x yAx colw hRow]);
    d2 = fmridisplay; d2 = montage(d2,'axial','wh_slice',mm,'onerow', ...
        'existing_axes',axA,'nofigure','noverbose');
    if ~isempty(r), addblobs(d2,r,'splitcolor',scol,'cmaprange',cr,'noverbose'); end

    c = find(strcmp(R.classNames, want{j}), 1);
    annotation('textbox',[x 0.955 colw 0.04], ...
        'String',sprintf('%s  (%d arms)', want{j}, R.nArmPerClass(c)), ...
        'EdgeColor','none','HorizontalAlignment','center', ...
        'FontWeight','bold','FontSize',10,'Interpreter','none');
    annotation('textbox',[x 0.505 colw 0.028],'String',sprintf('x=%d',round(mm(1))), ...
        'EdgeColor','none','HorizontalAlignment','center','FontSize',7,'Color',[.4 .4 .4]);
    annotation('textbox',[x 0.055 colw 0.028],'String',sprintf('z=%d',round(mm(3))), ...
        'EdgeColor','none','HorizontalAlignment','center','FontSize',7,'Color',[.4 .4 .4]);
    annotation('textbox',[x 0.012 colw 0.04], ...
        'String',sprintf('thr %.2f | %d vox', thrV(j), nSurv(j)), ...
        'EdgeColor','none','HorizontalAlignment','center','FontSize',7,'Color',[.3 .3 .3]);
end

nFWE = 0;
if isfield(R,'dCrit') && ~isnan(R.dCrit), nFWE = sum(sum(abs(R.diff) > R.dCrit)); end
annotation('textbox',[0 0.90 1 0.045], 'String', sprintf( ...
    ['Voxels distinguishing each intervention class from all other arms   ' ...
     '|  %s  |  shared scale %+.2f to %+.2f  |  blue = more analgesia  ' ...
     '|  FWE survivors across all classes: %d'], how, -Mall, Mall, nFWE), ...
    'EdgeColor','none','HorizontalAlignment','center','FontSize',9,'Interpreter','none');

save_fig(cfg.Out, 'Vector', false, 'Resolution', cfg.Res);

auto = true(K,1);
if ~isempty(cfg.Coords)
    nr = min(K, size(cfg.Coords,1));
    auto(1:nr) = any(isnan(cfg.Coords(1:nr,:)), 2);
end
save_stats(table(string(want(:)), mmC(:,1), mmC(:,2), mmC(:,3), auto, thrV, nSurv, ...
    'VariableNames',{'class','x_mm','y_mm','z_mm','autoPicked','threshold','nVox'}), ...
    'outputs/class_slice_grid.csv');
end
