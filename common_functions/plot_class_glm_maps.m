function files = plot_class_glm_maps(R, volInfo, varargin)
% PLOT_CLASS_GLM_MAPS  Montage per intervention class from run_class_glm.
%
%   plot_class_glm_maps(R, volInfo)
%   plot_class_glm_maps(R, volInfo, 'Threshold', 'fwe')
%   plot_class_glm_maps(R, volInfo, 'Threshold', 0.5, 'Classes', {'Remifentanil'})
%
% One compact2 montage per class (class vs all other arms), plus the omnibus F
% rendered by plot_blob_slices -- a fixed compact2 spread mostly misses the 42
% F voxels, which sit inside z = -6..+6. Each written as .pdf/.fig/.png.
%
% MAPS THE MEAN DIFFERENCE, NOT t. With 3-arm classes the within-class SD can
% collapse 10-100x below typical by chance and |t| explodes with it -- the
% permutation null max-|t| has median 14.7, so an FWE-controlling |t| threshold
% sits above 20 and its "survivors" are variance accidents, not effects (three
% arms landing within 0.003 of each other). The mean difference has no such
% failure mode and is in interpretable contrast units. Pass 'Stat','t' to see
% the t map anyway; it warns.
%
% THESE ARE QUALITATIVE MAPS unless the title says otherwise. Every panel states
% the threshold, the voxels shown, AND how many survive the permutation FWE
% level, so an exploratory threshold cannot be mistaken for a result. On this
% dataset NO class survives FWE on the difference (max 2.09 vs threshold 2.24),
% so the default threshold is an explicitly-labelled top-percentile one.
%
% Sign: the contrast is analgesia-signed (low minus high pain), and the arm-mean
% insula value correlates +0.88 with arm-mean NPS, so NEGATIVE = less pain
% response = more analgesia.
%
% Options
%   'Stat'       'diff' (default) or 't' (discouraged -- see above)
%   'Threshold'  'top'  (default) top 'TopPct' of |stat| in that map, exploratory
%                'fwe'  permutation threshold from run_class_glm
%                numeric  a fixed |stat|
%   'TopPct'     percent kept by 'top' (default 1)
%   'Classes'    subset of class names to draw (default all)
%   'OutDir'     default 'outputs'
%   'Prefix'     filename stem (default 'fig_class_glm')
%   'Alpha'      blob opacity over the underlay (default 0.85)
%   'Res'        raster resolution (default 200)
%   'Verbose'    default true
%
% Returns the list of files written.
%
% See also RUN_CLASS_GLM, PLOT_COVERAGE_MAP, SAVE_FIG.

p = inputParser;
addParameter(p,'Stat','diff',@(x)any(strcmpi(x,{'diff','t'})));
addParameter(p,'Threshold','top',@(x)ischar(x)||isstring(x)||isnumeric(x));
addParameter(p,'TopPct',1,@(x)isnumeric(x)&&isscalar(x)&&x>0&&x<100);
addParameter(p,'Classes',{},@(x)iscellstr(x)||isstring(x)||isempty(x));
addParameter(p,'OutDir','outputs',@(x)ischar(x)||isstring(x));
addParameter(p,'Prefix','fig_class_glm',@(x)ischar(x)||isstring(x));
addParameter(p,'Alpha',0.85,@(x)isnumeric(x)&&isscalar(x)&&x>0&&x<=1);
addParameter(p,'Res',200,@(x)isnumeric(x)&&isscalar(x));
addParameter(p,'Verbose',true,@islogical);
parse(p,varargin{:});
vb = p.Results.Verbose;

ica_add_toolboxes();
tmpl = image_vector('image_names','fmriprep20_template.nii');

want = cellstr(p.Results.Classes);
if isscalar(want) && isempty(want{1}), want = {}; end
if isempty(want), want = R.classNames; end
missing = setdiff(want, R.classNames);
assert(isempty(missing), 'plot_class_glm_maps: unknown class(es): %s', ...
    strjoin(missing, ', '));

stat = lower(char(p.Results.Stat));
if strcmp(stat,'t')
    warning('plot_class_glm_maps:tStat', ...
        ['mapping t: with 3-arm classes |t| is driven by within-class variance ' ...
         'collapse rather than effect size (null max-|t| median %.1f). ' ...
         'Prefer the default ''diff''.'], median(R.nullMax));
end
S = R.(stat);
crit = R.dCrit; unitStr = 'contrast units';
if strcmp(stat,'t'), crit = R.tCrit; unitStr = 't'; end

files = {};
for w = 1:numel(want)
    c  = find(strcmp(R.classNames, want{w}), 1);
    sc = S(:,c);
    [thr, how] = resolve_threshold(p.Results.Threshold, sc, crit, p.Results.TopPct);
    nSurv = sum(abs(sc) > thr);
    nFWE  = 0; if ~isnan(crit), nFWE = sum(abs(sc) > crit); end

    ttl = sprintf(['%s vs other arms  (%d vs %d arms)   |%s| > %.3f %s (%s)   ' ...
        '%d vox shown   FWE survivors: %d'], ...
        R.classNames{c}, R.nArmPerClass(c), sum(R.nArmPerClass)-R.nArmPerClass(c), ...
        stat, thr, unitStr, how, nSurv, nFWE);
    out = fullfile(char(p.Results.OutDir), sprintf('%s_%s.png', ...
        char(p.Results.Prefix), matlab.lang.makeValidName(R.classNames{c})));
    files = [files, draw_one(sc, thr, volInfo, tmpl, ttl, out, p.Results)]; %#ok<AGROW>
    if vb
        fprintf('  %-14s |%s| > %.3f : %6d vox shown, %d survive FWE\n', ...
            R.classNames{c}, stat, thr, nSurv, nFWE);
    end
end

% ---- omnibus F ----
if any(isfinite(R.F))
    Fv = R.F; Fv(~isfinite(Fv)) = 0;
    if ~isnan(R.fCrit), thrF = R.fCrit; how = 'permutation FWE';
    else,               thrF = prctile(Fv(Fv>0), 99.9); how = 'top 0.1%'; end
    ttl = sprintf('Omnibus F across %d classes (arm level)   F > %.2f (%s)   %d voxels', ...
        numel(R.classNames), thrF, how, sum(Fv > thrF));
    out = fullfile(char(p.Results.OutDir), ...
        sprintf('%s_omnibusF.png', char(p.Results.Prefix)));
    % Not compact2 for this one. The F result is 42 voxels confined to z = -6..+6,
    % so a fixed anatomical spread mostly misses them; plot_blob_slices draws the
    % slices that actually contain them (7 axial slices hold 100% here).
    files = [files, plot_blob_slices(Fv, volInfo, thrF, 'Plane','axial', ...
        'Title', ttl, 'Out', out, 'Res', p.Results.Res, ...
        'Alpha', p.Results.Alpha, 'OneSided', true)];
    if vb, fprintf('  omnibus F      F > %.2f : %6d vox\n', thrF, sum(Fv > thrF)); end
end
end

% =========================================================================
function [thr, how] = resolve_threshold(spec, sc, crit, topPct)
if isnumeric(spec)
    thr = abs(spec); how = 'fixed'; return
end
switch lower(char(spec))
    case 'fwe'
        assert(~isnan(crit), ...
            ['plot_class_glm_maps: Threshold ''fwe'' needs the permutation ' ...
             'threshold -- run_class_glm was called with NPerm = 0']);
        thr = crit; how = 'permutation FWE';
    case 'top'
        a = abs(sc(isfinite(sc)));
        if isempty(a), thr = Inf; else, thr = prctile(a, 100 - topPct); end
        how = sprintf('EXPLORATORY top %g%%', topPct);
    otherwise
        error('plot_class_glm_maps: Threshold must be ''fwe'', ''top'' or a number');
end
end

function f = draw_one(vals, thr, volInfo, tmpl, ttl, out, opt, oneSided)
if nargin < 8, oneSided = false; end
d = vals; d(~isfinite(d)) = 0;
d(abs(d) < thr) = 0;                      % below threshold -> not rendered
obj = resample_space(fmri_data(image_vector('volInfo', volInfo, 'dat', d)), tmpl);

if ~any(obj.dat(:) ~= 0)
    % An all-zero map makes montage error or render a bare underlay with a
    % meaningless colorbar; draw the underlay and say so instead.
    montage(tmpl, 'compact2', 'noverbose');
    sgtitle([ttl '   -- NOTHING SURVIVES'], 'FontSize', 12, 'FontWeight','bold');
else
    dd = obj.dat(obj.dat ~= 0);
    lo = min(dd, [], 'omitnan'); hi = max(dd, [], 'omitnan');
    if oneSided || lo >= 0
        cr = [max(thr, lo), hi];
    elseif hi <= 0
        cr = [lo, -thr];
    else
        cr = [lo, -thr, thr, hi];
    end
    args = {'compact2','noverbose','cmaprange',cr};
    if opt.Alpha < 1, args = [args, {'trans','transvalue',opt.Alpha}]; end
    montage(obj, args{:});
    sgtitle(ttl, 'FontSize', 12, 'FontWeight','bold');
end
f = save_fig(out, 'Vector', false, 'Resolution', opt.Res);
close(gcf);
end
