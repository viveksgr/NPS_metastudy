function [o2, figCurve] = plot_coverage_map(COV, varargin)
% PLOT_COVERAGE_MAP  Montage of "% of studies imaging this voxel", + a coverage curve.
%
%   plot_coverage_map(COV)                       % COV from build_coverage_map
%   plot_coverage_map(COV, 'Out','outputs/fig_coverage_map.png')
%   plot_coverage_map(COV, 'InBrain', false)     % whole grid, skull and all
%
% Two figures:
%   1. a compact2 montage of COV.pct, sequential blue->yellow
%   2. a coverage curve: for each threshold x, how much of the brain is imaged
%      by at least x% of studies
%
% MASKED TO THE BRAIN BY DEFAULT, AND THAT IS NOT COSMETIC. The reference grid
% includes skull, neck and air, where coverage is genuinely low. Rendered over
% the whole grid the map is a solid saturated blob: 54% of the grid sits at
% exactly 100% and the sub-90% voxels are 98.5% non-brain, so the colour scale
% is spent entirely on tissue nobody scanned on purpose. Masked to GM the real
% range is ~73-100% and the dropout structure (temporal pole, OFC, frontal pole,
% vertex) is visible.
%
% The scale likewise defaults to the data's own in-brain range rather than
% [0 100], for the same reason -- at [0 100] every brain voxel is the top colour.
%
% One-sided quantity, so this keeps a plain sequential colorbar rather than the
% split posneg one used for t maps, which would imply a sign.
%
% Options
%   'Out'       stem for the montage (default 'outputs/fig_coverage_map.png').
%               The curve goes to the same stem with '_curve' appended.
%   'InBrain'   restrict to COV.gmIdx (default true)
%   'Range'     [lo hi] colour range (default [floor(p1 in mask) 100])
%   'Alpha'     blob opacity over the anatomical underlay, 0-1 (default 0.55).
%               1 turns transparency off.
%   'Resample'  resample to fmriprep20_template before rendering (default true)
%   'Curve'     draw the coverage curve (default true)
%   'Res'       raster resolution for the montage (default 200)
%   'Title'     montage title
%
% Both figures go through save_fig, so each lands as .pdf/.fig/.png. The montage
% is written with 'Vector',false: it is an image of tens of thousands of coloured
% voxels over an anatomical underlay, and a true vector PDF of that is enormous
% and no sharper. That also PRESERVES THE TRANSPARENCY -- save_fig's usual caveat
% is that a true vector PDF drops alpha, which would make this montage opaque.
%
% See also BUILD_COVERAGE_MAP, PLOT_CONTRAST_MONTAGE, SAVE_FIG.

p = inputParser;
addParameter(p,'Out',nps_path('outputs/fig_coverage_map.png'),@(x)ischar(x)||isstring(x));
addParameter(p,'InBrain',true,@islogical);
addParameter(p,'Range',[],@(x)isempty(x)||(isnumeric(x)&&numel(x)==2));
addParameter(p,'Alpha',0.55,@(x)isnumeric(x)&&isscalar(x)&&x>0&&x<=1);
addParameter(p,'Resample',true,@islogical);
addParameter(p,'Curve',true,@islogical);
addParameter(p,'Res',200,@(x)isnumeric(x)&&isscalar(x));
addParameter(p,'Title','',@(x)ischar(x)||isstring(x));
parse(p,varargin{:});

ica_add_toolboxes();
obj = COV.pct;
inMask = true(size(obj.dat));
if p.Results.InBrain && isfield(COV,'gmIdx') && ~isempty(COV.gmIdx)
    inMask = COV.gmIdx(:);
    obj.dat(~inMask) = 0;          % 0 is not rendered, so the underlay shows
end
vals = COV.pct.dat(inMask);

rng = p.Results.Range;
if isempty(rng), rng = [floor(prctile(vals,1)), 100]; end
if rng(2) <= rng(1), rng = [max(0, rng(2)-1), rng(2)]; end

if p.Results.Resample
    tmpl = image_vector('image_names','fmriprep20_template.nii');
    obj  = resample_space(obj, tmpl);
end

% 'trans' + 'transvalue' blends the blobs with the anatomical underlay. Without
% it the coverage map is opaque and, since it paints essentially every brain
% voxel, the montage reads as a flat coloured silhouette with no anatomy at all.
mont = {'compact2', 'noverbose', 'cmaprange', rng, ...
        'mincolor', [0.16 0.20 0.58], 'maxcolor', [0.99 0.94 0.38]};
if p.Results.Alpha < 1
    mont = [mont, {'trans', 'transvalue', p.Results.Alpha}];
end
o2 = montage(obj, mont{:});
unitp = COV.unit; if strcmp(unitp,'study'), unitp = 'studies'; else, unitp = 'arms'; end
ttl = char(p.Results.Title);
if isempty(ttl)
    ttl = sprintf('Coverage: %% of %d %s imaging each voxel   (scale %g-%g%%)', ...
        COV.nUnit, unitp, rng(1), rng(2));
end
sgtitle(ttl, 'FontSize', 15, 'FontWeight', 'bold');
save_fig(char(p.Results.Out), 'Vector', false, 'Resolution', p.Results.Res);

figCurve = [];
if p.Results.Curve
    pct = vals;
    x = 0:1:100;
    y = arrayfun(@(t) 100*mean(pct >= t-eps), x);
    figCurve = figure('Color','w','Position',[100 100 560 420]);
    ax = axes('Parent', figCurve); hold(ax,'on');
    area(ax, x, y, 'FaceColor',[0.35 0.55 0.78], 'FaceAlpha',0.35, 'EdgeColor','none');
    plot(ax, x, y, 'Color',[0.13 0.33 0.58], 'LineWidth',2);
    % y starts just below the curve's floor, not at 0: coverage sits at 100%
    % until ~80% of studies and everything interesting happens in the last fifth,
    % which a 0-100 y-axis flattens into a single line at the top.
    ylo = max(0, floor(min(y)) - 3);
    for t = [90 100]
        yt = 100*mean(pct >= t-eps);
        plot(ax, [t t], [ylo yt], ':', 'Color',[.45 .45 .45], 'LineWidth',1);
        plot(ax, t, yt, 'o', 'MarkerSize',5, 'MarkerFaceColor','w', ...
            'MarkerEdgeColor',[0.13 0.33 0.58], 'LineWidth',1.2);
        text(ax, t-1.5, yt-0.4, sprintf('%.0f%%', yt), 'FontSize',9, ...
            'HorizontalAlignment','right','VerticalAlignment','top');
    end
    xlabel(ax, sprintf('imaged by at least this %% of %s', unitp));
    if p.Results.InBrain, ylabel(ax, '% of brain voxels');
    else,                 ylabel(ax, '% of reference grid'); end
    title(ax, sprintf('Coverage curve (%d %s)', COV.nUnit, unitp));
    xlim(ax,[0 100]); ylim(ax,[0 100.6]); grid(ax,'on'); box(ax,'off');
    [d,b] = fileparts(char(p.Results.Out));
    save_fig(fullfile(d, [b '_curve']), 'Figure', figCurve);
end
end
