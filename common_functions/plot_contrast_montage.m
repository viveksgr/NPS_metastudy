function o2 = plot_contrast_montage(mapInput, varargin)
% PLOT_CONTRAST_MONTAGE  Render a contrast/statistic image as a CANlab 'compact2'
% montage (midline sagittal + one row of axials), matching the ICA-map style:
% colorbar/legends stripped, two-sided thresholded, titled with the thresholds.
%
%   plot_contrast_montage('data/contrast_map.mat')          % loads tiv_rs + ts
%   plot_contrast_montage(obj, 'ts',[2.63 2.36])            % pass an image_vector
%   plot_contrast_montage('data/contrast_map.mat','out','outputs/mymap.png')
%
% mapInput:
%   char/string  - path to a .mat holding a CANlab image_vector (auto-detected,
%                  or named via 'var') and, optionally, thresholds in 'ts'.
%   object       - a CANlab image_vector / fmri_data / statistic_image.
%
% Thresholds ts = [pos neg] (neg as a positive magnitude): voxels are kept where
% dat >= +pos or dat <= -neg; everything in between is zeroed.
%
% Name-value options:
%   'ts'        [pos neg] thresholds. Required if the object/mat has no ts.
%   'var'       variable name of the image in the .mat (default: auto-detect).
%   'title'     sgtitle text (default: 'contrast map   thr +pos / -neg').
%   'out'       output PNG path (default 'outputs/fig_contrast_map.png').
%   'resample'  resample to fmriprep20_template before montage (default false;
%               use if the map's grid is misaligned with the underlay).
%   'res'       exportgraphics resolution (default 130).
%
% Returns the montage handle o2.

p = inputParser;
addParameter(p,'ts',[]); addParameter(p,'var','');
addParameter(p,'title',''); addParameter(p,'out',nps_path('outputs/fig_contrast_map.png'));
addParameter(p,'resample',false); addParameter(p,'res',130);
parse(p,varargin{:}); cfg = p.Results;

ica_add_toolboxes();                     % CanlabCore + SPM needed to load/render

ts = cfg.ts;
if ischar(mapInput) || isstring(mapInput)
    S = load(char(mapInput));
    if isempty(ts) && isfield(S,'ts'), ts = double(S.ts); end
    if ~isempty(cfg.var)
        obj = S.(cfg.var);
    else                                 % auto-detect the image_vector field
        fn = fieldnames(S); hit = '';
        for i=1:numel(fn)
            if isa(S.(fn{i}),'image_vector'), hit = fn{i}; break; end
        end
        assert(~isempty(hit),'No image_vector found in %s; pass ''var''.',char(mapInput));
        obj = S.(hit);
    end
else
    obj = mapInput;
end
assert(isa(obj,'image_vector'),'Map must be a CANlab image_vector (got %s).',class(obj));
assert(~isempty(ts) && numel(ts)==2,'Provide thresholds ts = [pos neg].');
ts = double(ts); pos = ts(1); neg = ts(2);

% two-sided threshold: keep dat >= +pos or dat <= -neg, zero the rest
d = obj.dat; d(d < pos & d > -neg) = 0; obj.dat = d;
fprintf('surviving voxels: %d pos, %d neg (of %d)\n', sum(d>=pos), sum(d<=-neg), numel(d));

if cfg.resample
    tmpl = image_vector('image_names','fmriprep20_template.nii');
    obj = resample_space(obj, tmpl);
end

% force the split color range to run from threshold -> data extreme, so the
% colorbar spans [min .. -neg] and [+pos .. max] rather than robust percentiles
dd = obj.dat;
negmin = min(dd(dd<0)); if isempty(negmin), negmin=-neg; end
posmax = max(dd(dd>0)); if isempty(posmax), posmax=pos; end
cr = [negmin, -neg, pos, posmax];

o2 = montage(obj,'compact2','noverbose','cmaprange',cr);
delete(findobj(gcf,'Type','colorbar'));                 % strip CANlab's default legends
try, for i=1:numel(o2.activation_maps), delete(o2.activation_maps{i}.legendhandle); end, catch, end
a = o2.activation_maps{1};                              % split-colorbar params (pos row, neg row)
add_split_colorbar(a.cmaprange, a.mincolor, a.maxcolor);
ttl = cfg.title; if isempty(ttl), ttl = sprintf('contrast map      thr  +%.2f / -%.2f', pos, neg); end
sgtitle(ttl,'FontSize',15,'FontWeight','bold');

od = fileparts(cfg.out); if ~isempty(od) && ~exist(od,'dir'), mkdir(od); end
exportgraphics(gcf, cfg.out, 'Resolution', cfg.res);
fprintf('wrote %s\n', cfg.out);
end

function add_split_colorbar(cr, mincolor, maxcolor)
% Two horizontal strips reflecting CANlab's split colormap: negative (blue->cyan)
% over t in [cr(1) cr(2)], positive (pink->yellow) over t in [cr(3) cr(4)].
% mincolor/maxcolor rows: 1 = positive endpoints, 2 = negative endpoints.
    nc = 128;
    ramp = @(c0,c1) reshape([linspace(c0(1),c1(1),nc); linspace(c0(2),c1(2),nc); linspace(c0(3),c1(3),nc)]',1,nc,3);
    negRGB = ramp(mincolor(2,:), maxcolor(2,:));        % cr(1) -> cr(2)
    posRGB = ramp(mincolor(1,:), maxcolor(1,:));        % cr(3) -> cr(4)
    axN = axes('Position',[0.365 0.26 0.11 0.024]); image(negRGB);
    set(axN,'YTick',[],'XTick',[1 nc],'XTickLabel',{sprintf('%.1f',cr(1)),sprintf('%.1f',cr(2))}, ...
        'FontSize',9,'TickLength',[0 0]); box(axN,'on');
    axP = axes('Position',[0.525 0.26 0.11 0.024]); image(posRGB);
    set(axP,'YTick',[],'XTick',[1 nc],'XTickLabel',{sprintf('%.1f',cr(3)),sprintf('%.1f',cr(4))}, ...
        'FontSize',9,'TickLength',[0 0]); box(axP,'on');
    annotation('textbox',[0.365 0.288 0.27 0.03],'String','t value','EdgeColor','none', ...
        'HorizontalAlignment','center','FontWeight','bold','FontSize',10);
end
