function ica_slice_grid(datamat_path, varargin)
% ICA_SLICE_GRID  Compact publication figure: one representative sagittal (top
% row) + axial (bottom row) slice per IC, laid out as a 2 x K grid with a single
% shared z-scale colorbar. Slices default to each IC's peak-|z| voxel.
%
%   ica_slice_grid('data/datamat_ica/datamat.mat')                 % drops IC10
%   ica_slice_grid('data/datamat_ica/datamat.mat','coords',C)      % C = Kx3 mm
%
% Name-value options:
%   'drop'     ICs to exclude (default {'IC10'})
%   'names'    per-IC labels indexed by IC number (default pathway names)
%   'zthr'     |z| display threshold on the per-IC z-scored map (default 2)
%   'coords'   Kx3 mm coordinates (one row per KEPT IC) to override the auto
%              peak-|z| slice pick; use NaN in a row to auto-pick that IC
%   'atlas'    atlas name (default 'canlab2024_coarse_fmriprep20_2mm')
%   'Coverage' voxel coverage cut-off for the ROI basis (default 95; 0 = off)
%   'MinFrac'  ROI survival floor (default 0.5)
%   'cachedir' atlas cache dir (default 'outputs/ica_cache')
%   'out'      output stem (default 'outputs/fig_ica_slice_grid'); save_fig
%              writes .png/.fig/.pdf, plus outputs/ica_slice_grid.csv listing the
%              slice actually drawn for each IC
%   'res'      raster resolution (default 180). These are brain slice images, so
%              the PDF embeds them at this dpi rather than going true-vector.

p = inputParser;
addParameter(p,'drop',{'IC10'});
addParameter(p,'names',{'pag-br','l-br','nps','thal','sup par','visual','pdmn','pon_br','vmpfc-amg'});
addParameter(p,'zthr',2); addParameter(p,'coords',[]);
addParameter(p,'atlas','canlab2024_coarse_fmriprep20_2mm');
addParameter(p,'Coverage',95); addParameter(p,'MinFrac',0.5);
addParameter(p,'cachedir',nps_path('outputs/ica_cache'));
addParameter(p,'out',nps_path('outputs/fig_ica_slice_grid.png')); addParameter(p,'res',180);
parse(p,varargin{:}); cfg = p.Results; zthr = cfg.zthr;

ica_add_toolboxes();

% atlas (cached) + IC maps
atlas = nps_analysis_atlas('Coverage',cfg.Coverage,'MinFrac',cfg.MinFrac, ...
    'AtlasName',cfg.atlas,'CacheDir',cfg.cachedir);
M = load(datamat_path,'ica_maps'); maps = M.ica_maps; Kall = size(maps,1);
assert(size(maps,2)==atlas.num_regions, ...
    ['ica_slice_grid: maps have %d ROIs but the atlas has %d -- different ' ...
     'coverage rules (see nps_analysis_atlas).'], size(maps,2), atlas.num_regions);

% which ICs to keep
drop = cfg.drop; if ~iscell(drop)&&~isnumeric(drop), drop={drop}; end
if isnumeric(drop), dropn=drop(:)'; else, dropn=cellfun(@(s)sscanf(s,'IC%d'),drop); end
keep = setdiff(1:Kall, dropn); K = numel(keep);

% build per-IC z-map objects, pick slices, track shared max
objs = cell(K,1); mmC = nan(K,3);
for j=1:K
    k=keep(j); rv=maps(k,:)'; z=zscore(rv); z(abs(z)<zthr)=0;
    o=roi_vector_to_image_vector(atlas,z); objs{j}=o;
    if ~isempty(cfg.coords) && j<=size(cfg.coords,1) && all(~isnan(cfg.coords(j,:)))
        mmC(j,:)=cfg.coords(j,:);
    else
        d=double(o.dat); [~,mi]=max(abs(d)); vox=o.volInfo.xyzlist(mi,:);
        mm=(o.volInfo.mat*[vox 1]')'; mmC(j,:)=mm(1:3);
    end
end
scol={[0 0 1] [0 1 1] [1 .5 0] [1 1 0]};   % blue-cyan (neg) / orange-yellow (pos)

% layout: no colorbar (ICs are arbitrary units); each IC scaled to its own range
figure('Position',[20 20 190*K 480],'Color','w');
gap=0.004; lm=0.006; colw=(1-2*lm-(K-1)*gap)/K;
ySag=0.52; yAx=0.055; hRow=0.42;
for j=1:K
    x=lm+(j-1)*(colw+gap); o=objs{j}; mm=mmC(j,:); r=region(o);
    Mk=max(abs(double(o.dat))); crk=[-Mk -zthr zthr Mk];   % per-IC (AU)
    axS=axes('Position',[x ySag colw hRow]);
    d1=fmridisplay; d1=montage(d1,'sagittal','wh_slice',mm,'onerow','existing_axes',axS,'nofigure','noverbose');
    if ~isempty(r), addblobs(d1,r,'splitcolor',scol,'cmaprange',crk,'noverbose'); end
    axA=axes('Position',[x yAx colw hRow]);
    d2=fmridisplay; d2=montage(d2,'axial','wh_slice',mm,'onerow','existing_axes',axA,'nofigure','noverbose');
    if ~isempty(r), addblobs(d2,r,'splitcolor',scol,'cmaprange',crk,'noverbose'); end
    nm = num2str(keep(j)); if keep(j)<=numel(cfg.names)&&~isempty(cfg.names{keep(j)}), nm=cfg.names{keep(j)}; end
    annotation('textbox',[x 0.95 colw 0.05],'String',sprintf('IC%d  %s',keep(j),nm), ...
        'EdgeColor','none','HorizontalAlignment','center','FontWeight','bold','FontSize',10,'Interpreter','none');
    annotation('textbox',[x 0.485 colw 0.03],'String',sprintf('x=%d',round(mm(1))), ...
        'EdgeColor','none','HorizontalAlignment','center','FontSize',7,'Color',[.4 .4 .4]);
    annotation('textbox',[x 0.018 colw 0.03],'String',sprintf('z=%d',round(mm(3))), ...
        'EdgeColor','none','HorizontalAlignment','center','FontSize',7,'Color',[.4 .4 .4]);
end

% Slice images, not line art: a "vector" PDF of these is a huge file of
% rectangles, so rasterize inside the PDF at cfg.res instead.
save_fig(cfg.out, 'Vector',false, 'Resolution',cfg.res);

nmv = arrayfun(@(k) tern(k<=numel(cfg.names)&&~isempty(cfg.names{k}), ...
    @()cfg.names{k}, @()sprintf('IC%d',k)), keep(:), 'UniformOutput',false);
auto = true(K,1);
if ~isempty(cfg.coords)
    nr = min(K,size(cfg.coords,1));
    auto(1:nr) = any(isnan(cfg.coords(1:nr,:)),2);
end
save_stats(table(keep(:), string(nmv(:)), mmC(:,1), mmC(:,2), mmC(:,3), auto, ...
    repmat(zthr,K,1), ...
    'VariableNames',{'IC','Label','x_mm','y_mm','z_mm','autoPicked','zthr'}), ...
    'outputs/ica_slice_grid.csv');
end

function y=tern(c,f,g), if c, y=f(); else, y=g(); end, end
