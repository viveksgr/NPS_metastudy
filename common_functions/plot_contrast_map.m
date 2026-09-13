% Plot the contrast image (tiv_rs) from data/contrast_map.mat as a compact2
% montage, matching the IC-map style. Thresholds ts = [pos neg].
setup;
ica_add_toolboxes();

D = load(nps_path('data/contrast_map.mat'));      % tiv_rs (image_vector), ts = [pos neg]
obj = D.tiv_rs; ts = double(D.ts);
pos = ts(1); neg = ts(2);

% two-sided threshold: keep dat >= +pos or dat <= -neg, zero the rest
d = obj.dat;
d(d < pos & d > -neg) = 0;
obj.dat = d;
fprintf('surviving voxels: %d pos, %d neg (of %d)\n', sum(d>=pos), sum(d<=-neg), numel(d));

o2 = montage(obj,'compact2','noverbose');
delete(findobj(gcf,'Type','colorbar'));
try, for i=1:numel(o2.activation_maps), delete(o2.activation_maps{i}.legendhandle); end, catch, end
sgtitle(sprintf('contrast map      thr  +%.2f / -%.2f', pos, neg), 'FontSize',15,'FontWeight','bold');

exportgraphics(gcf,nps_path('outputs/fig_contrast_map.png'),'Resolution',130);
fprintf('wrote outputs/fig_contrast_map.png\n');
disp('DONE_CMAP');
