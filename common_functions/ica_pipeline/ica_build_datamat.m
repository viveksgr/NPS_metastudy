function ica_build_datamat(basis, varargin)
% ICA_BUILD_DATAMAT  Spatial ICA on contrast maps -> a datamat with IC columns.
%
%   ica_build_datamat('roi')     % 518-ROI averages  (contrastCells)
%   ica_build_datamat('voxel')   % ~330k voxels      (data_cell2, needs CanlabCore)
%
% Runs FastICA (spatial ICA: rows=subjects=mixtures, cols=features=samples), so
% the sources are independent spatial maps and the mixing matrix A holds the
% per-subject loadings. Components are ordered by reconstruction energy
% (||loadings|| x ||map||, descending), sign-fixed (see 'SignBy'), and the
% z-scored loadings are attached to the datamat as IC1..ICK (the old C1..C4
% coords are dropped). Row alignment to the datamat is asserted.
%
% SIGN CONVENTION
%   ICA determines each component only up to sign, so the convention is what
%   makes a positive loading mean anything. Every input contrast is signed
%   low-pain-minus-high-pain, so the grand-mean contrast map is the analgesia
%   direction, and 'SignBy','contrast' (the default) flips each component to
%   project positively onto it: positive IC = analgesia-aligned, on the same
%   polarity as the contrast image template. The saved ic_align gives each
%   component's post-flip correlation with that map; components below |r| = 0.05
%   are flagged, because their sign is then set by noise rather than by analgesia.
%   'SignBy','peak' restores the old rule (largest |value| positive), which is
%   arbitrary with respect to analgesia.
%
% Name-value options:
%   'K'              number of components (default 15)
%   'contrast_cells' path to contrast_cells.mat (default 'data/contrast_cells.mat')
%   'datamat'        base datamat to inherit non-C columns from (default 'datamat.mat')
%   'out'            output .mat path (default per basis, into data/<name>/)
%   'seed'           RNG seed (default 7)
%   'SignBy'         'contrast' (default) orients each IC to the grand-mean
%                    contrast so positive = analgesia; 'peak' = legacy rule

p = inputParser;
addParameter(p,'K',15); addParameter(p,'contrast_cells',nps_path('data/contrast_cells.mat'));
addParameter(p,'datamat','datamat.mat'); addParameter(p,'out',''); addParameter(p,'seed',7);
addParameter(p,'SignBy','contrast');   % 'contrast' (analgesia-oriented) | 'peak' (legacy)
parse(p,varargin{:}); cfg = p.Results;
ica_add_toolboxes(); rng(cfg.seed);
GRP = {'Cognitive','Conditioning','Control','Mindfulness','Placebo','Placebo_C','Remifentanil','Social'};
K = cfg.K; isvox = strcmpi(basis,'voxel');

% ---- features X (subjects x features) + per-row group labels ----
if isvox
    S = load(cfg.contrast_cells,'data_cell2','Group_labels'); GL = S.Group_labels; d2 = S.data_cell2; clear S
    ni = cellfun(@(o) size(o.dat,2), d2(:)); nvox = size(d2{1}.dat,1); N = sum(ni);
    volInfo = d2{1}.volInfo;
    X = zeros(N,nvox); c=0; for i=1:numel(d2), k=ni(i); X(c+1:c+k,:)=d2{i}.dat'; c=c+k; end
    clear d2
else
    S = load(cfg.contrast_cells,'contrastCells','Group_labels'); GL = S.Group_labels; CC = S.contrastCells;
    ni = cellfun(@(x) size(x,1), CC(:)); N = sum(ni); X = cat(1, CC{:});
end
grp_cc = strrep(GL(repelem((1:numel(GL))', ni)), '+','_');

% Grand-mean contrast map. Every input contrast is signed low-pain-minus-high-
% pain, so this vector IS the analgesia direction in feature space, and it is
% what 'SignBy','contrast' orients each component against.
mref = mean(X, 1);

% ---- align to datamat (assert, never build on a mismatch) ----
D = load(cfg.datamat); T = D.tbl2;
assert(height(T)==N, 'ROW MISMATCH datamat=%d vs X=%d', height(T), N);
Dm = T{:,GRP}; [~,gi] = max(Dm,[],2); grp_dm = GRP(gi)';
nmis = sum(~strcmp(grp_cc, grp_dm));
fprintf('[%s] alignment: %d / %d rows mismatch\n', basis, nmis, N);
assert(nmis==0, 'ALIGNMENT FAILED - not building');

% ---- spatial ICA ----
[icasig, A, W] = fastica(X, 'numOfIC',K,'firstEig',1,'lastEig',K,'approach','symm', ...
    'g','tanh','verbose','off','maxNumIterations',1000,'stabilization','on');  %#ok<ASGLU>
assert(size(A,2)==K, 'ICA returned %d comps (wanted %d)', size(A,2), K);
if ~isvox, clear X; end

E = (vecnorm(A,2,1)').*vecnorm(icasig,2,2);          % order by energy
[~,ord] = sort(E,'descend'); A=A(:,ord); icasig=icasig(ord,:); E=E(ord);
% ---- sign convention ----
% ICA fixes each component only up to sign, so the convention decides what a
% positive loading MEANS. 'contrast' (default) orients every map to the
% grand-mean contrast, i.e. positive = the analgesia (low-minus-high pain)
% direction of the contrast template, so IC signs are comparable with each other
% and with the signature/behavioural axes. 'peak' is the previous rule (largest
% |value| positive), which is arbitrary with respect to analgesia.
ic_align = nan(K,1);
for k=1:K
    ic_align(k) = corr(icasig(k,:)', mref(:));       % pre-flip alignment
    switch lower(cfg.SignBy)
        case 'contrast'
            s = sign(ic_align(k));
        case 'peak'
            [~,mi] = max(abs(icasig(k,:))); s = sign(icasig(k,mi));
        otherwise
            error('ica_build_datamat: unknown SignBy "%s" (use contrast or peak)', cfg.SignBy);
    end
    if s==0 || isnan(s), s = 1; end
    icasig(k,:) = icasig(k,:)*s; A(:,k) = A(:,k)*s;
    ic_align(k) = ic_align(k)*s;                     % post-flip, so >= 0 for 'contrast'
end
% A component nearly orthogonal to the contrast has no meaningful analgesia
% polarity -- its sign is decided by noise and will not reproduce across runs.
weak = find(abs(ic_align) < 0.05);
if strcmpi(cfg.SignBy,'contrast') && ~isempty(weak)
    warning('ica_build_datamat:weakAlignment', ...
        ['[%s] IC%s are nearly orthogonal to the contrast map (|r| < 0.05), so ' ...
         'their sign is arbitrary despite SignBy=contrast. Do not read their ' ...
         'polarity as analgesia direction.'], basis, ...
        strjoin(compose('%d', weak(:)')', ','));
end
ica_A = A; ica_maps = icasig; ICz = zscore(A);

% ---- assemble & save ----
drop = intersect({'C1','C2','C3','C4','C5'}, T.Properties.VariableNames);
tbl2 = T(:, setdiff(T.Properties.VariableNames, drop, 'stable'));
for k=1:K, tbl2.(sprintf('IC%d',k)) = ICz(:,k); end
cl_mat = D.cl_mat;
out = cfg.out;
if isempty(out)
    if isvox, out = nps_path('data/datamat_ica_voxel/datamat_ica_voxel.mat'); else, out = nps_path('data/datamat_ica/datamat.mat'); end
end
od = fileparts(out); if ~isempty(od) && ~exist(od,'dir'), mkdir(od); end
% Write to a temp file, then move it into place. Overwriting an existing -v7.3
% file in situ has failed here with "Unable to write file ...: Invalid argument"
% -- an HDF5 write into a file another process still holds a handle on (a
% crashed MATLAB, an open interactive session). Writing fresh then renaming
% avoids that, and means a failed save can never leave a half-written datamat
% that the next step would happily load.
tmpOut = [out '.tmp'];
if exist(tmpOut,'file'), delete(tmpOut); end
if isvox, save(tmpOut,'tbl2','cl_mat','ica_A','ica_maps','ic_align','volInfo','-v7.3');
else,     save(tmpOut,'tbl2','cl_mat','ica_A','ica_maps','ic_align','-v7.3'); end
[okMv, msgMv] = movefile(tmpOut, out, 'f');
assert(okMv, ['ica_build_datamat: wrote %s but could not move it onto %s (%s). ' ...
    'Something is holding the target open -- close other MATLAB sessions.'], ...
    tmpOut, out, msgMv);
fprintf('[%s] saved %s  (dropped %s)\n', basis, out, strjoin(drop,','));

% ---- sanity print ----
NPSz=zscore(T.NPS); SIz=zscore(T.SIIPS); pz=zscore_omitnan(-analgesia_from_table(T));   % pain-oriented; NaN-safe (see zscore_omitnan)
for k=1:K
    fprintf('  IC%-2d energy=%4.1f%%  rContrast=%+.2f  rNPS=%+.2f rSIIPS=%+.2f rPain=%+.2f\n', ...
        k, 100*E(k)/sum(E), ic_align(k), ...
        corr(ICz(:,k),NPSz), corr(ICz(:,k),SIz), corr(ICz(:,k),pz,'rows','complete'));
end
end
