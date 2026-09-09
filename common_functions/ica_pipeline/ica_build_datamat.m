function ica_build_datamat(basis, varargin)
% ICA_BUILD_DATAMAT  Spatial ICA on contrast maps -> a datamat with IC columns.
%
%   ica_build_datamat('roi')     % 518-ROI averages  (contrastCells)
%   ica_build_datamat('voxel')   % ~330k voxels      (data_cell2, needs CanlabCore)
%
% Runs FastICA (spatial ICA: rows=subjects=mixtures, cols=features=samples), so
% the sources are independent spatial maps and the mixing matrix A holds the
% per-subject loadings. Components are ordered by reconstruction energy
% (||loadings|| x ||map||, descending), sign-fixed (largest-|value| = positive),
% and the z-scored loadings are attached to the datamat as IC1..ICK (the old
% C1..C4 coords are dropped). Row alignment to the datamat is asserted.
%
% Name-value options:
%   'K'              number of components (default 15)
%   'contrast_cells' path to contrast_cells.mat (default 'data/contrast_cells.mat')
%   'datamat'        base datamat to inherit non-C columns from (default 'datamat.mat')
%   'out'            output .mat path (default per basis, into data/<name>/)
%   'seed'           RNG seed (default 7)

p = inputParser;
addParameter(p,'K',15); addParameter(p,'contrast_cells','data/contrast_cells.mat');
addParameter(p,'datamat','datamat.mat'); addParameter(p,'out',''); addParameter(p,'seed',7);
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
for k=1:K                                            % sign convention
    [~,mi] = max(abs(icasig(k,:))); s = sign(icasig(k,mi)); if s==0, s=1; end
    icasig(k,:) = icasig(k,:)*s; A(:,k) = A(:,k)*s;
end
ica_A = A; ica_maps = icasig; ICz = zscore(A);

% ---- assemble & save ----
drop = intersect({'C1','C2','C3','C4','C5'}, T.Properties.VariableNames);
tbl2 = T(:, setdiff(T.Properties.VariableNames, drop, 'stable'));
for k=1:K, tbl2.(sprintf('IC%d',k)) = ICz(:,k); end
cl_mat = D.cl_mat;
out = cfg.out;
if isempty(out)
    if isvox, out = 'data/datamat_ica_voxel/datamat_ica_voxel.mat'; else, out = 'data/datamat_ica/datamat.mat'; end
end
od = fileparts(out); if ~isempty(od) && ~exist(od,'dir'), mkdir(od); end
if isvox, save(out,'tbl2','cl_mat','ica_A','ica_maps','volInfo','-v7.3');
else,     save(out,'tbl2','cl_mat','ica_A','ica_maps','-v7.3'); end
fprintf('[%s] saved %s  (dropped %s)\n', basis, out, strjoin(drop,','));

% ---- sanity print ----
NPSz=zscore(T.NPS); SIz=zscore(T.SIIPS); pz=zscore(T.pain);
for k=1:K
    fprintf('  IC%-2d energy=%4.1f%%  rNPS=%+.2f rSIIPS=%+.2f rPain=%+.2f\n', ...
        k, 100*E(k)/sum(E), corr(ICz(:,k),NPSz), corr(ICz(:,k),SIz), corr(ICz(:,k),pz));
end
end
