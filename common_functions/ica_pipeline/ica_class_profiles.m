function res = ica_class_profiles(datamat_path, varargin)
% ICA_CLASS_PROFILES  Image plot of IC x intervention class, starring the ICs
% that actually distinguish the classes.
%
%   ica_class_profiles('data/datamat_ica/datamat.mat')
%   ica_class_profiles(ROI_MAT,'names',IC_NAMES)
%
% One row per IC, one column per intervention class, colour = how high or low
% that IC runs in that class. Rows are in the same units for every IC (see
% 'metric'), so the whole image shares one scale and colours are comparable
% across rows as well as along them.
%
% THE STAR. A '*' next to an IC's label means that IC's loadings differ across
% the 8 classes -- one-way ANOVA at 'alpha'. Without it the image is only a
% picture: several components here have a striking-looking profile that is
% nothing but 43 arms' worth of noise arranged in 8 bins.
%
% CORRECTED OR NOT ('correct'). BH-FDR across the ICs is right when each IC is
% a hypothesis being tested; it is too strict when the star is a descriptive
% screen for systematic effects, which is what it is used for here -- no claim
% is being made that a PARTICULAR IC distinguishes interventions. On this
% dataset the difference is large (4 starred corrected vs 9 uncorrected), so
% the setting is explicit rather than assumed, and the title says which was
% used. Both p and q are always written to the tests CSV either way.
%
% THE TEST IS NOT A SELECTION RULE. With 43 arms in 8 unbalanced classes and
% df = (7,35) the power is modest, so failing it is not evidence of absence.
% Do not use it to drop components -- it would have discarded most of the ones
% that carry systematic intervention structure.
%
% THE TEST IS ON ARM MEANS, NOT SUBJECTS, AND THAT IS THE WHOLE POINT. Study is
% nearly confounded with intervention in this dataset, so subjects are not
% independent observations of a class: a class is a handful of arms, each one a
% single acquisition of tens to hundreds of people. An ANOVA over 1758 subjects
% would have df2 ~ 1750 and return tiny p-values for any class with a slightly
% unusual arm in it -- the same pseudo-replication that made a global-mean LME
% report p = 4e-7 against a true p ~ .15. Aggregating to the 43 arms first gives
% df = (7, 35) and cannot degenerate that way. Arms are unweighted: an arm is
% one acquisition regardless of how many subjects it scanned, which is the
% conservative meta-analytic unit.
%
% Arm identity is NOT in tbl2 -- its StudyLabel is the class (8 values) and its
% StudyID is paper-level (37) -- so the 43 arms are reconstructed from the ROI
% cache's cell sizes, and the class implied by those arms is asserted against
% tbl2's one-hot columns before anything is computed.
%
% Name-value options:
%   'comps'     ICs to show (default: all in the datamat)
%   'names'     per-IC labels indexed by IC number (default IC<k>)
%   'metric'    'd' (default) mean/SD, an uncentered effect size against the
%               IC's own zero, so each class stands on its own; 'z' z-scores
%               first, making the colours relative to the average class;
%               'raw' score units
%   'alpha'     significance level for the star (default 0.05)
%   'correct'   BH-FDR across ICs before starring (default true). false stars
%               on uncorrected p -- the descriptive reading; see above.
%   'order'     row order. 'contrast' (default) sorts ICs by rContrast, the
%               correlation of the IC map with the grand-mean contrast, so the
%               ICs whose regions go UP in the average low-minus-high-pain
%               contrast sit at the top and the ones that go DOWN at the
%               bottom, in two contiguous blocks with a separator drawn at the
%               sign change. Sorting rather than merely grouping is deliberate:
%               it places any IC that is near-orthogonal to the contrast right
%               at the boundary, where the fact that its side is undetermined
%               is visible rather than hidden by a hard split. rContrast is
%               written to the tests CSV so the grouping can be checked.
%               'profile' puts ICs with similar class profiles next to each
%               other, via average linkage on correlation distance across the 8
%               class means with optimal leaf ordering; correlation over 8
%               points is noisy, so read that one as a convenience for the eye,
%               not as structure. 'ic' keeps IC order.
%               ALL of these are DISPLAY ONLY -- no clustering is reported,
%               nothing is grouped, no test depends on the order, and the CSVs
%               stay in IC order (with a 'displayRow' column recording where
%               each landed).
%   'classorder' column order. 'nps' (default) orders the classes by mean NPS,
%               most negative first, i.e. by how much the signature goes down:
%               Remifentanil, Conditioning, Mindfulness, Social, Placebo_C,
%               Cognitive, Placebo, Control. Averaged over ARMS and then over
%               the arms of a class, the same unit the ANOVA uses (the
%               subject-mean ordering is identical here, so the choice does not
%               matter in practice). 'fixed' keeps the alphabetical GRP order.
%               Column order is display only -- class is a grouping factor, so
%               no F or p can depend on it. The realised order and each class's
%               NPS are written to the profiles CSV.
%   'clim'      colour limit (default: max |value| in the image)
%   'roi_cells' ROI cache for arm identity (default via ica_roi_cells)
%   'Coverage'/'MinFrac'  passed to ica_roi_cells (defaults 95 / 0.5)
%   'out'       figure stem (default outputs/fig_ica_class_profiles); save_fig
%               writes .png/.fig/.pdf, plus outputs/ica_class_profiles.csv
%               (per IC x class mean/sem/n) and
%               outputs/ica_class_profiles_tests.csv (per-IC F, df, p, q, star)
%
% Returns res with .classes .comps .mean .sem .F .p .q .star, and .tests -- a
% sorted table of IC / Label / F / df / p / q / distinguishes, which is also
% displayed and written to outputs/ica_class_profiles_tests.csv.
%
% See also ICA_DROP_BELOW, ICA_SCORE_SIMILARITY.

p = inputParser;
addParameter(p,'comps',[]);
addParameter(p,'names',{});
addParameter(p,'metric','d');
addParameter(p,'alpha',0.05,@(x)isnumeric(x)&&isscalar(x)&&x>0&&x<1);
addParameter(p,'correct',true,@islogical);
addParameter(p,'order','contrast',@(x)any(strcmpi(x,{'contrast','profile','ic'})));
addParameter(p,'classorder','nps',@(x)any(strcmpi(x,{'nps','fixed'})));
addParameter(p,'clim',[]);
addParameter(p,'roi_cells','');
addParameter(p,'Coverage',95); addParameter(p,'MinFrac',0.5);
addParameter(p,'out',nps_path('outputs/fig_ica_class_profiles.png'));
parse(p,varargin{:}); cfg = p.Results;
GRP = {'Cognitive','Conditioning','Control','Mindfulness','Placebo','Placebo_C','Remifentanil','Social'};
nG = numel(GRP);

D = load(datamat_path,'ica_A','tbl2','ic_align'); A = D.ica_A; T = D.tbl2;
% rContrast: map vs grand-mean contrast, saved by ica_build_datamat on the
% delivered orientation. Only needed for 'order','contrast'.
icAlign = nan(size(A,2),1);
if isfield(D,'ic_align') && numel(D.ic_align)==size(A,2), icAlign = D.ic_align(:); end
[~,gi] = max(T{:,GRP},[],2);                      % class index per subject
K = size(A,2);
comps = cfg.comps; if isempty(comps), comps = 1:K; end
comps = comps(:)'; nc = numel(comps);

% ---- arm identity, from the ROI cache (not available in tbl2) ----------
rc = cfg.roi_cells;
if isempty(rc), rc = ica_roi_cells([], 'Coverage',cfg.Coverage,'MinFrac',cfg.MinFrac); end
S = load(rc,'contrastCells','Group_labels');
ni = cellfun(@(x) size(x,1), S.contrastCells(:));
assert(sum(ni)==height(T), ...
    'ica_class_profiles: ROI cache has %d rows, datamat %d', sum(ni), height(T));
arm = repelem((1:numel(ni))', ni);
armClass = strrep(S.Group_labels(:), '+', '_');
[tf, armGi] = ismember(armClass, GRP);
assert(all(tf), 'ica_class_profiles: unknown class label(s): %s', ...
    strjoin(armClass(~tf), ', '));
% The arms and the table must agree about which class each subject is in;
% otherwise every profile below is a permutation of the truth.
assert(isequal(armGi(arm), gi), ...
    ['ica_class_profiles: %d subject rows disagree between the ROI cache arms ' ...
     'and tbl2''s class columns -- the cache and the datamat are out of sync.'], ...
    sum(armGi(arm) ~= gi));

% ---- column order: classes by how far NPS goes down -------------------
% Arm means first, then the mean over a class's arms, so a class is its
% acquisitions rather than its subject count -- the same unit as the ANOVA
% below. Display only: class enters the test as a grouping factor, so no F or
% p can depend on the order of the columns.
npsArm = nan(numel(ni),1);
for a = 1:numel(ni), npsArm(a) = mean(T.NPS(arm==a), 'omitnan'); end
npsClass = nan(nG,1);
for g = 1:nG, npsClass(g) = mean(npsArm(armGi==g), 'omitnan'); end
if strcmpi(cfg.classorder,'nps')
    [~, cord] = sort(npsClass, 'ascend');      % most negative (biggest drop) first
else
    cord = (1:nG)';
end
GRP = GRP(cord); npsClass = npsClass(cord);
% gi/armGi are indices INTO GRP, so they have to be remapped with it.
inv = zeros(nG,1); inv(cord) = 1:nG;
gi = inv(gi); armGi = inv(armGi);

% ---- the image values -------------------------------------------------
Sc = A(:,comps);
switch lower(cfg.metric)
    case 'z',   V = zscore(Sc);          ylab = 'score (z, centered)';
    case 'raw', V = Sc;                  ylab = 'score (a.u.)';
    otherwise,  V = Sc ./ std(Sc,0,1);   ylab = 'effect size (mean/SD vs zero)';
end
mu = zeros(nc,nG); se = zeros(nc,nG); nSub = zeros(1,nG);
for g = 1:nG
    m = gi==g; nSub(g) = sum(m);
    mu(:,g) = mean(V(m,:),1)';
    se(:,g) = (std(V(m,:),0,1) ./ sqrt(sum(m)))';
end

% ---- does each IC distinguish the classes? (arm-level ANOVA) ----------
nArm = numel(ni);
armMean = zeros(nArm, nc);
for a = 1:nArm, armMean(a,:) = mean(V(arm==a,:),1); end
F = nan(nc,1); pv = nan(nc,1); df1 = nan(nc,1); df2 = nan(nc,1);
for j = 1:nc
    [pj, tb] = anova1(armMean(:,j), armGi, 'off');
    pv(j) = pj; F(j) = tb{2,5}; df1(j) = tb{2,3}; df2(j) = tb{3,3};
end
q = bh_fdr(pv);
if cfg.correct, star = q < cfg.alpha; else, star = pv < cfg.alpha; end

lbl = cell(1,nc); starred = cell(1,nc); icnum = comps(:);
for j = 1:nc
    k = comps(j);
    if k <= numel(cfg.names) && ~isempty(cfg.names{k}), lbl{j} = cfg.names{k};
    else, lbl{j} = sprintf('IC%d',k); end
    starred{j} = lbl{j}; if star(j), starred{j} = [lbl{j} ' *']; end
end

% Display order only. Computed after the stats so nothing statistical depends
% on it, and the CSVs below stay in IC order.
rc = icAlign(comps(:));
switch lower(cfg.order)
    case 'contrast'
        if all(isnan(rc))
            warning('ica_class_profiles:noAlign', ...
                ['no ic_align in %s, so ''order'',''contrast'' cannot be ' ...
                 'applied; keeping IC order. Rebuild with ica_build_datamat.'], ...
                datamat_path);
            ord = 1:nc;
        else
            [~, ord] = sort(rc, 'descend', 'MissingPlacement','last');
        end
    case 'profile', ord = profile_order(mu);
    otherwise,      ord = 1:nc;
end
ord = ord(:)';
row = nan(nc,1); row(ord) = (1:nc)';
% Where the contrast sign changes in the displayed order: a separator goes
% there, and it is the only thing the grouping asserts.
nPosContrast = sum(rc > 0);

res = struct('classes',{GRP},'comps',comps,'names',{lbl},'mean',mu,'sem',se, ...
    'F',F,'p',pv,'q',q,'star',star,'df1',df1,'df2',df2,'nArm',nArm, ...
    'metric',lower(cfg.metric),'corrected',cfg.correct,'order',ord(:),'row',row, ...
    'rContrast',rc,'npsClass',npsClass,'classorder',lower(cfg.classorder));

fprintf('\n== IC x class profile: which ICs distinguish the 8 classes ==\n');
fprintf('   (one-way ANOVA on %d ARM means, %s, %d ICs)\n', nArm, ...
    ternary(cfg.correct, sprintf('BH-FDR q < %g', cfg.alpha), ...
                         sprintf('uncorrected p < %g', cfg.alpha)), nc);
% The p-values as a table rather than printed lines: displayed here, returned
% as res.tests, and written to the tests CSV. Sorted by p, but the CSV stays
% in IC order.
tests = table(icnum, string(lbl(:)), F, df1, df2, pv, q, star, ...
    'VariableNames',{'IC','Label','F','df1','df2','p','q','distinguishes'});
res.tests = sortrows(tests,'p');
disp(res.tests);
fprintf('  -> %d of %d ICs distinguish the classes (%s)\n', sum(star), nc, ...
    ternary(cfg.correct, sprintf('FDR q < %g', cfg.alpha), ...
                         sprintf('uncorrected p < %g', cfg.alpha)));

if strcmpi(cfg.classorder,'nps')
    fprintf('\n   columns by class mean NPS (arm-averaged, most negative first):\n');
    for g = 1:nG, fprintf('     %-14s %+8.2f\n', GRP{g}, npsClass(g)); end
end
if strcmpi(cfg.order,'contrast') && ~all(isnan(rc))
    fprintf('\n   rows by rContrast (map vs grand-mean contrast):\n');
    for j = ord
        fprintf('     %-12s %+6.3f  %s\n', lbl{j}, rc(j), ...
            ternary(rc(j) > 0, 'up in contrast', 'down in contrast'));
    end
    % A component near-orthogonal to the contrast has no side: say so, because
    % the picture will still put it in one of the two blocks.
    amb = find(abs(rc) < 0.05);
    if ~isempty(amb)
        fprintf(['   NB %s near-orthogonal to the contrast (|rContrast| < 0.05), ' ...
            'so which\n      block they fall in is arbitrary -- they are sorted ' ...
            'to the boundary.\n'], strjoin(lbl(amb), ', '));
    end
end

% ---- image ------------------------------------------------------------
cl = cfg.clim; if isempty(cl), cl = max(abs(mu(:))); end
if cl <= 0, cl = 1; end
figure('Position',[60 60 max(560, 74*nG+320) max(420, 34*nc+190)],'Color','w');
ax = axes('Position',[0.26 0.20 0.60 0.70]);
imagesc(ax, mu(ord,:), [-cl cl]);
colormap(ax, bwr(129));
cb = colorbar(ax); cb.Label.String = ylab; cb.Label.FontSize = 9;
set(ax,'XTick',1:nG,'XTickLabel',GRP,'XTickLabelRotation',35, ...
    'YTick',1:nc,'YTickLabel',starred(ord), ...
    'TickLabelInterpreter','none','FontSize',9,'TickLength',[0 0]);
hold(ax,'on');
for g = 1.5:1:(nG-0.5), plot(ax,[g g],[0.5 nc+0.5],'-','Color',[1 1 1],'LineWidth',0.6); end
for j = 1.5:1:(nc-0.5), plot(ax,[0.5 nG+0.5],[j j],'-','Color',[1 1 1],'LineWidth',0.6); end
% Divide the two contrast blocks. A line, not a label -- the values are in the
% CSV, and nothing is written on the pixels.
if strcmpi(cfg.order,'contrast') && nPosContrast > 0 && nPosContrast < nc
    plot(ax,[0.5 nG+0.5],(nPosContrast+0.5)*[1 1],'-','Color',[0.15 0.15 0.15], ...
        'LineWidth',1.8);
end
title(ax, sprintf('IC profile across intervention classes   (* = distinguishes classes, %s)', ...
    ternary(cfg.correct, sprintf('FDR q < %g', cfg.alpha), ...
                         sprintf('uncorrected p < %g', cfg.alpha))), ...
    'FontSize',11,'FontWeight','bold');
try, ax.Toolbar.Visible='off'; catch, end

save_fig(cfg.out);

% ---- stats out --------------------------------------------------------
icid = comps(:); icl = string(lbl(:)); cls = string(GRP(:));
[gg,jj] = ndgrid(1:nG, 1:nc);                     % mu/se are nc x nG
muT = mu'; seT = se';                             % -> nG x nc, column-major over (g,j)
npsT = npsClass(:);
save_stats(table(icid(jj(:)), icl(jj(:)), cls(gg(:)), gg(:), npsT(gg(:)), ...
    nSub(gg(:))', muT(:), seT(:), repmat(string(lower(cfg.metric)),nG*nc,1), ...
    'VariableNames',{'IC','Label','Class','displayCol','classNPS','nSubj', ...
                     'mean','sem','metric'}), ...
    'outputs/ica_class_profiles.csv');
save_stats(table(icid, icl, F, df1, df2, pv, q, star, row, rc, ...
    repmat(nArm,nc,1), repmat(cfg.correct,nc,1), ...
    'VariableNames',{'IC','Label','F','df1','df2','p','q','distinguishes', ...
                     'displayRow','rContrast','nArm','fdrCorrected'}), ...
    'outputs/ica_class_profiles_tests.csv');
end

% -------------------------------------------------------------------------
function ord = profile_order(mu)
% Row order that puts similar class profiles adjacent. Average linkage on
% correlation distance across the class means, with optimal leaf ordering so
% the sequence itself is meaningful rather than just the tree. Signed
% correlation on purpose: two ICs with mirror-image profiles are not similar.
n = size(mu,1);
ord = 1:n;
if n < 3, return; end
R = corr(mu');
R(~isfinite(R)) = 0;                      % an IC flat across classes -> no similarity
Dv = 1 - R; Dv = (Dv + Dv')/2; Dv(1:n+1:end) = 0;
dv = squareform(Dv, 'tovector');
try
    Zt = linkage(dv, 'average');
    try
        ord = optimalleaforder(Zt, dv);
    catch
        f = figure('Visible','off');
        [~,~,ord] = dendrogram(Zt, 0);
        close(f);
    end
catch ME
    warning('ica_class_profiles:order', ...
        'profile ordering failed (%s); keeping IC order', ME.message);
    ord = 1:n;
end
ord = ord(:)';
end

function q = bh_fdr(pv)
pv = pv(:); n = numel(pv);
[ps,ix] = sort(pv,'ascend');
qs = ps .* n ./ (1:n)';
for i = n-1:-1:1, qs(i) = min(qs(i), qs(i+1)); end   % enforce monotonicity
q = nan(n,1); q(ix) = min(qs,1);
end

function m = bwr(n)
% blue-white-red, symmetric about zero
if mod(n,2)==0, n = n+1; end
h = (n-1)/2; t = linspace(0,1,h+1)';
lo = [0.19+0.81*t, 0.31+0.69*t, 0.58+0.42*t];      % blue  -> white
hi = [ones(h+1,1), 1-0.69*t, 1-0.75*t];            % white -> red
m = [lo; hi(2:end,:)];
end

function v = ternary(c,a,b)
if c, v = a; else, v = b; end
end
