function res = ica_score_similarity(datamat_path, varargin)
% ICA_SCORE_SIMILARITY  Correlation matrix of the IC subject scores (loadings).
%
%   ica_score_similarity('data/datamat_ica/datamat.mat')
%   ica_score_similarity(ROI_MAT,'drop',DROP_IC,'names',IC_NAMES)
%   ica_score_similarity(ROI_MAT,'centered',false)      % raw, not study-centered
%
% WHY THIS IS THE ONLY SIMILARITY WORTH LOOKING AT. This is spatial ICA: the
% MAPS are the independent sources, so corr(ica_maps') is ~0 off-diagonal by
% construction and tells you nothing -- two components can never be "the same
% map" in that sense. The subject loadings are not constrained at all, so this
% matrix is where any redundancy between components would actually show up.
%
% READING IT. A pair around |r| ~ 0.3 is coupling, not duplication: it is the
% same quantity ica_coupling_graph draws as an edge, and 0.3 is 9% shared
% variance. A genuine split component -- one source the fit has divided in two
% because K is too high -- sits at |r| >= 0.6-0.7. So a matrix with a low
% ceiling is evidence that K is NOT over-factoring, and the entries in it are
% the coupling result rather than a problem to clean up.
%
% Components that LOOK alike in the montages need not appear here at all:
% thresholding at |z| > 2 and painting blobs makes two orthogonal maps in the
% same anatomical neighbourhood read as the same picture, and homotopic
% left/right pairs look near-identical while sharing no voxels.
%
% Loadings are study-centered by default, matching every other within-study
% analysis in this pipeline: without it the correlations partly reflect
% between-study offsets rather than how the components co-vary across subjects.
%
% Name-value options:
%   'drop'      ICs to exclude, e.g. {'IC2','IC9'} or [2 9] (default none)
%   'names'     per-IC labels indexed by IC number (default: IC<k>)
%   'centered'  study-center the loadings before correlating (default true)
%   'clim'      colour limit; default is the max |off-diagonal r|, so the scale
%               adapts to the matrix instead of wasting itself on the diagonal
%   'out'       figure stem (default outputs/fig_ica_score_similarity);
%               save_fig writes .png/.fig/.pdf, plus
%               outputs/ica_score_similarity.csv (one row per pair, centered
%               and raw r side by side)
%
% Returns res with .labels .ics .R (centered) .R_raw and the ranked pair list.
%
% See also ICA_COUPLING_GRAPH, ICA_DROP_BELOW.

p = inputParser;
addParameter(p,'drop',{});
addParameter(p,'names',{});
addParameter(p,'centered',true,@islogical);
addParameter(p,'clim',[]);
addParameter(p,'out',nps_path('outputs/fig_ica_score_similarity.png'));
parse(p,varargin{:}); cfg = p.Results;

D = load(datamat_path,'ica_A','tbl2'); A = D.ica_A; T = D.tbl2;
K0 = size(A,2); sid = double(T.StudyID);

drop = cfg.drop; if ~iscell(drop) && ~isnumeric(drop), drop = {drop}; end
if isnumeric(drop), dropn = drop(:)'; else, dropn = cellfun(@(s) sscanf(s,'IC%d'), drop); end
ics = setdiff(1:K0, dropn); K = numel(ics);
assert(K >= 2, 'ica_score_similarity: %d component(s) left after dropping', K);

lbl = cell(1,K);
for a = 1:K
    k = ics(a);
    if k <= numel(cfg.names) && ~isempty(cfg.names{k}), lbl{a} = cfg.names{k};
    else, lbl{a} = sprintf('IC%d',k); end
end

% ---- correlations -------------------------------------------------------
Az = zscore(A(:,ics));
Ac = Az;
for s = unique(sid)', m = sid==s; Ac(m,:) = Az(m,:) - mean(Az(m,:),1); end
R_raw = corr(Az);
R_c   = corr(Ac);
R = R_c; if ~cfg.centered, R = R_raw; end

offd = R - diag(diag(R));
mx = max(abs(offd(:)));
cl = cfg.clim; if isempty(cl), cl = max(mx, 0.05); end

iu = find(triu(true(K),1)); [ei,ej] = ind2sub([K K], iu);
lblS = string(lbl(:));
P = table(lblS(ei), lblS(ej), R_c(iu), R_raw(iu), abs(R_c(iu)), ...
    'VariableNames',{'A','B','r_centered','r_raw','abs_r_centered'});
P = sortrows(P,'abs_r_centered','descend');

res = struct('labels',{lbl},'ics',ics,'R',R_c,'R_raw',R_raw, ...
    'centered',cfg.centered,'pairs',P,'maxAbsOffDiag',mx);

fprintf('\n== IC score similarity (%s loadings, %d components) ==\n', ...
    ternary(cfg.centered,'study-centered','raw'), K);
fprintf('max |r| off-diagonal = %.2f', mx);
if mx < 0.5
    fprintf('  -- no pair near the 0.6-0.7 a split component would show\n');
else
    fprintf('  -- at or above the range where a split component would sit; check K\n');
end
nshow = min(8, height(P));
for i = 1:nshow
    fprintf('   %-12s %+0.2f\n', sprintf('%s-%s', P.A(i), P.B(i)), P.r_centered(i));
end

% ---- figure -------------------------------------------------------------
% Diagonal blanked: it is 1 by definition and would otherwise set the scale.
Rp = R; Rp(1:K+1:end) = NaN;
figure('Position',[60 60 max(620, 52*K+220) max(560, 52*K+150)],'Color','w');
ax = axes; imagesc(ax, Rp, [-cl cl]);
set(ax,'Color',[0.94 0.94 0.94]);          % NaN diagonal shows as grey
colormap(ax, bwr(129)); cb = colorbar(ax);
cb.Label.String = sprintf('r between IC scores (%s)', ...
    ternary(cfg.centered,'within-study','raw'));
axis(ax,'square');
set(ax,'XTick',1:K,'XTickLabel',lbl,'YTick',1:K,'YTickLabel',lbl, ...
    'XTickLabelRotation',45,'TickLabelInterpreter','none','FontSize',9);
hold(ax,'on');
for g = 0.5:1:(K+0.5)
    plot(ax,[g g],[0.5 K+0.5],'-','Color',[1 1 1],'LineWidth',0.5);
    plot(ax,[0.5 K+0.5],[g g],'-','Color',[1 1 1],'LineWidth',0.5);
end
% if K <= 20                                  % beyond that the cells are unreadable
%     for a = 1:K, for b = 1:K
%         if a==b, continue; end
%         v = R(a,b);
%         col = [0 0 0]; if abs(v) > 0.6*cl, col = [1 1 1]; end
%         text(ax, b, a, sprintf('%.2f', v), 'HorizontalAlignment','center', ...
%             'FontSize',7.5,'Color',col);
%     end, end
% end
title(ax, sprintf('IC score similarity  (max |r| off-diagonal = %.2f)', mx), ...
    'FontSize',12,'FontWeight','bold');
try, ax.Toolbar.Visible='off'; catch, end

save_fig(cfg.out);
save_stats(P(:,{'A','B','r_centered','r_raw'}), 'outputs/ica_score_similarity.csv');
end

% -------------------------------------------------------------------------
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
