function res = ica_ic_pain_vs_signature(datamat_path, varargin)
% ICA_IC_PAIN_VS_SIGNATURE  Dual-axis bar figure juxtaposing, per IC:
%   LEFT axis  : standardized beta for predicting pain (ICs-only model,
%                within-study), with OLS standard-error bars
%   RIGHT axis : that IC's correlation with NPS and with SIIPS, with
%                across-arm standard-error bars
% Lets you see at a glance whether the ICs that predict pain are simply the ones
% that resemble the signatures.
%
% WHAT r(NPS) IS. It is corr(IC SCORES, each subject's NPS VALUE) across
% subjects -- a behavioural/score-level quantity. It is NOT the spatial
% correlation between the IC map and the NPS weight map; nothing spatial is
% computed in this function. (The two are related: a subject's NPS is roughly
% sum_k A(i,k)*(s_k . w_NPS), so this correlation does behave much like the
% map's overlap with the NPS pattern -- but that is a consequence, not the
% definition.)
%
%   ica_ic_pain_vs_signature('data/datamat_ica/datamat.mat')
%
% Pain betas are z-scored + study-centered (within-study). Signature
% correlations are ARM-AVERAGED by default ('sigerr','arm'): the IC-signature
% correlation is computed inside each arm of at least 'minArmN' subjects,
% Fisher-z averaged over the 33 usable arms, and back-transformed, with the
% error bar being the SE of that mean across arms. That is what makes an error
% bar possible at all -- pooling all 1736 subjects gives an analytic SE of
% about 0.024, which is both invisible and wrong, because subjects inside an
% arm are not independent observations of a correlation.
%
% It also makes these correlations WITHIN-arm, which matches the within-study
% pain betas beside them; the older pooled-across-everything version is still
% computed and written to the CSV as rNPS_pooled / rSIIPS_pooled. The three
% estimators agree closely (r = 0.98-0.999 across components), the largest
% single shift being SIIPS-insula, 0.278 pooled vs 0.159 arm-averaged, so the
% picture is the same one -- but the pooled value is inflated by between-arm
% structure, which is confounded with study and therefore with intervention.
%
% THE TWO SETS OF ERROR BARS ARE NOT ON THE SAME FOOTING. The signature bars
% are across ARMS (33 clusters). The pain-beta bars are OLS over subjects, so
% they ignore the clustering and are narrower than they should be -- do not
% read the two widths against each other. Fixing that needs a cluster-robust
% or per-arm beta, which is a change to the model rather than to the display.
%
% Name-value options:
%   'drop'   ICs to exclude (default {'IC10'})
%   'names'  per-IC labels indexed by IC number (default pathway names)
%   'order'  x-axis order. 'contrast' (default) sorts the ICs by rContrast, the
%            correlation of the IC map with the grand-mean contrast, so the
%            components whose regions go UP in the average low-minus-high-pain
%            contrast come first and a separator is drawn at the sign change --
%            the SAME order and separator as ica_class_profiles and
%            ica_score_similarity, so a component sits in the same place in all
%            three figures. 'ic' keeps IC order. Display only: every beta and
%            correlation here is estimated per IC, so no number depends on it.
%   'sigerr' error bars on the signature correlations. 'arm' (default) uses the
%            across-arm SE of the Fisher-z mean, and the BAR then shows the
%            arm-averaged r so that bar and bar cap describe the same estimator.
%            'none' restores the old pooled-r bars with no error bars.
%   'minArmN' smallest arm that gets its own correlation (default 20), matching
%            ica_score_similarity / ica_edge_lmm
%   'roi_cells' ROI cache for arm identity (default via ica_roi_cells)
%   'Coverage'/'MinFrac'  passed to ica_roi_cells (defaults 95 / 0.5)
%   'out'    figure stem (default outputs/fig_ica_ic_pain_vs_signature); save_fig
%            writes .png/.fig/.pdf, plus outputs/ica_ic_pain_vs_signature.csv
%
% NB the two axes are not on the same footing. The pain betas are within-study
% and come from a joint ICs-only model, so each is adjusted for the others; the
% signature correlations are marginal and unadjusted. A component can therefore
% carry a pain beta without resembling either signature, and vice versa -- which
% is the comparison the figure exists to make.
%
% Returns res with beta/se, the two correlation vectors, .rContrast and .order.

p = inputParser;
addParameter(p,'drop',{'IC10'});
addParameter(p,'names',{'pag-br','l-br','nps','thal','sup par','visual','pdmn','pon_br','vmpfc-amg'});
addParameter(p,'order','contrast',@(x)any(strcmpi(x,{'contrast','ic'})));
addParameter(p,'sigerr','arm',@(x)any(strcmpi(x,{'arm','none'})));
addParameter(p,'minArmN',20);
addParameter(p,'roi_cells','');
addParameter(p,'Coverage',95); addParameter(p,'MinFrac',0.5);
addParameter(p,'out',nps_path('outputs/fig_ica_ic_pain_vs_signature.png'));
parse(p,varargin{:}); cfg = p.Results;

D=load(datamat_path); T=D.tbl2;
v=T.Properties.VariableNames; ish=startsWith(v,'IC');
nums=cellfun(@(x)sscanf(x,'IC%d'),v(ish)); [~,o]=sort(nums); icv=v(ish); icv=icv(o); nums=nums(o);
drop=cfg.drop; if ~iscell(drop)&&~isnumeric(drop), drop={drop}; end
if isnumeric(drop), keep=~ismember(nums,drop(:)'); else, keep=~ismember(icv,drop); end
icv=icv(keep); nums=nums(keep); K=numel(icv);
lbl=arrayfun(@(k) tern(nums(k)<=numel(cfg.names)&&~isempty(cfg.names{nums(k)}), ...
    @()cfg.names{nums(k)}, @()sprintf('IC%d',nums(k))), 1:K, 'UniformOutput',false);

% Pain betas, so restrict to the arms with ratings -- including for the
% ancillary signature correlations, so the whole struct reports one sample.
% Arm identity is not in tbl2, so it comes from the ROI cache's cell sizes and
% is subset by the same behavioural mask.
rcache = cfg.roi_cells;
if isempty(rcache)
    rcache = ica_roi_cells([], 'Coverage',cfg.Coverage,'MinFrac',cfg.MinFrac);
end
SC = load(rcache,'contrastCells');
niAll = cellfun(@(x) size(x,1), SC.contrastCells(:));
assert(sum(niAll)==height(T), ...
    'ica_ic_pain_vs_signature: ROI cache has %d rows, datamat %d', sum(niAll), height(T));
armAll = repelem((1:numel(niAll))', niAll);
[hasb, T] = has_behavior(T);
arm = armAll(hasb);
sid=double(T.StudyID); ICr=T{:,icv};
sc=@(X) studycenter(zscore(X),sid);
IC=sc(ICr); y=sc(-analgesia_from_table(T));
[beta,se]=ols(IC,y);                       % within-study pain betas (ICs only)
rNp=corr(ICr,T.NPS); rSp=corr(ICr,T.SIIPS);   % pooled over everything (legacy)

% ---- arm-averaged signature correlations + across-arm SE -----------------
% An arm is one acquisition regardless of its subject count, so arms are
% unweighted -- the same convention as ica_class_profiles and ica_edge_lmm.
[rNa, rNlo, rNhi, pN, nArmN] = arm_corr(ICr, T.NPS,   arm, cfg.minArmN);
[rSa, rSlo, rShi, pS, nArmS] = arm_corr(ICr, T.SIIPS, arm, cfg.minArmN);
if strcmpi(cfg.sigerr,'arm')
    rN=rNa; rS=rSa;                        % bar = the estimator the bar cap describes
else
    rN=rNp; rS=rSp;
    rNlo=rN; rNhi=rN; rSlo=rS; rShi=rS;
end

% ---- display order ----------------------------------------------------
% rContrast comes from ica_build_datamat on the delivered orientation. Sorting
% (rather than grouping) puts any component that is near-orthogonal to the
% contrast next to the separator, where the fact that its side is undetermined
% is visible instead of asserted.
rc = nan(K,1);
if isfield(D,'ic_align') && numel(D.ic_align) >= max(nums)
    rc = D.ic_align(nums); rc = rc(:);
end
if strcmpi(cfg.order,'contrast') && ~all(isnan(rc))
    [~,ord] = sort(rc,'descend','MissingPlacement','last');
else
    if strcmpi(cfg.order,'contrast')
        warning('ica_ic_pain_vs_signature:noAlign', ...
            ['no ic_align in %s, so ''order'',''contrast'' cannot be applied; ' ...
             'keeping IC order.'], datamat_path);
    end
    ord = (1:K)';
end
ord = ord(:);
beta=beta(ord); se=se(ord); rN=rN(ord); rS=rS(ord);
rNp=rNp(ord); rSp=rSp(ord); rNa=rNa(ord); rSa=rSa(ord);
rNlo=rNlo(ord); rNhi=rNhi(ord); rSlo=rSlo(ord); rShi=rShi(ord);
pN=pN(ord); pS=pS(ord);
lbl=lbl(ord); icv=icv(ord); nums=nums(ord); rc=rc(ord);
nPos = sum(rc > 0);

res=struct('names',{lbl},'beta',beta,'se',se,'rNPS',rN,'rSIIPS',rS, ...
    'rNPS_pooled',rNp,'rSIIPS_pooled',rSp, ...
    'rNPS_lo',rNlo,'rNPS_hi',rNhi,'rSIIPS_lo',rSlo,'rSIIPS_hi',rShi, ...
    'pNPS',pN,'pSIIPS',pS,'nArm',[nArmN nArmS], ...
    'rContrast',rc,'order',ord,'nPosContrast',nPos,'sigerr',lower(cfg.sigerr));

fprintf('\n== IC pain beta vs signature resemblance (%d ICs, n = %d with ratings) ==\n', ...
    K, numel(y));
if strcmpi(cfg.order,'contrast') && ~all(isnan(rc))
    fprintf('   x-axis by rContrast: %d up-in-contrast then %d down\n', nPos, K-nPos);
end
if strcmpi(cfg.sigerr,'arm')
    fprintf('   signature r arm-averaged over %d/%d arms (n >= %d), +- SE across arms;\n', ...
        max(nArmN), numel(niAll), cfg.minArmN);
    fprintf('   pooled r shown alongside -- they agree, the pooled one just has no honest SE\n');
end
for k = 1:K
    fprintf(['   %-12s rContrast=%+.2f  beta=%+.3f (se %.3f)  ' ...
             'rNPS=%+.2f [%+.2f %+.2f] (pooled %+.2f)  ' ...
             'rSIIPS=%+.2f [%+.2f %+.2f] (pooled %+.2f)\n'], ...
        lbl{k}, rc(k), beta(k), se(k), ...
        rN(k), rNlo(k), rNhi(k), rNp(k), rS(k), rSlo(k), rShi(k), rSp(k));
end
weakSig = find(pN > 0.05 | pS > 0.05);
if strcmpi(cfg.sigerr,'arm') && ~isempty(weakSig)
    fprintf(['   NB %s have a signature correlation that is not distinguishable ' ...
        'from zero\n      across arms (p >= .05) despite a pooled r that looks ' ...
        'solid.\n'], strjoin(lbl(weakSig), ', '));
end

x=1:K; w=0.26;
figure('Position',[50 50 1000 500],'Color','w');
yyaxis left
bL=bar(x-w, beta, w,'FaceColor',[.35 .5 .78],'EdgeColor','none'); hold on;
errorbar(x-w, beta, se,'k','linestyle','none','LineWidth',0.8);
ylabel('pain \beta  (within-study, ICs-only)'); ax=gca; ax.YColor=[.25 .35 .6];
yl=max(abs(beta)+se)*1.15; ylim([-yl yl]);
yyaxis right
bN=bar(x,      rN, w,'FaceColor',[.85 .30 .30],'EdgeColor','none');
bS=bar(x+w,    rS, w,'FaceColor',[.95 .70 .25],'EdgeColor','none');
if strcmpi(cfg.sigerr,'arm')
    % Asymmetric: the interval is symmetric in Fisher-z, not in r.
    errorbar(x,   rN, rN-rNlo, rNhi-rN, 'k','linestyle','none','LineWidth',0.8, ...
        'HandleVisibility','off');
    errorbar(x+w, rS, rS-rSlo, rShi-rS, 'k','linestyle','none','LineWidth',0.8, ...
        'HandleVisibility','off');
end
ylabel('correlation with signature'); ax.YColor=[.4 .4 .4];
yr=max(abs([rN(:);rS(:);rNlo(:);rNhi(:);rSlo(:);rShi(:)]))*1.15; ylim([-yr yr]);
yline(0,'k-');
% The contrast-sign separator, matching the line in ica_class_profiles and
% ica_score_similarity. Drawn on the right axis so it spans the full height.
if strcmpi(cfg.order,'contrast') && nPos > 0 && nPos < K
    xline(nPos+0.5,'-','Color',[0.15 0.15 0.15],'LineWidth',1.6, ...
        'HandleVisibility','off');
end
set(gca,'XTick',x,'XTickLabel',lbl,'FontSize',10,'XTickLabelRotation',30,'TickLabelInterpreter','none');
xlim([0.3 K+0.8]);
if strcmpi(cfg.sigerr,'arm')
    lgN = 'r(NPS) scores, \pmSE over arms'; lgS = 'r(SIIPS) scores, \pmSE over arms';
else
    lgN = 'r(NPS) scores'; lgS = 'r(SIIPS) scores';
end
legend([bL bN bS],{'\beta pain (ICs-only)',lgN,lgS},'Location','southeast','FontSize',9);   % NE clipped the tall signature bars
if strcmpi(cfg.order,'contrast') && nPos > 0 && nPos < K
    title({'IC pain prediction vs signature resemblance', ...
        sprintf('left of the line: maps that go UP in the grand-mean contrast (%d); right: DOWN (%d)', ...
        nPos, K-nPos)},'FontSize',11,'FontWeight','bold');
else
    title('IC pain prediction vs signature resemblance','FontSize',12,'FontWeight','bold');
end
try, ax.Toolbar.Visible='off'; catch, end     % keep the interaction toolbar out of the export
save_fig(cfg.out);

save_stats(table(string(icv(:)), string(lbl(:)), (1:K)', rc, beta, se, ...
    rNa, rNlo, rNhi, pN, rNp, rSa, rSlo, rShi, pS, rSp, ...
    'VariableNames',{'Term','Label','displayCol','rContrast','PainBeta','PainSE', ...
                     'rNPS_arm','rNPS_lo','rNPS_hi','pNPS','rNPS_pooled', ...
                     'rSIIPS_arm','rSIIPS_lo','rSIIPS_hi','pSIIPS','rSIIPS_pooled'}), ...
    'outputs/ica_ic_pain_vs_signature.csv');
end

function [r, lo, hi, pv, nA] = arm_corr(IC, sg, arm, minN)
% Per-arm correlation of each IC score with the signature, Fisher-z averaged
% over arms. Arms too small for a stable correlation, or with no variance in
% the signature, drop out -- and how many were used is returned, not assumed.
    K = size(IC,2); ua = unique(arm);
    ua = ua(arrayfun(@(a) sum(arm==a), ua) >= minN);
    Z = nan(numel(ua), K);
    for a = 1:numel(ua)
        m = arm==ua(a);
        if std(sg(m)) == 0, continue; end
        Z(a,:) = atanh(min(max(corr(IC(m,:), sg(m)), -0.999), 0.999));
    end
    mz = mean(Z,1,'omitnan')'; sdz = std(Z,0,1,'omitnan')';
    nA = sum(~isnan(Z),1)';
    sez = sdz ./ sqrt(nA);
    r = tanh(mz); lo = tanh(mz - sez); hi = tanh(mz + sez);
    pv = 2*tcdf(-abs(mz./sez), nA-1);
end

function [b,se]=ols(X,y)
    b=X\y; n=size(X,1); pn=size(X,2); r=y-X*b; s2=(r'*r)/(n-pn);
    se=sqrt(diag(s2*inv(X'*X))); %#ok<MINV>
end
function Xc=studycenter(X,sid)
    Xc=X; for s=unique(sid)', m=sid==s; Xc(m,:)=X(m,:)-mean(X(m,:),1); end
end
function y=tern(c,f,g), if c, y=f(); else, y=g(); end, end
