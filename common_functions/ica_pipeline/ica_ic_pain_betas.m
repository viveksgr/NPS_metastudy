function res = ica_ic_pain_betas(datamat_path, varargin)
% ICA_IC_PAIN_BETAS  Grouped-bar figure of standardized beta weights for the ICs
% predicting subjective pain, WITH vs WITHOUT NPS & SIIPS in the design. The
% shrinkage from "ICs only" to "+ NPS/SIIPS" shows how much of each IC's apparent
% pain link is actually carried by the signatures.
%
%   ica_ic_pain_betas('data/datamat_ica/datamat.mat')
%
% All variables are z-scored then study-centered (within-study, to respect the
% study==intervention confound); models are OLS through the origin. Two models:
%   without : pain ~ IC1..IC9
%   with    : pain ~ NPS + SIIPS + IC1..IC9   (signatures entered first)
% Error bars = OLS standard errors. NPS/SIIPS betas (from the with-model) are
% shown at the right for scale.
%
% Name-value options:
%   'drop'          ICs to exclude (default {'IC10'})
%   'names'         per-IC labels indexed by IC number (default pathway names)
%   'orthogonalize' if true, residualize the ICs on NPS/SIIPS before the with-
%                   model (assign signature-shared variance to the signatures);
%                   default false (plain OLS partial betas)
%   'out'           figure stem (default outputs/fig_ica_ic_pain_betas);
%                   save_fig writes .png/.fig/.pdf, and the betas go to
%                   outputs/ica_ic_pain_betas.csv
%
% Returns res with the betas/SEs for both models.

p = inputParser;
addParameter(p,'drop',{'IC10'});
addParameter(p,'names',{'pag-br','l-br','nps','thal','sup par','visual','pdmn','pon_br','vmpfc-amg'});
addParameter(p,'orthogonalize',false);
addParameter(p,'out',nps_path('outputs/fig_ica_ic_pain_betas.png'));
parse(p,varargin{:}); cfg = p.Results;

D=load(datamat_path); T=D.tbl2;
v=T.Properties.VariableNames; ish=startsWith(v,'IC');
nums=cellfun(@(x)sscanf(x,'IC%d'),v(ish)); [~,o]=sort(nums); icv=v(ish); icv=icv(o); nums=nums(o);
drop=cfg.drop; if ~iscell(drop)&&~isnumeric(drop), drop={drop}; end
if isnumeric(drop), keep=~ismember(nums,drop(:)'); else, keep=~ismember(icv,drop); end
icv=icv(keep); nums=nums(keep); K=numel(icv);
lbl=arrayfun(@(k) tern(nums(k)<=numel(cfg.names)&&~isempty(cfg.names{nums(k)}), ...
    @()cfg.names{nums(k)}, @()sprintf('IC%d',nums(k))), 1:K, 'UniformOutput',false);

% Pain betas, so restrict to the arms with ratings. Done before sid/zscore so
% the study-centering and standardization use exactly the rows that are fit.
[~, T] = has_behavior(T);
sid=double(T.StudyID);
sc = @(X) studycenter(zscore(X), sid);          % z-score then within-study center
IC=sc(T{:,icv}); NPS=sc(T.NPS); SIIPS=sc(T.SIIPS); y=sc(-analgesia_from_table(T));

% without signatures
[bw,sew] = ols(IC, y);
% with signatures (entered first). Optionally residualize ICs on [NPS SIIPS].
ICw = IC; if cfg.orthogonalize, ICw = IC - [NPS SIIPS]*([NPS SIIPS]\IC); end
[bf,sef] = ols([NPS SIIPS ICw], y);
bN=bf(1); bS=bf(2); bfIC=bf(3:end); seN=sef(1); seS=sef(2); sefIC=sef(3:end);

res=struct('names',{lbl},'b_without',bw,'se_without',sew,'b_with',bfIC,'se_with',sefIC, ...
           'b_NPS',bN,'se_NPS',seN,'b_SIIPS',bS,'se_SIIPS',seS,'orthogonalize',cfg.orthogonalize);

% ---- figure ----
figure('Position',[50 50 1000 500],'Color','w'); hold on;
hb=bar(1:K,[bw bfIC],'grouped'); hb(1).FaceColor=[.60 .68 .84]; hb(2).FaceColor=[.86 .55 .45];
errorbar(hb(1).XEndPoints,bw,sew,'k','linestyle','none','LineWidth',0.8);
errorbar(hb(2).XEndPoints,bfIC,sefIC,'k','linestyle','none','LineWidth',0.8);
xs=K+1.3; hs=bar([xs xs+1],[bN bS],0.5,'FaceColor',[.5 .5 .5]);
errorbar([xs xs+1],[bN bS],[seN seS],'k','linestyle','none','LineWidth',0.8);
yline(0,'k-');
set(gca,'XTick',[1:K xs xs+1],'XTickLabel',[lbl {'NPS','SIIPS'}],'FontSize',10,'XTickLabelRotation',30,'TickLabelInterpreter','none');
ylabel('standardized \beta  (within-study)'); xlim([0.3 xs+1.8]);
legend(hb,{'ICs only','+ NPS/SIIPS'},'Location','northwest','FontSize',10);
ttl='IC beta weights for pain: with vs without NPS/SIIPS';
if cfg.orthogonalize, ttl=[ttl '  (ICs orthogonalized to signatures)']; end
title(ttl,'FontSize',12,'FontWeight','bold');
save_fig(cfg.out);

% Both models' coefficients in one long table; NPS/SIIPS are rows of the
% with-signatures model so the shrinkage comparison is reproducible from the CSV.
term  = [string(icv(:)); "NPS"; "SIIPS"];
label = [string(lbl(:)); "NPS"; "SIIPS"];
save_stats(table( ...
    [term; term], [label; label], ...
    [repmat("ICs only",K+2,1); repmat("+ NPS/SIIPS",K+2,1)], ...
    [bw; NaN; NaN; bfIC; bN; bS], ...
    [sew; NaN; NaN; sefIC; seN; seS], ...
    'VariableNames',{'Term','Label','Model','Beta','SE'}), ...
    'outputs/ica_ic_pain_betas.csv');
end

function [b,se] = ols(X,y)
    b = X\y; n=size(X,1); pnum=size(X,2); r=y-X*b; s2=(r'*r)/(n-pnum);
    se = sqrt(diag(s2*inv(X'*X))); %#ok<MINV>
end
function Xc = studycenter(X, sid)
    Xc=X; for s=unique(sid)', m=sid==s; Xc(m,:)=X(m,:)-mean(X(m,:),1); end
end
function y=tern(c,f,g), if c, y=f(); else, y=g(); end, end
