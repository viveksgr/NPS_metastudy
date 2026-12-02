function fh = plotWSBrainBehaviour(Rtr, ttl, space)
% PLOTWSBRAINBEHAVIOUR  Per paired study: within-person shift along the trained
% intervention direction (x) vs within-person relief difference (y).
if nargin < 3, space = 'full'; end
qi = find(strcmp(Rtr.cfg.SPACES, space)); ks = find([Rtr.RS.paired] & [Rtr.RS.reliefOK]);
fh = figure('Color','w','Position',[100 100 300*numel(ks) 300]);
for i = 1:numel(ks)
    s = ks(i); S = Rtr.Subj{s,qi}; ok = isfinite(S.dScore) & isfinite(S.dRelief);
    ax = subplot(1,numel(ks),i); hold(ax,'on');
    plot(ax, S.dScore(ok), S.dRelief(ok), 'o', 'MarkerFaceColor',[.3 .5 .8], 'MarkerEdgeColor','none');
    b = polyfit(S.dScore(ok), S.dRelief(ok), 1); xx = xlim(ax);
    plot(ax, xx, polyval(b,xx), 'k-');
    [r,p] = corr(S.dScore(ok), S.dRelief(ok));
    title(ax, sprintf('%s  r=%+.2f p=%.3f', Rtr.RS(s).paper, r, p), 'Interpreter','none');
    xlabel(ax, sprintf('\\Delta score (%s>%s)', Rtr.RS(s).from, Rtr.RS(s).to));
    if i==1, ylabel(ax,'\Delta relief (to - from)'); end
    xline(ax,0,':'); yline(ax,0,':');
end
sgtitle(fh, ttl, 'Interpreter','none');
end
