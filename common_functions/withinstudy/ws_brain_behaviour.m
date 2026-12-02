function R = ws_brain_behaviour(Rtr, varargin)
% WS_BRAIN_BEHAVIOUR  Within a person: does a bigger neural switch toward the
% `to` intervention go with more relief from it?
%
%   R = ws_brain_behaviour(Rtr)          % Rtr from ws_transfer_decode
%
% Paired studies only. Per subject, from the transfer decoder:
%   dScore    shift along the TRAINED intervention direction (to - from), per space
%   dReadout  shift along the relief axis (full space; the axis was fit on other
%             studies, so this is an out-of-sample within-person readout test)
%   dRelief   relief(to arm) - relief(from arm)
% Correlation per study, pooled by fixed-effect Fisher z (weights n-3) with a
% Cochran Q / I^2 for heterogeneity. Two-tailed.
%
% CAVEATS to carry. analgesia is in per-ARM SD units (see analgesia_from_table),
% so dRelief mixes two scales; correlations are unaffected by a per-arm scale
% only to the extent the two arms' SDs are similar. And the dReadout row is NOT
% circular (the axis never saw these subjects), unlike an in-sample readout,
% whose residual is orthogonal to every linear combination of the coordinates.

p = inputParser; addParameter(p,'Spaces',Rtr.cfg.SPACES); parse(p,varargin{:});
RS = Rtr.RS; ks = find([RS.paired] & [RS.reliefOK]);   % relief must sit on its own images
rows = {};
for q = 1:numel(p.Results.Spaces)
    qi = find(strcmp(Rtr.cfg.SPACES, p.Results.Spaces{q}));
    for measure = ["dScore","dReadout"]
        if measure=="dReadout" && qi > 1, continue; end   % space-independent
        zz = []; ww = [];
        for s = ks
            S = Rtr.Subj{s,qi}; x = S.(measure); y = S.dRelief;
            ok = isfinite(x) & isfinite(y); n = sum(ok);
            [r,pv] = corr(x(ok),y(ok));
            rows(end+1,:) = {string(RS(s).paper), string(Rtr.cfg.SPACES{qi}), measure, n, r, pv}; %#ok<AGROW>
            zz(end+1) = atanh(r); ww(end+1) = n-3; %#ok<AGROW>
        end
        zb = sum(zz.*ww)/sum(ww); se = 1/sqrt(sum(ww));
        Q = sum(ww.*(zz-zb).^2); I2 = max(0,(Q-(numel(zz)-1))/Q);
        rows(end+1,:) = {"POOLED", string(Rtr.cfg.SPACES{qi}), measure, sum(ww+3), tanh(zb), ...
            2*(1-normcdf(abs(zb/se)))}; %#ok<AGROW>
        fprintf('  %-8s %-6s pooled r=%+.3f [%+.3f,%+.3f]  Q=%.2f (df=%d) I2=%.0f%%\n', ...
            measure, Rtr.cfg.SPACES{qi}, tanh(zb), tanh(zb-1.96*se), tanh(zb+1.96*se), ...
            Q, numel(zz)-1, 100*I2);
    end
end
R.Table = cell2table(rows,'VariableNames',{'study','space','measure','n','r','p'});
disp(R.Table);
end
