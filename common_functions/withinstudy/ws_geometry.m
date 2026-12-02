function G = ws_geometry(X, relief, g, sid, tr, C)
% WS_GEOMETRY  Standardize + whiten + relief axis, fit on TRAINING rows only,
% returned as maps that can be applied to any row.
%
%   G = ws_geometry(X, relief, g, sid, tr, C)
%   Z = G.apply(X)              % whitened coordinates for any rows
%
% Same geometry as fit_fold_geometry (per-feature z on training rows; whitening
% by the covariance left after removing class x study cell means; within-study
% relief slope with a study random intercept), with two differences that the
% within-study analyses need:
%   - it returns the MAP, not just Ztr/Zte, because the test rows here are a
%     single crossover study while other crossover studies may sit in neither set;
%   - rows with NaN relief (study 37, imaging-only) stay in the whitening but are
%     dropped from the readout fit explicitly, rather than relying on fitlme.
%
% Fields: .mu .sg .Wm  .what (unit, whitened)  .Nb (k x k-1 null-space basis)
%         .apply(X) -> whitened Z
%
% See also FIT_FOLD_GEOMETRY.

tr = logical(tr(:));
mu = mean(X(tr,:),1); sg = std(X(tr,:),0,1); sg(sg==0) = 1;
Xtr = (X(tr,:)-mu)./sg;
Wm  = inv_sqrtm(resid_cov(Xtr, g(tr), sid(tr)));
Ztr = Xtr*Wm;

ok = isfinite(relief(tr));
what = fit_readout(Ztr(ok,:), relief(tr & isfinite(relief)), sid(tr & isfinite(relief)), C);

G = struct('mu',mu,'sg',sg,'Wm',Wm,'what',what,'Nb',null(what'));
G.apply = @(Xn) ((Xn-mu)./sg)*Wm;
end

function Sig = resid_cov(X, g, sid)
    g = removecats(categorical(g)); sid = removecats(categorical(sid));
    Rz = X; cellid = strcat(string(g),'_',string(sid)); u = unique(cellid);
    for i = 1:numel(u)
        m = (cellid==u(i));
        if sum(m) > 1, Rz(m,:) = X(m,:)-mean(X(m,:),1); else, Rz(m,:) = 0; end
    end
    Sig = cov(Rz) + 1e-8*eye(size(X,2));
end

function Wm = inv_sqrtm(Sig)
    [V,Dg] = eig((Sig+Sig')/2);
    Wm = V*diag(1./sqrt(max(diag(Dg),1e-10)))*V';
end

function what = fit_readout(Z, y, sid, C)
    W = table(); W.relief = y; W.StudyID = removecats(categorical(sid));
    nm = matlab.lang.makeValidName(C);
    for j = 1:size(Z,2), W.(nm{j}) = Z(:,j); end
    lme = fitlme(W, sprintf('relief ~ %s + (1|StudyID)', strjoin(nm,' + ')));
    fe = lme.Coefficients; w = zeros(size(Z,2),1);
    for j = 1:size(Z,2), w(j) = fe.Estimate(strcmp(fe.Name,nm{j})); end
    what = w/norm(w);
end
