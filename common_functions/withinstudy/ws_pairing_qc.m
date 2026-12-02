function R = ws_pairing_qc(RS, ROI, varargin)
% WS_PAIRING_QC  Whole-brain (ROI) cross-arm similarity of each person with
% themselves, per multi-arm study -- run on EVERY study, paired flag or not.
%
%   R = ws_pairing_qc(RS, contrastCells)
%
% own-r  mean over subjects of corr(ROI map arm A_k, ROI map arm B_k), after
%        centring each arm on its own mean map
% idAcc  nearest-neighbour identification by correlation, both directions
% p      two-tailed, shuffling the pairing within study
%
% WHAT IT CAN AND CANNOT TELL YOU. Two DIFFERENT contrasts from one person need
% not resemble each other: Necka's arms are aligned by construction and give
% own-r ~ 0. So a null here does NOT show misalignment. What it does flag:
%   - a large own-r (Habermann, ~0.54) means the two arm contrasts very likely
%     SHARE A TERM (e.g. both subtract the same control condition), which
%     inflates every absolute cross-arm similarity in ws_fingerprint;
%   - a significantly NEGATIVE own-r suggests a shared term entering with
%     opposite signs.
% The pairing itself is decided from the source objects in ws_roster.

p = inputParser; addParameter(p,'N_PERM',5000); addParameter(p,'RNG_SEED',7);
parse(p,varargin{:}); rng(p.Results.RNG_SEED,'twister');
rows = {};
for s = 1:numel(RS)
    a = ROI{RS(s).ivFrom}; b = ROI{RS(s).ivTo};
    assert(size(a,1)==RS(s).n && size(b,1)==RS(s).n, 'ws_pairing_qc: ROI rows ~= arm n');
    ok = all(isfinite(a),1) & all(isfinite(b),1);
    a = a(:,ok) - mean(a(:,ok),1); b = b(:,ok) - mean(b(:,ok),1);
    C = corr(a', b'); n = RS(s).n;
    own = mean(diag(C));
    [~,i1] = max(C,[],2); [~,i2] = max(C,[],1);
    id = 0.5*(mean(i1==(1:n)') + mean(i2(:)==(1:n)'));
    nul = zeros(p.Results.N_PERM,1);
    for r = 1:p.Results.N_PERM, nul(r) = mean(diag(C(:,randperm(n)))); end
    rows(end+1,:) = {RS(s).study, string(RS(s).paper), string(RS(s).from), string(RS(s).to), n, ...
        RS(s).paired, string(RS(s).pairNote), own, prctile(nul,2.5), prctile(nul,97.5), ...
        (1+sum(abs(nul-mean(nul))>=abs(own-mean(nul))))/(p.Results.N_PERM+1), id, 1/n}; %#ok<AGROW>
end
R.Table = cell2table(rows,'VariableNames',{'study','paper','from','to','n','paired','pairNote', ...
    'ownR','null_lo','null_hi','p','idAcc','idChance'});
fprintf('\n=== PAIRING QC (whole-brain ROI, arm-centred) ===\n'); disp(R.Table);
end
