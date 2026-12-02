function R = refresh_analgesia(varargin)
% REFRESH_ANALGESIA  Regenerate tbl2.analgesia from the rating sources, in place,
% in every datamat file -- without rerunning imaging, signatures or ICA.
%
%   R = refresh_analgesia('DryRun',true)   % report what would change
%   R = refresh_analgesia()                % write (old files copied to data/Temp)
%
% WHY THIS IS SAFE. analgesia enters nothing upstream of tbl2 except two ICA
% diagnostics: the ICs use SignBy='positive' (map tails), so their scores and
% signs do not depend on behaviour. Only ic_align_behav / p_behav
% (= corr(ica_A(:,k), analgesia)) do, and they are recomputed here -- after
% checking that formula reproduces the stored values on the OLD analgesia.
% A file built with SignBy='analgesia' is refused (its IC signs would change).
%
% HOW. build_behavioral_matrix(cfg) -> BigDat_n; build_subject_table rebuilds the
% base table from it, with NPS/SIIPS taken back out of the existing tbl2 and
% intervention block sizes recovered from StudyID x class (contiguous blocks in
% cfg order, asserted). Every non-analgesia column of the rebuilt table must
% equal the stored one exactly; only then is the analgesia column replaced.
%
% Files: data/datamat_base.mat, data/datamat_ica/datamat.mat, data/datamat.mat.
% Other variables in each file are carried over untouched.
%
% See also FIX_ATLAS2012_RATING_ORDER, BUILD_SUBJECT_TABLE, BUILD_BEHAVIORAL_MATRIX.

p = inputParser; addParameter(p,'DryRun',false,@islogical); parse(p,varargin{:});
dry = p.Results.DryRun;
ica_add_toolboxes;      % canlab_dataset class needed to read the rating files
cfg = nps_study_config();
FILES = {'data/datamat_base.mat','data/datamat_ica/datamat.mat','data/datamat.mat'};

BigDat_n = build_behavioral_matrix(cfg);
C = load(nps_path('outputs/coverage_fracsub.mat'),'nSubArm');   % written by build_dataframes step 2
nSubArm = C.nSubArm(:);

R = struct('file',{},'changed',{},'byStudy',{});
newA = [];
for f = 1:numel(FILES)
    fn = nps_path(FILES{f});
    S = load(fn); T = S.tbl2;
    if isfield(S,'signBy')
        assert(~strcmpi(S.signBy,'analgesia'), ...
            '%s was built with SignBy=analgesia: IC signs depend on behaviour, rerun run_ica', FILES{f});
    end

    % ---- intervention block per row (same rule as ws_roster) ----
    cls = repmat({''}, height(T), 1);
    for g = 1:numel(cfg.GRP), cls(T.(cfg.GRP{g})==1) = cfg.GRP(g); end
    % Block sizes come from the imaging run (StudyID x class cannot split study
    % 14's two Mindfulness arms); every row is then checked against cfg.
    iv = repelem((1:cfg.nInterv)', nSubArm);
    assert(numel(iv)==height(T), '%s: nSubArm sums to %d, table has %d rows', FILES{f}, numel(iv), height(T));
    assert(isequal(T.StudyID, cfg.StudyID(iv)) && ...
        isequal(cls, strrep(cfg.Group_labels(iv),'+','_')), ...
        '%s: rows are not contiguous intervention blocks in cfg order', FILES{f});
    nSub = nSubArm;

    % ---- signatures back into nSubjMax x 43 ----
    M = max(nSub); Sg = struct('NPS',nan(M,cfg.nInterv),'SIIPS',nan(M,cfg.nInterv));
    for j = 1:cfg.nInterv
        r = find(iv==j);
        Sg.NPS(1:numel(r),j) = T.NPS(r); Sg.SIIPS(1:numel(r),j) = T.SIIPS(r);
    end

    Tn = build_subject_table(cfg, BigDat_n, Sg, nSub, 'Verbose', f==1);
    for v = setdiff(Tn.Properties.VariableNames, {'analgesia'})
        assert(isequaln(Tn.(v{1}), T.(v{1})), '%s: rebuilt column %s differs from stored', FILES{f}, v{1});
    end
    a0 = T.analgesia; a1 = Tn.analgesia;
    if isempty(newA), newA = a1; else, assert(isequaln(newA,a1), 'files disagree on rebuilt analgesia'); end

    % ---- change report per study ----
    d = ~(a0==a1 | (isnan(a0)&isnan(a1)));
    us = unique(T.StudyID(d))';
    by = table('Size',[0 6],'VariableTypes',{'double','string','double','double','double','double'}, ...
        'VariableNames',{'StudyID','label','nChanged','nNowNaN','r_old_new','maxAbsDiff'});
    for s = us
        m = T.StudyID==s; mm = m & d; ok = m & isfinite(a0) & isfinite(a1);
        rr = NaN; if sum(ok)>2, rr = corr(a0(ok),a1(ok)); end
        by(end+1,:) = {s, string(T.StudyLabel(find(m,1))), sum(mm), sum(mm & isnan(a1) & ~isnan(a0)), ...
            rr, max(abs(a0(mm)-a1(mm)),[],'omitnan')}; %#ok<AGROW>
    end
    fprintf('\n[refresh] %s: %d rows change; NaN analgesia %d -> %d\n', FILES{f}, sum(d), ...
        sum(isnan(a0)), sum(isnan(a1)));
    if f==1, disp(by); end
    R(end+1) = struct('file',fn,'changed',sum(d),'byStudy',by); %#ok<AGROW>

    % ---- ICA diagnostics that use analgesia ----
    if isfield(S,'ic_align_behav')
        K = size(S.ica_A,2); rb0 = nan(K,1); rb1 = rb0; pb1 = rb0;
        for k = 1:K
            rb0(k) = corr(S.ica_A(:,k), a0, 'rows','complete');
            [rb1(k), pb1(k)] = corr(S.ica_A(:,k), a1, 'rows','complete');
        end
        assert(max(abs(rb0 - S.ic_align_behav)) < 1e-10, ...
            '%s: corr(ica_A, old analgesia) does not reproduce stored ic_align_behav', FILES{f});
        fprintf('[refresh]   ic_align_behav old -> new: %s\n', ...
            strjoin(arrayfun(@(a,b) sprintf('%+.3f>%+.3f',a,b), S.ic_align_behav, rb1, 'uni',0), ' '));
        S.ic_align_behav = rb1; S.p_behav = pb1;
    end

    if ~dry
        bdir = nps_path('data/Temp'); if ~exist(bdir,'dir'), mkdir(bdir); end
        [pth,nm] = fileparts(fn); [~,sub] = fileparts(pth);
        bk = fullfile(bdir, sprintf('%s_%s_pre_refresh_%s.mat', sub, nm, datestr(now,'yyyymmdd_HHMMSS'))); %#ok<TNOW1,DATST>
        assert(copyfile(fn, bk), 'backup failed: %s', bk);
        S.tbl2.analgesia = a1;
        save(fn, '-struct', 'S');
        fprintf('[refresh]   wrote %s (old copy %s)\n', fn, bk);
    end
end
if dry, fprintf('\n[refresh] DRY RUN -- nothing written\n'); end
end
