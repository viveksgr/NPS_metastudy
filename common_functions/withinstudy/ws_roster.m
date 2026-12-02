function RS = ws_roster(T, varargin)
% WS_ROSTER  The multi-arm (crossover) studies, their arm order and pairing status.
%
%   RS = ws_roster(T)
%   RS = ws_roster(T, 'IncludeUnverified', true)
%
% One element per multi-arm study found in tbl2 (any StudyID spanning >1 class).
% Every within-study analysis reads its rows from here, so the pairing decision
% is made ONCE and in one place.
%
% Fields
%   .study       StudyID
%   .paper       short name (from nps_study_config ColNames)
%   .from .to    class names, oriented so the switch is from -> to (see ORIENT)
%   .rowsFrom .rowsTo   tbl2 row indices, k-th entry of each = the same person
%                       IF .paired is true
%   .ivFrom .ivTo       intervention index (1..43) = contrastCells index
%   .n           subjects per arm (asserted balanced)
%   .paired      true when row k of both arms' IMAGES is verified to be the same person
%   .reliefOK    true when the arm's analgesia rows are matched to their own images
%                (false => keep this study out of anything that relates relief to
%                brain within subject)
%   .pairNote    why
%
% PAIRING STATUS (verified 2026-12-02 from the source objects, not assumed):
%   Habermann 2025, Woo 2017, Necka 2025 -- both arms are columns of ONE canlab
%       dataset, so row k is the same subject by construction.
%   Bingel 2011 -- arms come from two source folders, but both image lists are
%       r_bingel11_<ID>_..., IDs 02..28 in identical order.
%   Atlas 2012 -- IMAGES PAIRED; RELIEF WAS MIS-ORDERED, FIXED 2026-12-02.
%       Images: the placebo object lists s_r_atlas_remi<ID>_placebo-control in
%       alphabetical ID order (1022s1 ... 2333, 453, 855b, 975s1); the unnamed
%       remifentanil object matches the named per-subject maps
%       summarized_for_meta/atlas_remi<ID>pain_remi one-to-one in the SAME
%       alphabetical order (r .38-.87 vs best other <= .33), and datamat NPS
%       reproduces source-image NPS in stored order (r .98 / .97).
%       Relief: BOTH arms' ratings are in the for_param_model.mat `wh_subjs`
%       order (855b, 975s1, 1090s2, 1126, 1348, 1495, 453, ...): the placebo
%       rating equals HO+WO-HH-WH of that file in that order (r = 1.0000), and
%       the remifentanil canlab dataset carries those ids explicitly.
%       Zunhammer's own import (A_Import/import_studies/Atlas_et_al_2012.m)
%       attaches the same file's ratings to image folders BY NAME
%       (ismember(wh_subjs, subdir)), i.e. treats wh_subjs as identity. So
%       tbl2's Atlas analgesia sat on the wrong image rows in both arms (same
%       bug class as Kong 2009). FIXED at source by data_fixes/
%       fix_atlas2012_rating_order (both canlab datasets permuted to image order,
%       originals in <study>/_pre_fix_backup/) and propagated with
%       data_fixes/refresh_analgesia. reliefOK is now true; RELIEF_BAD stays as
%       the switch for any future case.
%
% ORIENT: from -> to is fixed by hand so a switch vector means the same thing
% in every study: placebo-type -> Remifentanil (2, 4); X -> Control (6, 8);
% Placebo -> Cognitive (15). Any study not listed falls back to GRP order.

p = inputParser;
addParameter(p,'IncludeUnverified',false,@islogical);
parse(p,varargin{:});

cfg = nps_study_config();
GRP = nps_group_names();
[~,gi] = max(T{:,GRP},[],2);
cls = GRP(gi); cls = cls(:);

% contrastCells/intervention blocks are contiguous in tbl2 in cfg order
% (checked: 0 of 43 blocks mismatch). Recover each row's intervention index.
iv = zeros(height(T),1);
for j = 1:cfg.nInterv
    m = T.StudyID==cfg.StudyID(j) & strcmp(cls, strrep(cfg.Group_labels{j},'+','_'));
    iv(m) = j;
end
assert(all(iv>0), 'ws_roster: %d rows matched no intervention block', sum(iv==0));

ORIENT = struct('paper',{'Atlas_2012','Bingel_2011','Habermann_2025','Woo_2017','Necka'}, ...
                'to',   {'Remifentanil','Remifentanil','Control','Control','Cognitive'});
VERIFIED   = {'Atlas_2012','Bingel_2011','Habermann_2025','Woo_2017','Necka'};
RELIEF_BAD = {};   % Atlas fixed 2026-12-02 (fix_atlas2012_rating_order)
NOTE = containers.Map( ...
    {'Atlas_2012','Bingel_2011','Habermann_2025','Woo_2017','Necka'}, ...
    {'verified: images alphabetical in both arms; relief re-ordered to match 2026-12-02', ...
     'verified: identical r_bingel11_<ID> order in both source objects', ...
     'verified: both arms from one canlab dataset', ...
     'verified: both arms from one canlab dataset', ...
     'verified: both arms from one canlab dataset'});

RS = struct('study',{},'paper',{},'from',{},'to',{},'rowsFrom',{},'rowsTo',{}, ...
            'ivFrom',{},'ivTo',{},'n',{},'paired',{},'reliefOK',{},'pairNote',{});
for s = unique(T.StudyID)'
    m = find(T.StudyID==s);
    c = unique(cls(m),'stable');
    if numel(c) < 2, continue; end
    assert(numel(c)==2, 'ws_roster: study %d has %d arms; only 2-arm designs handled', s, numel(c));

    nm = cfg.ColNames{iv(m(1))};
    tok = regexp(nm,'^([A-Za-z]+_\d{4}|Necka)','tokens','once'); paper = tok{1};
    k = find(strcmp({ORIENT.paper}, paper), 1);
    if ~isempty(k) && any(strcmp(c, ORIENT(k).to))
        to = ORIENT(k).to; from = c{~strcmp(c,to)};
    else
        cs = sort(c); from = cs{1}; to = cs{2};
    end
    rF = m(strcmp(cls(m),from)); rT = m(strcmp(cls(m),to));
    assert(numel(rF)==numel(rT), ...
        'ws_roster: study %d is unbalanced (%d vs %d) -- independent arms, not a crossover', ...
        s, numel(rF), numel(rT));

    ok = ismember(paper, VERIFIED);
    if isKey(NOTE,paper), note = NOTE(paper); else, note = 'UNKNOWN: not in the curated list'; end
    RS(end+1) = struct('study',s,'paper',paper,'from',from,'to',to, ...
        'rowsFrom',rF,'rowsTo',rT,'ivFrom',iv(rF(1)),'ivTo',iv(rT(1)), ...
        'n',numel(rF),'paired',ok || p.Results.IncludeUnverified, ...
        'reliefOK',~ismember(paper, RELIEF_BAD),'pairNote',note); %#ok<AGROW>
end
end
