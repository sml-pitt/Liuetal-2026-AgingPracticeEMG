%% Claude method
data_all = readtable("/Users/mac/Library/CloudStorage/OneDrive-UniversityofPittsburgh/SML/Projects/fNIR_Project/DataLocal/ResultsLocal/SecondaryAnalysis/DT/gaitSpeed_dataForR.csv");
%filter out speedwe
data = data_all(~ismember(data_all.withinLabel,'SpeedW3'),:);
data.btwLabel = categorical(data.btwLabel);
data.subjectId = categorical(data.subjectId);
data.withinLabel = categorical(data.withinLabel);
m = fitlme(data,'data ~ btwLabel * withinLabel + (1|subjectId)') %this matches R
tbl_anova = anova(m) %this starts to deviate from R 

anova(m,'Type','III')

% Locate rows by name — safer than hard-coded indices
idx_grp = strcmp(tbl_anova.Term, 'btwLabel');
idx_vis = strcmp(tbl_anova.Term, 'withinLabel');
idx_int = strcmp(tbl_anova.Term, 'btwLabel:withinLabel');

% Helper: eta2p from one row of an anova table
eta2p = @(tbl, idx) ...
    (tbl.FStat(idx) .* tbl.DF1(idx)) ./ ...
    (tbl.FStat(idx) .* tbl.DF1(idx) + tbl.DF2(idx));

eta2p_int   = eta2p(tbl_anova, idx_int);
eta2p_vis   = eta2p(tbl_anova, idx_vis);
eta2p_grp   = eta2p(tbl_anova, idx_grp);

f_eta2 = [eta2p_grp,eta2p_vis,eta2p_int] %this deviates from r because the F stats from the anova is different
%but if we run F_to_eta2(96.841,1,80) using Fstat DF1 and DF2 from
%tbl_anova output we get the same effect size

%% MES method
stats = mes2way(data.data,[double(data.btwLabel),double(data.withinLabel)],'partialeta2','isDep',[0 1])
stats.partialeta2 %btw, within, interaction
%This doesn't match f_eta2 from above, but it matches R output.

%% Fit different model's method
m_btw = fitlme(data,'data ~ btwLabel + (1|subjectId)') %this matches R
var_partial = nanvar(fitted(m))-nanvar(fitted(m_btw));
% partial effect size for effect of x2 on y
Eta2_btw =var_partial/(var_partial+nanvar(data.data - fitted(m)))

%this doesn't match any output
%Conclusion: the MES method seems to be the best and most consistent to get
%type III effect size for ANOVA


%% Example2 use unbalanced with missing data
data = readtable("/Users/mac/Library/CloudStorage/OneDrive-UniversityofPittsburgh/SML/Projects/fNIR_Project/DataLocal/EMG/emgEffectSizeTestData_sTAs.csv");
data.Group = categorical(data.Group);
data.Subject = categorical(data.Subject);
data.Visit = categorical(data.Visit);
lme_Re = fitlme(data,'Beta_Reactive ~ Group * Visit + (1|Subject)'); %so far match with R
anova(lme_Re)    

%use the MES package, first sort the data
data_sorted = sortrows(data,[2, 3]); %first sort group to be incremental order
%this method can't handle nan, so first remove them

stats = mes2way(data_sorted.Beta_Reactive,[double(data_sorted.Group),double(data_sorted.Visit)],'partialeta2','isDep',[0 1])
stats.partialeta2 %btw, within, interaction

anova(lme_Re,'dfmethod','satterthwaite')
%%
% ── Partial eta squared (replaces Cohen's d) ──────────────────────────
% η²p = (F × df_num) / (F × df_num + df_denom)
% Equivalent to SS_effect / (SS_effect + SS_residual), derived from
% the anova() table which exposes F, DF1, DF2 but not raw SS.

%create a fake perfectly balanced dataset
T_fakebalancednonnan = T;
T_fakebalancednonnan(ismember(T_fakebalancednonnan.Subject,categorical([5,6,28,38])),:) = [];
lme_Re = fitlme(T_fakebalancednonnan,'Beta_Reactive ~ Group * Visit');
tbl_re = anova(lme_Re);   % Type-3 ANOVA table for reactive model

% Locate rows by name — safer than hard-coded indices
idx_grp = strcmp(tbl_re.Term, 'Group');
idx_vis = strcmp(tbl_re.Term, 'Visit');
idx_int = strcmp(tbl_re.Term, 'Group:Visit');

% Helper: eta2p from one row of an anova table
eta2p = @(tbl, idx) ...
    (tbl.FStat(idx) .* tbl.DF1(idx)) ./ ...
    (tbl.FStat(idx) .* tbl.DF1(idx) + tbl.DF2(idx));

eta2p_int_Reactive(m)   = eta2p(tbl_re, idx_int);
eta2p_vis_Reactive(m)   = eta2p(tbl_re, idx_vis);
eta2p_grp_Reactive(m)   = eta2p(tbl_re, idx_grp);

f_eta2 = [eta2p_grp_Reactive(m),eta2p_vis_Reactive(m),eta2p_int_Reactive(m)]

%% Method 2 mes2way

T_sorted = sortrows(T_fakebalancednonnan,[2, 3]); %first sort group to be incremental order
stats = mes2way(T_sorted.Beta_Reactive,[double(T_sorted.Group),double(T_sorted.Visit)],'partialeta2','isDep',[0 1])
stats.partialeta2 %btw, within, interaction
%% Method 3
lme_re_vis = fitlme(T_fakebalancednonnan, 'Beta_Reactive ~ Visit');
var_partial = nanvar(fitted(lme_Re))-nanvar(fitted(lme_re_vis));
% partial effect size for effect of x2 on y
Eta2_v_re=var_partial/(var_partial+nanvar(T_fakebalancednonnan.Beta_Reactive - fitted(lme_Re)))

lme_re_grp = fitlme(T_fakebalancednonnan, 'Beta_Reactive ~ Group');
var_partial = nanvar(fitted(lme_Re))-nanvar(fitted(lme_re_grp));
% partial effect size for effect of x2 on y
Eta2_grp_re=var_partial/(var_partial+nanvar(T_fakebalancednonnan.Beta_Reactive - fitted(lme_Re)))

%%
rng(42);

%% ── Design ──────────────────────────────────────────────────────────────
nPerGroup = 6;          % subjects per group  (balanced!)
sigma_u   = 1.0;        % between-subject SD  (random intercept)
sigma_e   = 0.6;        % residual SD

% True cell means [Group x Visit]
cell_means = [5.0, 5.8;   % Group 1: Visit1, Visit2
              6.2, 7.5];  % Group 2: Visit1, Visit2

%% ── Generate data FROM a random-intercept model ─────────────────────────
% Subject random intercepts (compound symmetry guaranteed by construction)
u1 = randn(nPerGroup, 1) * sigma_u;   % Group 1 subjects
u2 = randn(nPerGroup, 1) * sigma_u;   % Group 2 subjects

% Each cell = cell mean + subject intercept + residual noise
% CRITICAL: same u within a subject across visits
y11 = cell_means(1,1) + u1 + randn(nPerGroup,1)*sigma_e;
y12 = cell_means(1,2) + u1 + randn(nPerGroup,1)*sigma_e;  % same u1
y21 = cell_means(2,1) + u2 + randn(nPerGroup,1)*sigma_e;
y22 = cell_means(2,2) + u2 + randn(nPerGroup,1)*sigma_e;  % same u2

%% ── Format 1: mes2way ────────────────────────────────────────────────────
% X must be stacked as contiguous cell blocks; subjects in the SAME ORDER
% within each level of factor 1 (Group) — that's how mes2way identifies
% repeated measures along factor 2 (Visit)
X_mes   = [y11; y12; y21; y22];
grp_mes = [repmat([1 1], nPerGroup, 1);    % Group 1, Visit 1
           repmat([1 2], nPerGroup, 1);    % Group 1, Visit 2
           repmat([2 1], nPerGroup, 1);    % Group 2, Visit 1
           repmat([2 2], nPerGroup, 1)];   % Group 2, Visit 2

% isDep=[0 1]: factor 1 (Group) between-subjects, factor 2 (Visit) within
stats_mes = mes2way(X_mes, grp_mes, 'partialeta2', ...
                    'isDep',  [0 1], ...
                    'fName', {'Group','Visit'});

%% ── Format 2: LME ────────────────────────────────────────────────────────
subj_col  = [repmat((1:nPerGroup)',           2, 1);   % Group 1 subjects x 2 visits
             repmat((nPerGroup+1:2*nPerGroup)', 2, 1)]; % Group 2 subjects x 2 visits
group_col = [ones(2*nPerGroup, 1); 2*ones(2*nPerGroup, 1)];
visit_col = [ones(nPerGroup,1); 2*ones(nPerGroup,1); ...
             ones(nPerGroup,1); 2*ones(nPerGroup,1)];
y_col     = [y11; y12; y21; y22];

T = table(categorical(subj_col), categorical(group_col), ...
          categorical(visit_col), y_col, ...
          'VariableNames', {'Subject','Group','Visit','Beta'});

lme = fitlme(T, 'Beta ~ Group * Visit + (1|Subject)');
tbl = anova(lme);

% Partial eta squared via F and df
idx_grp = strcmp(tbl.Term, 'Group');
idx_vis = strcmp(tbl.Term, 'Visit');
idx_int = strcmp(tbl.Term, 'Group:Visit');
eta2p   = @(idx) (tbl.FStat(idx)*tbl.DF1(idx)) / ...
                 (tbl.FStat(idx)*tbl.DF1(idx) + tbl.DF2(idx));

%% ── Compare ──────────────────────────────────────────────────────────────
fprintf('\n%-14s %10s %10s %12s\n','Effect','mes2way','LME','Difference');
fprintf('%s\n', repmat('-',1,48));
effects   = {'Group','Visit','Group:Visit'};
mes_vals  = stats_mes.partialeta2(1:3);
lme_vals  = [eta2p(idx_grp); eta2p(idx_vis); eta2p(idx_int)];
for k = 1:3
    fprintf('%-14s %10.6f %10.6f %12.2e\n', ...
            effects{k}, mes_vals(k), lme_vals(k), mes_vals(k)-lme_vals(k));
end
