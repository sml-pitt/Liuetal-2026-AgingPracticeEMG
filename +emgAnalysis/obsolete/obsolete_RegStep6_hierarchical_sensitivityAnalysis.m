%% COMPREHENSIVE SENSITIVITY ANALYSIS
% Evaluates robustness of the PRIMARY analysis (OLS Stage 1, unweighted Stage 2)
% against four analytic alternatives.
%
% ┌───────────────────────────────────────────────────────────────────────┐
% │  PRIMARY    Two-stage │ OLS Stage 1     │ Unweighted Stage 2          │
% │  SENS 1     Two-stage │ Ridge Stage 1   │ Unweighted Stage 2          │
% │  SENS 2     Two-stage │ Ridge Stage 1   │ NW-weighted Stage 2         │
% │  SENS 3     Two-stage │ Ridge Stage 1   │ R²-penalised Stage 2        │
% │  SENS 4     Single-stage LME (no decomposition)                       │
% └───────────────────────────────────────────────────────────────────────┘
%
% Each sensitivity produces:
%   • Identical FDR-corrected result tables
%   • Per-muscle concordance with primary (sign, significance, Spearman rho)
%   • Scatter plot: primary vs sensitivity estimates
%   • Change-category summary (both_sig / both_NS / sig→NS / NS→sig / sign_flip)
%
% REQUIRES workspace from Step4_2_Primary_runHierarchicalLME.m:
%   dataTblAll, subs, group, visits, commonMuscles
%   nSubjects, nVisits, nTimePoints, nMuscles, alpha, vif_threshold
%   all_betas_Reactive, all_betas_Contextual, all_betas_int
%   all_se_Reactive, all_se_Contextual, all_r_squared
%   est_int_Reactive, fdr_int_Reactive, etc. (primary Stage 2 results)
%   grpLabels, visLabels, resDir, assumpCheckDir, saveResAndFigure
%
% NOTE: High-VIF exclusion sensitivity is in Step4_2 (built-in sensitivity).

fprintf('\n');
fprintf('##########################################################\n');
fprintf('#       COMPREHENSIVE SENSITIVITY ANALYSIS               #\n');
fprintf('#  Primary: OLS / Unweighted                             #\n');
fprintf('#  Sens 1:  Ridge / Unweighted                           #\n');
fprintf('#  Sens 2:  Ridge / NW-Weighted                          #\n');
fprintf('#  Sens 3:  Ridge / R²-Penalised                         #\n');
fprintf('#  Sens 4:  Single-stage LME                             #\n');
fprintf('##########################################################\n');

%% ========== SECTION 0: RIDGE REGRESSION (Stage 1 for Sens 1–3) ==========
% Ridge was the primary in earlier pipeline versions; now it is the sensitivity.
% GCV lambda selection and back-transformation follow the same approach
% formerly in Step4_2 Stage 1.

fprintf('\n==========================================================\n');
fprintf('  SECTION 0: Computing Ridge Stage 1 Betas\n');
fprintf('  (GCV lambda selection per subject × visit × muscle)\n');
fprintf('==========================================================\n');

lambda_grid = logspace(-4,4,100);

all_betas_Re_ridge   = nan(nSubjects,nVisits,nMuscles);
all_betas_Co_ridge   = nan(nSubjects,nVisits,nMuscles);
all_betas_int_ridge  = nan(nSubjects,nVisits,nMuscles);
all_lambda           = nan(nSubjects,nVisits,nMuscles);

for m = 1:nMuscles
    fprintf('  Ridge Stage 1: Muscle %d / %d\n',m,nMuscles);
    for s = 1:nSubjects
        for v = 1:nVisits
            curd  = dataTblAll(dataTblAll.SubID == subs(s) & ...
                    dataTblAll.visitFormatted == visits(v) & ...
                    dataTblAll.muscleNameOnly == commonMuscles(m),:);
            y_sv  = curd.EarlyAda;
            re_sv = curd.Reactive;
            co_sv = curd.Contextual;

            if isempty(re_sv)||isempty(co_sv)||all(isnan(re_sv))|| ...
               all(isnan(co_sv))||isempty(y_sv)||all(isnan(y_sv)); continue; end

            n       = length(y_sv);
            y_mean  = mean(y_sv,'omitnan');
            re_mean = mean(re_sv,'omitnan'); re_sd = std(re_sv,'omitnan');
            co_mean = mean(co_sv,'omitnan'); co_sd = std(co_sv,'omitnan');
            if re_sd < eps, re_sd=1; end
            if co_sd < eps, co_sd=1; end

            y_c  = y_sv - y_mean;
            re_z = (re_sv - re_mean)/re_sd;
            co_z = (co_sv - co_mean)/co_sd;
            Xz   = [re_z, co_z];
            XtX  = Xz'*Xz;
            Xty  = Xz'*y_c;
            I_p  = eye(2);

            % GCV lambda selection
            gcv_scores = inf(size(lambda_grid));
            for li = 1:length(lambda_grid)
                lam = lambda_grid(li);
                H   = Xz*((XtX + lam*I_p)\Xz');
                yhat_lam = H*y_c;
                denom    = (1 - trace(H)/n)^2;
                if denom > 1e-10
                    gcv_scores(li) = mean((y_c - yhat_lam).^2,'omitnan') / denom;
                end
            end
            [~,best_idx]  = min(gcv_scores);
            lam_opt       = lambda_grid(best_idx);
            all_lambda(s,v,m) = lam_opt;

            % Ridge fit (standardised space, back-transform)
            b_z = (XtX + lam_opt*I_p)\Xty;
            all_betas_Re_ridge(s,v,m)  = b_z(1)/re_sd;
            all_betas_Co_ridge(s,v,m)  = b_z(2)/co_sd;
            all_betas_int_ridge(s,v,m) = y_mean ...
                - all_betas_Re_ridge(s,v,m)*re_mean ...
                - all_betas_Co_ridge(s,v,m)*co_mean;
        end
    end
end

fprintf('  Ridge Stage 1 complete.\n');
fprintf('  Median lambda: %.4f  (range [%.4f, %.4f])\n', ...
    median(all_lambda(:),'omitnan'), min(all_lambda(:)), max(all_lambda(:)));

% Lambda distribution figure
if saveResAndFigure
    f_lam = figure('Name','Ridge Lambda Distribution','Position',[100 100 500 350]);
    histogram(log10(all_lambda(:)),30);
    xlabel('Log_{10} Ridge \lambda'); ylabel('Count');
    title('GCV-optimal Ridge \lambda across subjects × visits × muscles');
    saveas(f_lam,[assumpCheckDir 'sens_ridge_lambda_distribution.png']);
end

%% ── Helper: run Stage 2 LME on a beta array ──────────────────────────────
% Used by every sensitivity below to avoid code duplication.
% Returns [est_int_Re, p_int_Re, est_vis_Re, p_vis_Re, est_grp_Re, p_grp_Re]
%         ... and same for Contextual.
% Accepts optional per-row weights (W_Re, W_Co) as nSubjects×nVisits arrays.

function results = run_stage2(betas_Re, betas_Co, group, nSubjects, nVisits, nMuscles, weights_Re, weights_Co)
    % betas_Re / betas_Co : [nSubjects × nVisits × nMuscles]
    % weights_*           : [nSubjects × nVisits × nMuscles] or empty (unweighted)
    weighted = nargin >= 7 && ~isempty(weights_Re);

    results.est_int_Re = nan(nMuscles,1); results.p_int_Re = nan(nMuscles,1);
    results.est_int_Co = nan(nMuscles,1); results.p_int_Co = nan(nMuscles,1);
    results.est_vis_Re = nan(nMuscles,1); results.p_vis_Re = nan(nMuscles,1);
    results.est_vis_Co = nan(nMuscles,1); results.p_vis_Co = nan(nMuscles,1);
    results.est_grp_Re = nan(nMuscles,1); results.p_grp_Re = nan(nMuscles,1);
    results.est_grp_Co = nan(nMuscles,1); results.p_grp_Co = nan(nMuscles,1);

    for m = 1:nMuscles
        subj_col=[]; grp_col=[]; vis_col=[]; b_re=[]; b_co=[]; w_re=[]; w_co=[];
        for s = 1:nSubjects
            for v = 1:nVisits
                subj_col=[subj_col;s]; grp_col=[grp_col;group(s)]; vis_col=[vis_col;v];
                b_re=[b_re; betas_Re(s,v,m)];
                b_co=[b_co; betas_Co(s,v,m)];
                if weighted
                    w_re=[w_re; weights_Re(s,v,m)];
                    w_co=[w_co; weights_Co(s,v,m)];
                end
            end
        end

        T = table(categorical(subj_col), categorical(grp_col), categorical(vis_col), ...
            b_re, b_co, 'VariableNames',{'Subject','Group','Visit','Beta_Reactive','Beta_Contextual'});

        try
            if weighted
                w_re_n = w_re / mean(w_re,'omitnan');
                w_co_n = w_co / mean(w_co,'omitnan');
                T.W_Re = w_re_n; T.W_Co = w_co_n;
                lme_re = fitlme(T,'Beta_Reactive   ~ Group*Visit + (1|Subject)','Weights',T.W_Re);
                lme_co = fitlme(T,'Beta_Contextual ~ Group*Visit + (1|Subject)','Weights',T.W_Co);
            else
                lme_re = fitlme(T,'Beta_Reactive   ~ Group*Visit + (1|Subject)');
                lme_co = fitlme(T,'Beta_Contextual ~ Group*Visit + (1|Subject)');
            end
            [~,~,st_re] = fixedEffects(lme_re);
            [~,~,st_co] = fixedEffects(lme_co);

            results.est_int_Re(m) = st_re.Estimate(4); results.p_int_Re(m) = st_re.pValue(4);
            results.est_int_Co(m) = st_co.Estimate(4); results.p_int_Co(m) = st_co.pValue(4);
            results.est_vis_Re(m) = st_re.Estimate(3); results.p_vis_Re(m) = st_re.pValue(3);
            results.est_vis_Co(m) = st_co.Estimate(3); results.p_vis_Co(m) = st_co.pValue(3);
            results.est_grp_Re(m) = st_re.Estimate(2); results.p_grp_Re(m) = st_re.pValue(2);
            results.est_grp_Co(m) = st_co.Estimate(2); results.p_grp_Co(m) = st_co.pValue(2);
        catch ME
            fprintf('  [Stage2 helper] Muscle %d failed: %s\n',m,ME.message);
        end
    end
end

%% ── Helper: apply BH-FDR and attach to results struct ────────────────────
function res = apply_fdr(res, alpha, nMuscles)
    res.fdr_int = bh_fdr_local([res.p_int_Re; res.p_int_Co], alpha);
    res.fdr_vis = bh_fdr_local([res.p_vis_Re; res.p_vis_Co], alpha);
    res.fdr_grp = bh_fdr_local([res.p_grp_Re; res.p_grp_Co], alpha);

    res.fdr_int_Re = subset_fdr_local(res.fdr_int, 1:nMuscles);
    res.fdr_int_Co = subset_fdr_local(res.fdr_int, (nMuscles+1):2*nMuscles);
    res.fdr_vis_Re = subset_fdr_local(res.fdr_vis, 1:nMuscles);
    res.fdr_vis_Co = subset_fdr_local(res.fdr_vis, (nMuscles+1):2*nMuscles);
    res.fdr_grp_Re = subset_fdr_local(res.fdr_grp, 1:nMuscles);
    res.fdr_grp_Co = subset_fdr_local(res.fdr_grp, (nMuscles+1):2*nMuscles);
end

%% ── Package primary as a results struct (reference for comparisons) ───────
primary.name = 'Primary: OLS / Unwt';
primary.est_int_Re = est_int_Reactive;   primary.p_int_Re = p_int_Reactive;
primary.est_int_Co = est_int_Contextual; primary.p_int_Co = p_int_Contextual;
primary.est_vis_Re = est_vis_Reactive;   primary.p_vis_Re = p_vis_Reactive;
primary.est_vis_Co = est_vis_Contextual; primary.p_vis_Co = p_vis_Contextual;
primary.est_grp_Re = est_grp_Reactive;   primary.p_grp_Re = p_grp_Reactive;
primary.est_grp_Co = est_grp_Contextual; primary.p_grp_Co = p_grp_Contextual;
primary.fdr_int_Re = fdr_int_Reactive;   primary.fdr_int_Co = fdr_int_Contextual;
primary.fdr_vis_Re = fdr_vis_Reactive;   primary.fdr_vis_Co = fdr_vis_Contextual;
primary.fdr_grp_Re = fdr_grp_Reactive;   primary.fdr_grp_Co = fdr_grp_Contextual;

%% ========== SENSITIVITY 1: RIDGE vs OLS (both unweighted Stage 2) ==========
% Question: Does regularisation in Stage 1 change Stage 2 conclusions?
% Ridge shrinks collinear betas; if sign/significance change, Stage 1 estimation
% matters for downstream inference.

fprintf('\n==========================================================\n');
fprintf('  SENSITIVITY 1: Ridge (Stage 1) vs OLS, both Unwt Stage 2\n');
fprintf('==========================================================\n');

s1 = run_stage2(all_betas_Re_ridge, all_betas_Co_ridge, group, nSubjects, nVisits, nMuscles, [], []);
s1.name = 'Sens 1: Ridge / Unwt';
s1 = apply_fdr(s1, alpha, nMuscles);

fprintf('  Sensitivity 1 complete.\n');
print_sens_summary(s1, primary, 'Sensitivity 1: Ridge vs OLS', nMuscles, commonMuscles, grpLabels, visLabels);

%% ── Check: does ridge shrink more for high-VIF muscles? ──────────────────
fprintf('\n--- Sens 1 — Ridge shrinkage vs VIF ---\n');
med_vif_per_muscle = nan(nMuscles,1);
delta_Re_per_muscle = nan(nMuscles,1);
delta_Co_per_muscle = nan(nMuscles,1);
for m = 1:nMuscles
    med_vif_per_muscle(m) = median(all_vif(:,1,m),'omitnan');
    delta_Re_per_muscle(m) = mean(abs(all_betas_Reactive(:,:,m) - all_betas_Re_ridge(:,:,m)),'all','omitnan');
    delta_Co_per_muscle(m) = mean(abs(all_betas_Contextual(:,:,m) - all_betas_Co_ridge(:,:,m)),'all','omitnan');
end
rho_vif_Re = corr(med_vif_per_muscle, delta_Re_per_muscle,'rows','complete');
rho_vif_Co = corr(med_vif_per_muscle, delta_Co_per_muscle,'rows','complete');
fprintf('  Corr(medVIF, |OLS-Ridge|): Reactive=%.3f, Contextual=%.3f\n', rho_vif_Re, rho_vif_Co);
fprintf('  Positive => ridge shrinks more for high-VIF muscles (expected)\n');

%% ========== SENSITIVITY 2: RIDGE + NW-WEIGHTED Stage 2 vs PRIMARY ==========
% Question: Does weighting Stage 2 by inverse precision (NW-corrected SEs)
% change conclusions vs the primary?
% Weights = 1/SE², where SE comes from OLS NW correction (from Step4_2 workspace).
% This downweights subjects whose Stage 1 betas had high serial-correlation inflation.

fprintf('\n==========================================================\n');
fprintf('  SENSITIVITY 2: Ridge + NW-Weighted Stage 2 vs Primary\n');
fprintf('==========================================================\n');

% Inverse-variance weights derived from NW-corrected OLS SEs (Step4_2 workspace)
w_nw_Re = 1 ./ (all_se_Reactive.^2  + eps);
w_nw_Co = 1 ./ (all_se_Contextual.^2 + eps);

% Check if SE-derived weights differ systematically by Group × Visit
fprintf('--- NW weight balance (Group × Visit) ---\n');
for g = 1:2
    for v = 1:2
        fprintf('  %s %s: median weight Re=%.2f, Co=%.2f\n', ...
            grpLabels{g},visLabels{v}, ...
            median(w_nw_Re(group==g,v,:),'all','omitnan'), ...
            median(w_nw_Co(group==g,v,:),'all','omitnan'));
    end
end
% Formal test: does NW weight differ by condition?
w_long=[]; grp_w=[]; vis_w=[]; subj_w=[];
for m = 1:nMuscles
    for s = 1:nSubjects
        for v = 1:nVisits
            if ~isnan(w_nw_Re(s,v,m))
                w_long=[w_long; w_nw_Re(s,v,m)]; grp_w=[grp_w; group(s)];
                vis_w=[vis_w; v]; subj_w=[subj_w; s];
            end
        end
    end
end
T_w = table(categorical(subj_w),categorical(grp_w),categorical(vis_w),w_long, ...
    'VariableNames',{'Subject','Group','Visit','Weight'});
lme_w = fitlme(T_w,'Weight ~ Group * Visit + (1|Subject)');
[~,~,st_w] = fixedEffects(lme_w);
fprintf('  NW weight ~ Group*Visit: Group p=%.4f, Visit p=%.4f, GxV p=%.4f\n', ...
    st_w.pValue(2),st_w.pValue(3),st_w.pValue(4));
if any(st_w.pValue(2:4) < 0.05)
    fprintf('  ** WARNING: NW weights differ by condition — weighted estimates may be biased. **\n');
else
    fprintf('  Weights balanced across conditions — weighting is valid.\n');
end

s2 = run_stage2(all_betas_Re_ridge, all_betas_Co_ridge, group, nSubjects, nVisits, nMuscles, w_nw_Re, w_nw_Co);
s2.name = 'Sens 2: Ridge / NW-Wt';
s2 = apply_fdr(s2, alpha, nMuscles);

fprintf('  Sensitivity 2 complete.\n');
print_sens_summary(s2, primary, 'Sensitivity 2: Ridge+NW-Wt vs Primary', nMuscles, commonMuscles, grpLabels, visLabels);

%% ========== SENSITIVITY 3: RIDGE + R²-PENALISED Stage 2 vs PRIMARY ==========
% Question: Does additionally downweighting poorly-fit Stage 1 models change
% conclusions? R²-penalised weight = R² / SE², so both fit quality and
% precision are considered.
% CAVEAT: If R² differs by Group × Visit, this weighting introduces selection
% bias (better-fit conditions gain more influence).

fprintf('\n==========================================================\n');
fprintf('  SENSITIVITY 3: Ridge + R²-Penalised Stage 2 vs Primary\n');
fprintf('==========================================================\n');

% Check R² balance across conditions
fprintf('--- R² balance (Group × Visit) ---\n');
for g = 1:2
    for v = 1:2
        r2_cell = all_r_squared(group==g,v,:);
        fprintf('  %s %s: mean R²=%.3f (SD=%.3f)\n', ...
            grpLabels{g},visLabels{v}, ...
            mean(r2_cell(:),'omitnan'),std(r2_cell(:),'omitnan'));
    end
end

r2_long=[]; grp_r2=[]; vis_r2=[]; subj_r2=[];
for m = 1:nMuscles
    for s = 1:nSubjects
        for v = 1:nVisits
            r2_long=[r2_long; all_r_squared(s,v,m)];
            grp_r2=[grp_r2; group(s)]; vis_r2=[vis_r2; v]; subj_r2=[subj_r2; s];
        end
    end
end
T_r2 = table(categorical(subj_r2),categorical(grp_r2),categorical(vis_r2),r2_long, ...
    'VariableNames',{'Subject','Group','Visit','R2'});
lme_r2 = fitlme(T_r2,'R2 ~ Group * Visit + (1|Subject)');
[~,~,st_r2] = fixedEffects(lme_r2);
fprintf('  R² ~ Group*Visit: Group p=%.4f, Visit p=%.4f, GxV p=%.4f\n', ...
    st_r2.pValue(2),st_r2.pValue(3),st_r2.pValue(4));
if any(st_r2.pValue(2:4) < 0.05)
    fprintf('  ** WARNING: R² differs by condition — R²-penalised weights may be biased. **\n');
    fprintf('     Interpret Sensitivity 3 results cautiously.\n');
else
    fprintf('  R² balanced across conditions — R²-penalised weighting is valid.\n');
end

% Also report corr(R², |d_interaction|) — sanity check direction
med_r2_per_muscle = nan(nMuscles,1);
for m = 1:nMuscles
    med_r2_per_muscle(m) = median(all_r_squared(:,:,m),'all','omitnan');
end
r_r2_d_Re = corr(med_r2_per_muscle, abs(d_int_Reactive),'rows','complete');
r_r2_d_Co = corr(med_r2_per_muscle, abs(d_int_Contextual),'rows','complete');
fprintf('  Corr(medR², |d_int|): Reactive=%.3f, Contextual=%.3f\n', r_r2_d_Re, r_r2_d_Co);
fprintf('  Positive = larger effects in better-fit muscles (reassuring)\n');
fprintf('  Negative = larger effects in poorly-fit muscles (concerning)\n');

% R²-penalised weights
w_r2_Re = nan(nSubjects,nVisits,nMuscles);
w_r2_Co = nan(nSubjects,nVisits,nMuscles);
for s = 1:nSubjects
    for v = 1:nVisits
        for m = 1:nMuscles
            r2_sv = max(all_r_squared(s,v,m), 0.01);
            w_r2_Re(s,v,m) = r2_sv / (all_se_Reactive(s,v,m)^2   + eps);
            w_r2_Co(s,v,m) = r2_sv / (all_se_Contextual(s,v,m)^2 + eps);
        end
    end
end

s3 = run_stage2(all_betas_Re_ridge, all_betas_Co_ridge, group, nSubjects, nVisits, nMuscles, w_r2_Re, w_r2_Co);
s3.name = 'Sens 3: Ridge / R²-Wt';
s3 = apply_fdr(s3, alpha, nMuscles);

fprintf('  Sensitivity 3 complete.\n');
print_sens_summary(s3, primary, 'Sensitivity 3: Ridge+R²Wt vs Primary', nMuscles, commonMuscles, grpLabels, visLabels);

%% ========== SENSITIVITY 4: SINGLE-STAGE LME ==========
% Question: Does bypassing the two-stage decomposition (fitting the full
% interaction model in one step on time-series data) change conclusions?
% Model: EarlyAda ~ Reactive*Group*Visit + Contextual*Group*Visit + (1|Subject)
% Note: this model treats time-points as pseudo-replication — it conflates
% within-subject variance structures. Use as a confirmatory sanity check.

fprintf('\n==========================================================\n');
fprintf('  SENSITIVITY 4: Single-stage LME vs Primary\n');
fprintf('  EarlyAda ~ Re*Grp*Vis + Co*Grp*Vis + (1|Subject)\n');
fprintf('==========================================================\n');

s4.name = 'Sens 4: Single-stage';
s4.est_int_Re = nan(nMuscles,1); s4.p_int_Re = nan(nMuscles,1);
s4.est_int_Co = nan(nMuscles,1); s4.p_int_Co = nan(nMuscles,1);
s4.est_vis_Re = nan(nMuscles,1); s4.p_vis_Re = nan(nMuscles,1);
s4.est_vis_Co = nan(nMuscles,1); s4.p_vis_Co = nan(nMuscles,1);
s4.est_grp_Re = nan(nMuscles,1); s4.p_grp_Re = nan(nMuscles,1);
s4.est_grp_Co = nan(nMuscles,1); s4.p_grp_Co = nan(nMuscles,1);

for m = 1:nMuscles
    fprintf('  Single-stage: Muscle %d / %d\n',m,nMuscles);

    subj_col=[]; grp_col=[]; vis_col=[];
    ea_col=[]; re_col=[]; co_col=[];

    for s = 1:nSubjects
        for v = 1:nVisits
            curd  = dataTblAll(dataTblAll.SubID == subs(s) & ...
                    dataTblAll.visitFormatted == visits(v) & ...
                    dataTblAll.muscleNameOnly == commonMuscles(m),:);
            nT    = height(curd);
            subj_col = [subj_col; repmat(s,nT,1)];
            grp_col  = [grp_col;  repmat(group(s),nT,1)];
            vis_col  = [vis_col;  repmat(v,nT,1)];
            ea_col   = [ea_col;  curd.EarlyAda];
            re_col   = [re_col;  curd.Reactive];
            co_col   = [co_col;  curd.Contextual];
        end
    end

    T_d = table(ea_col, re_col, co_col, ...
        categorical(grp_col), categorical(vis_col), categorical(subj_col), ...
        'VariableNames',{'EarlyAda','Reactive','Contextual','Group','Visit','Subject'});

    try
        lme_d = fitlme(T_d, ...
            'EarlyAda ~ Reactive*Group*Visit + Contextual*Group*Visit + (1|Subject)');
        fe_names = lme_d.CoefficientNames;
        [~,~,st_d] = fixedEffects(lme_d);

        % Extract three-way interaction terms (Re/Co × Group × Visit)
        % and two-way terms for visit and group main effects
        idx_Re_int = find(contains(fe_names,'Reactive')   & contains(fe_names,'Group') & contains(fe_names,'Visit'));
        idx_Co_int = find(contains(fe_names,'Contextual') & contains(fe_names,'Group') & contains(fe_names,'Visit'));
        idx_Re_vis = find(contains(fe_names,'Reactive')   & contains(fe_names,'Visit') & ~contains(fe_names,'Group'));
        idx_Co_vis = find(contains(fe_names,'Contextual') & contains(fe_names,'Visit') & ~contains(fe_names,'Group'));
        idx_Re_grp = find(contains(fe_names,'Reactive')   & contains(fe_names,'Group') & ~contains(fe_names,'Visit'));
        idx_Co_grp = find(contains(fe_names,'Contextual') & contains(fe_names,'Group') & ~contains(fe_names,'Visit'));

        if ~isempty(idx_Re_int); s4.est_int_Re(m)=st_d.Estimate(idx_Re_int(1)); s4.p_int_Re(m)=st_d.pValue(idx_Re_int(1)); end
        if ~isempty(idx_Co_int); s4.est_int_Co(m)=st_d.Estimate(idx_Co_int(1)); s4.p_int_Co(m)=st_d.pValue(idx_Co_int(1)); end
        if ~isempty(idx_Re_vis); s4.est_vis_Re(m)=st_d.Estimate(idx_Re_vis(1)); s4.p_vis_Re(m)=st_d.pValue(idx_Re_vis(1)); end
        if ~isempty(idx_Co_vis); s4.est_vis_Co(m)=st_d.Estimate(idx_Co_vis(1)); s4.p_vis_Co(m)=st_d.pValue(idx_Co_vis(1)); end
        if ~isempty(idx_Re_grp); s4.est_grp_Re(m)=st_d.Estimate(idx_Re_grp(1)); s4.p_grp_Re(m)=st_d.pValue(idx_Re_grp(1)); end
        if ~isempty(idx_Co_grp); s4.est_grp_Co(m)=st_d.Estimate(idx_Co_grp(1)); s4.p_grp_Co(m)=st_d.pValue(idx_Co_grp(1)); end
    catch ME
        fprintf('  [Sens4] Muscle %d failed: %s\n',m,ME.message);
    end
end

s4 = apply_fdr(s4, alpha, nMuscles);
fprintf('  Sensitivity 4 complete.\n');
print_sens_summary(s4, primary, 'Sensitivity 4: Single-stage vs Primary', nMuscles, commonMuscles, grpLabels, visLabels);

%% ========== GLOBAL CONCORDANCE TABLE ==========
fprintf('\n==========================================================\n');
fprintf('  GLOBAL CONCORDANCE — ALL SENSITIVITIES vs PRIMARY\n');
fprintf('==========================================================\n');

sens_list   = {s1, s2, s3, s4};
eff_names   = {'Interaction','Visit','Group'};
eff_Re      = {'est_int_Re','est_vis_Re','est_grp_Re'};
eff_Co      = {'est_int_Co','est_vis_Co','est_grp_Co'};
fdr_Re_prim = {primary.fdr_int_Re, primary.fdr_vis_Re, primary.fdr_grp_Re};
fdr_Co_prim = {primary.fdr_int_Co, primary.fdr_vis_Co, primary.fdr_grp_Co};
fdr_Re_flds = {'fdr_int_Re','fdr_vis_Re','fdr_grp_Re'};
fdr_Co_flds = {'fdr_int_Co','fdr_vis_Co','fdr_grp_Co'};

fprintf('\n%-32s  %-14s  %-10s %-10s %-10s %-10s %-10s %-10s\n', ...
    'Sensitivity','Effect', ...
    'SignRe','SigRe','rhoRe','SignCo','SigCo','rhoCo');
fprintf('%s\n',repmat('-',1,110));

concordance_summary = table();
row_idx = 0;
for si = 1:4
    sn = sens_list{si};
    for e = 1:3
        pR_e = primary.(eff_Re{e}); pC_e = primary.(eff_Co{e});
        sR_e = sn.(eff_Re{e});      sC_e = sn.(eff_Co{e});
        fp_Re = fdr_Re_prim{e};     fp_Co = fdr_Co_prim{e};
        fs_Re = sn.(fdr_Re_flds{e}); fs_Co = sn.(fdr_Co_flds{e});

        sign_re = sum(sign(pR_e) == sign(sR_e));
        sign_co = sum(sign(pC_e) == sign(sC_e));
        sig_re  = sum(fp_Re.sig == fs_Re.sig);
        sig_co  = sum(fp_Co.sig == fs_Co.sig);
        rho_re  = corr(pR_e, sR_e, 'type','Spearman','rows','complete');
        rho_co  = corr(pC_e, sC_e, 'type','Spearman','rows','complete');

        fprintf('%-32s  %-14s  %2d/%-7d %2d/%-7d %+.3f    %2d/%-7d %2d/%-7d %+.3f\n', ...
            sn.name, eff_names{e}, ...
            sign_re,nMuscles, sig_re,nMuscles, rho_re, ...
            sign_co,nMuscles, sig_co,nMuscles, rho_co);

        row_idx = row_idx + 1;
        concordance_summary(row_idx,:) = table( ...
            {sn.name},{eff_names{e}}, ...
            sign_re, sig_re, rho_re, sign_co, sig_co, rho_co, ...
            'VariableNames',{'Sensitivity','Effect', ...
            'SignAgree_Re','SigAgree_Re','SpRho_Re', ...
            'SignAgree_Co','SigAgree_Co','SpRho_Co'});
    end
    fprintf('%s\n',repmat('·',1,110));
end

if saveResAndFigure
    writetable(concordance_summary,[assumpCheckDir 'sens_global_concordance.xlsx']);
end

%% ── Overall robustness rating ────────────────────────────────────────────
all_sign_rates = [concordance_summary.SignAgree_Re; concordance_summary.SignAgree_Co] / nMuscles;
global_sign    = mean(all_sign_rates,'omitnan');

% Separate two-stage variants (Sens 1–3) from single-stage (Sens 4)
ts_rows  = concordance_summary.Sensitivity ~= "Sens 4: Single-stage";
ts_sign  = mean([concordance_summary.SignAgree_Re(ts_rows); concordance_summary.SignAgree_Co(ts_rows)],'omitnan') / nMuscles;

if     global_sign >= 0.85; rob_label = 'ROBUST';           rob_interp = 'Conclusions do not depend on Stage 1 estimator, Stage 2 weights, or model architecture.';
elseif global_sign >= 0.70; rob_label = 'MODERATELY ROBUST'; rob_interp = 'Broadly consistent with some muscle-level discrepancies. Note discordant muscles.';
else;                        rob_label = 'FRAGILE';           rob_interp = 'Results depend on analytic choices. Report only muscles concordant across all approaches.';
end

fprintf('\n--- GLOBAL ROBUSTNESS ASSESSMENT ---\n');
fprintf('  Overall sign concordance (all pairs):      %.0f%%\n', global_sign*100);
fprintf('  Two-stage variant concordance (Sens 1–3):  %.0f%%\n', ts_sign*100);
fprintf('  Assessment: %s\n', rob_label);
fprintf('\n  %s\n', rob_interp);
fprintf('\n  Recommended reporting language:\n');
fprintf('  "Primary results (OLS Stage 1, unweighted Stage 2) were corroborated by\n');
fprintf('   sensitivity analyses substituting ridge regression at Stage 1 (Sensitivity 1),\n');
fprintf('   adding inverse-variance (Sensitivity 2) and R²-penalised (Sensitivity 3)\n');
fprintf('   weighting at Stage 2, and a confirmatory single-stage LME (Sensitivity 4),\n');
fprintf('   achieving %.0f%% sign concordance overall and %.0f%% among two-stage variants."\n', ...
    global_sign*100, ts_sign*100);

%% ========== DISCORDANCE DETAIL TABLE ==========
fprintf('\n==========================================================\n');
fprintf('  PER-MUSCLE DISCORDANCE DETAIL\n');
fprintf('==========================================================\n');

disc_rows = {};
for si = 1:4
    sn = sens_list{si};
    for e = 1:3
        pR_e = primary.(eff_Re{e});   pC_e = primary.(eff_Co{e});
        sR_e = sn.(eff_Re{e});        sC_e = sn.(eff_Co{e});
        fp_Re = fdr_Re_prim{e};       fp_Co = fdr_Co_prim{e};
        fs_Re = sn.(fdr_Re_flds{e});  fs_Co = sn.(fdr_Co_flds{e});

        for m = 1:nMuscles
            for pr = 1:2
                if pr==1; pE=pR_e(m); sE=sR_e(m); fpS=fp_Re.sig(m); fsS=fs_Re.sig(m); pred='Re';
                else;     pE=pC_e(m); sE=sC_e(m); fpS=fp_Co.sig(m); fsS=fs_Co.sig(m); pred='Co'; end

                if isnan(sE); cat='SKIP'; continue; end
                sign_chng = sign(pE)~=sign(sE);
                if     sign_chng;              cat='SIGN_FLIP';
                elseif fpS && ~fsS;            cat='sig->NS';
                elseif ~fpS && fsS;            cat='NS->sig';
                elseif fpS && fsS;             cat='both_sig'; % only log discordance
                else;                          cat='both_NS';  continue; % skip boring
                end
                if strcmp(cat,'both_sig'); continue; end  % only log changes/flips

                disc_rows{end+1} = {char(commonMuscles(m)),eff_names{e},pred, ...
                    sn.name, pE,fpS,sE,fsS,sign_chng,cat};
            end
        end
    end
end

if ~isempty(disc_rows)
    discTbl = table( ...
        cellfun(@(r)r{1},disc_rows,'UniformOutput',false)', ...
        cellfun(@(r)r{2},disc_rows,'UniformOutput',false)', ...
        cellfun(@(r)r{3},disc_rows,'UniformOutput',false)', ...
        cellfun(@(r)r{4},disc_rows,'UniformOutput',false)', ...
        cellfun(@(r)r{5},disc_rows)', ...
        cellfun(@(r)r{6},disc_rows)', ...
        cellfun(@(r)r{7},disc_rows)', ...
        cellfun(@(r)r{8},disc_rows)', ...
        cellfun(@(r)r{9},disc_rows)', ...
        cellfun(@(r)r{10},disc_rows,'UniformOutput',false)', ...
        'VariableNames',{'Muscle','Effect','Predictor','Sensitivity', ...
        'Prim_Est','Prim_FDRsig','Sens_Est','Sens_FDRsig','SignChange','Category'});
    disp(discTbl);
    if saveResAndFigure
        writetable(discTbl,[assumpCheckDir 'sens_discordance_detail.xlsx']);
    end
else
    fprintf('  No discordance — all sensitivities match primary sign/significance.\n');
end

%% ========== VISUALISATION ==========

%% ── Panel A: Concordance heatmap ────────────────────────────────────────
fig_ov = figure('Name','Sensitivity Overview','Position',[50 50 1400 900]);
tl_ov = tiledlayout(2,3,'TileSpacing','compact','Padding','tight');
sgtitle('Sensitivity Analysis Overview','FontSize',13,'FontWeight','bold');

% Sign-agreement heatmap [nSens × 6 effect-predictor combinations]
ax = nexttile(tl_ov,1,[1,2]);
cell_labels = {'Int.Re','Int.Co','Vis.Re','Vis.Co','Grp.Re','Grp.Co'};
data_sign = nan(4,6);
data_sig  = nan(4,6);
for si = 1:4
    sn = sens_list{si};
    col_idx = 0;
    for e = 1:3
        for pr = 1:2
            col_idx = col_idx + 1;
            if pr==1
                pE=primary.(eff_Re{e}); sE=sn.(eff_Re{e});
                fp=primary.(fdr_Re_flds{e}); fs=sn.(fdr_Re_flds{e});
            else
                pE=primary.(eff_Co{e}); sE=sn.(eff_Co{e});
                fp=primary.(fdr_Co_flds{e}); fs=sn.(fdr_Co_flds{e});
            end
            data_sign(si,col_idx) = sum(sign(pE)==sign(sE));
            data_sig(si,col_idx)  = sum(fp.sig == fs.sig);
        end
    end
end
imagesc(data_sign);
colormap(ax,flipud(hot(20)));
caxis(ax,[max(data_sign(:))-6, max(data_sign(:))]);
colorbar(ax,'Label','Sign agreement (n)');
set(ax,'XTick',1:6,'XTickLabel',cell_labels,'XTickLabelRotation',0, ...
    'YTick',1:4,'YTickLabel',{'Sens1:Ridge/Unwt','Sens2:Ridge/NWWt','Sens3:Ridge/R²Wt','Sens4:1-stage'});
for si=1:4; for ci=1:6
    text(ax,ci,si,sprintf('%d/%d',data_sign(si,ci),nMuscles), ...
        'HorizontalAlignment','center','VerticalAlignment','middle','FontSize',9,'FontWeight','bold');
end; end
title(ax,'Sign Concordance vs Primary (n / total muscles)');

% Sig-agreement heatmap
ax2 = nexttile(tl_ov,3);
imagesc(data_sig);
colormap(ax2,flipud(hot(20)));
caxis(ax2,[max(data_sig(:))-6, max(data_sig(:))]);
colorbar(ax2,'Label','Sig agreement (n)');
set(ax2,'XTick',1:6,'XTickLabel',cell_labels,'XTickLabelRotation',0, ...
    'YTick',1:4,'YTickLabel',{'S1','S2','S3','S4'});
for si=1:4; for ci=1:6
    text(ax2,ci,si,sprintf('%d/%d',data_sig(si,ci),nMuscles), ...
        'HorizontalAlignment','center','VerticalAlignment','middle','FontSize',9,'FontWeight','bold');
end; end
title(ax2,'Significance Concordance vs Primary');

%% ── Panel B: FDR-significant counts per sensitivity ─────────────────────
ax3 = nexttile(tl_ov,4,[1,3]);
cnt = nan(5,6);   % row 1 = primary
all_res = [{primary}, sens_list{:}];
for ri = 1:5
    rn = all_res{ri};
    cnt(ri,:) = [sum(rn.fdr_int_Re.sig), sum(rn.fdr_int_Co.sig), ...
                 sum(rn.fdr_vis_Re.sig), sum(rn.fdr_vis_Co.sig), ...
                 sum(rn.fdr_grp_Re.sig), sum(rn.fdr_grp_Co.sig)];
end
bar(cnt,'grouped');
set(ax3,'XTickLabel',{'Primary','Sens1','Sens2','Sens3','Sens4'},'FontSize',9);
legend(cell_labels,'Location','best','FontSize',8);
ylabel('FDR-significant muscles');
title('FDR-Significant Muscle Counts per Analysis');
ylim([0, nMuscles+1]);

if saveResAndFigure
    saveas(fig_ov,[assumpCheckDir 'sens_overview_concordance']);
    saveas(fig_ov,[assumpCheckDir 'sens_overview_concordance.png']);
end

%% ── Per-sensitivity scatter plots: primary vs sensitivity estimates ───────
% One figure per sensitivity (2 rows: Reactive, Contextual | 3 cols: effects)

col_both_sig  = [0.15 0.50 0.80];
col_both_ns   = [0.75 0.75 0.75];
col_sig_ns    = [0.90 0.55 0.00];
col_ns_sig    = [0.20 0.70 0.30];
col_sign_flip = [0.85 0.10 0.10];

for si = 1:4
    sn = sens_list{si};
    fig_sc = figure('Name',['Scatter: Primary vs ' sn.name], ...
        'Position',[50 50 1200 650]);
    tl_sc = tiledlayout(2,3,'TileSpacing','compact','Padding','tight');
    sgtitle(['Primary vs ' sn.name '  |  ● both sig  ● both NS  ● sig→NS  ● NS→sig  ● sign flip'], ...
        'FontSize',10,'FontWeight','bold');

    for e = 1:3
        for pr = 1:2
            ax = nexttile(tl_sc, e + (pr-1)*3);
            hold(ax,'on');

            if pr==1
                xd = primary.(eff_Re{e}); yd = sn.(eff_Re{e});
                fp = primary.(fdr_Re_flds{e}); fs = sn.(fdr_Re_flds{e});
                pLabel = 'Reactive';
            else
                xd = primary.(eff_Co{e}); yd = sn.(eff_Co{e});
                fp = primary.(fdr_Co_flds{e}); fs = sn.(fdr_Co_flds{e});
                pLabel = 'Contextual';
            end

            for m = 1:nMuscles
                if isnan(yd(m)); continue; end
                if     fp.sig(m) && fs.sig(m) && sign(xd(m))==sign(yd(m)); col=col_both_sig;
                elseif ~fp.sig(m) && ~fs.sig(m);                             col=col_both_ns;
                elseif fp.sig(m)  && ~fs.sig(m);                             col=col_sig_ns;
                elseif ~fp.sig(m) && fs.sig(m);                              col=col_ns_sig;
                else;                                                         col=col_sign_flip;
                end
                scatter(ax,xd(m),yd(m),55,col,'filled', ...
                    'MarkerEdgeColor',[0.3 0.3 0.3],'LineWidth',0.5,'HandleVisibility','off');
                text(ax,xd(m),yd(m),sprintf('  %d',m),'FontSize',6,'Color',[0.4 0.4 0.4]);
            end

            lim_vals = [xd; yd(~isnan(yd))];
            lims = [min(lim_vals)*1.2, max(lim_vals)*1.2];
            if ~any(isnan(lims)) && diff(lims)>0
                plot(ax,lims,lims,'k--','LineWidth',1);
            end
            xline(ax,0,':','Color',[0.7 0.7 0.7],'LineWidth',0.8);
            yline(ax,0,':','Color',[0.7 0.7 0.7],'LineWidth',0.8);

            xlabel(ax,'Primary (OLS/Unwt)');
            ylabel(ax,sn.name,'Interpreter','none');
            title(ax,sprintf('%s — %s',eff_names{e},pLabel),'FontSize',9);
            axis(ax,'square'); box(ax,'on');
            hold(ax,'off');
        end
    end

    lax = axes(fig_sc,'Position',[0.01,0.01,0.01,0.01],'Visible','off');
    h = [patch(lax,NaN,NaN,col_both_sig), patch(lax,NaN,NaN,col_both_ns), ...
         patch(lax,NaN,NaN,col_sig_ns),   patch(lax,NaN,NaN,col_ns_sig), ...
         patch(lax,NaN,NaN,col_sign_flip)];
    legend(h,{'both sig','both NS','sig→NS','NS→sig','sign flip'}, ...
        'Location','southoutside','Orientation','horizontal','FontSize',9);

    if saveResAndFigure
        fname = sprintf('sens%d_%s_scatter',si,regexprep(sn.name,'[ /²:]','_'));
        saveas(fig_sc,[assumpCheckDir fname]);
        saveas(fig_sc,[assumpCheckDir fname '.png']);
    end
end

%% ========== LOCAL HELPER FUNCTIONS ==========

function print_sens_summary(sn, primary, title_str, nMuscles, commonMuscles, grpLabels, visLabels)
    eff_names_l = {'Interaction','Visit','Group'};
    eff_Re_l    = {'est_int_Re','est_vis_Re','est_grp_Re'};
    eff_Co_l    = {'est_int_Co','est_vis_Co','est_grp_Co'};
    fdr_Re_l    = {'fdr_int_Re','fdr_vis_Re','fdr_grp_Re'};
    fdr_Co_l    = {'fdr_int_Co','fdr_vis_Co','fdr_grp_Co'};

    fprintf('\n  --- %s ---\n',title_str);
    fprintf('  %-14s  %-10s %-8s %-8s %-8s  %-10s %-8s %-8s %-8s\n', ...
        'Effect','SignRe','SigRe','rhoRe','FDRsigRe','SignCo','SigCo','rhoCo','FDRsigCo');
    fprintf('  %s\n',repmat('-',1,85));

    for e = 1:3
        pR = primary.(eff_Re_l{e}); sR = sn.(eff_Re_l{e});
        pC = primary.(eff_Co_l{e}); sC = sn.(eff_Co_l{e});
        fpR = primary.(fdr_Re_l{e}); fsR = sn.(fdr_Re_l{e});
        fpC = primary.(fdr_Co_l{e}); fsC = sn.(fdr_Co_l{e});

        sign_re = sum(sign(pR)==sign(sR));
        sign_co = sum(sign(pC)==sign(sC));
        sig_re  = sum(fpR.sig==fsR.sig);
        sig_co  = sum(fpC.sig==fsC.sig);
        rho_re  = corr(pR,sR,'type','Spearman','rows','complete');
        rho_co  = corr(pC,sC,'type','Spearman','rows','complete');

        fprintf('  %-14s  %2d/%-6d %2d/%-5d %+.2f   %2d       %2d/%-6d %2d/%-5d %+.2f   %2d\n', ...
            eff_names_l{e}, sign_re,nMuscles, sig_re,nMuscles, rho_re, sum(fsR.sig), ...
            sign_co,nMuscles, sig_co,nMuscles, rho_co, sum(fsC.sig));
    end

    % List any notable changes
    notable = false;
    for e = 1:3
        pR = primary.(eff_Re_l{e}); sR = sn.(eff_Re_l{e});
        pC = primary.(eff_Co_l{e}); sC = sn.(eff_Co_l{e});
        fpR = primary.(fdr_Re_l{e}); fsR = sn.(fdr_Re_l{e});
        fpC = primary.(fdr_Co_l{e}); fsC = sn.(fdr_Co_l{e});
        for m = 1:nMuscles
            for pr = 1:2
                if pr==1; pE=pR(m);fpS=fpR.sig(m);sE=sR(m);fsS=fsR.sig(m);pred='Re';
                else;     pE=pC(m);fpS=fpC.sig(m);sE=sC(m);fsS=fsC.sig(m);pred='Co'; end
                if isnan(sE); continue; end
                if sign(pE)~=sign(sE) || fpS~=fsS
                    if ~notable
                        fprintf('  Notable changes:\n');
                        fprintf('  %-6s %-14s %-4s  Prim:est=%.3f FDR=%d  Sens:est=%.3f FDR=%d  %s\n', ...
                            'Muscle','Effect','Pred','pE',fpS,'sE',fsS,'Category');
                        notable = true;
                    end
                    if     sign(pE)~=sign(sE);   cat_l='SIGN_FLIP';
                    elseif fpS && ~fsS;           cat_l='sig->NS';
                    else;                         cat_l='NS->sig'; end
                    fprintf('  %-6s %-14s %-4s  Prim:est=%+.3f FDR=%d  Sens:est=%+.3f FDR=%d  %s\n', ...
                        char(commonMuscles(m)),eff_names_l{e},pred,pE,fpS,sE,fsS,cat_l);
                end
            end
        end
    end
    if ~notable, fprintf('  No sign changes or significance flips — fully concordant.\n'); end
end

function result = bh_fdr_local(p_vals, alpha)
    m = length(p_vals);
    [p_sorted, sort_idx] = sort(p_vals);
    p_adj = nan(m,1);
    p_adj(m) = p_sorted(m);
    for i = (m-1):-1:1
        p_adj(i) = min(p_adj(i+1), p_sorted(i)*m/i);
    end
    p_adj = min(p_adj,1);
    result.p_adj           = nan(m,1);
    result.p_adj(sort_idx) = p_adj;
    result.p_raw           = p_vals;
    result.sig             = result.p_adj < alpha;
end

function result = subset_fdr_local(full_fdr, idx)
    result.p_adj = full_fdr.p_adj(idx);
    result.p_raw = full_fdr.p_raw(idx);
    result.sig   = full_fdr.sig(idx);
end