%% ============================================================
%  Effect Size for Mixed-Effects Model (MATLAB)
%  Matches R output from:
%    lmer(Beta_Reactive ~ Group * Visit + (1|Subject), REML=TRUE)
%    eta_squared(m)
%    cohens_f(m)
%
%  Design: 2-group (between-subjects) x 2-visit (within-subjects)
%          with Subject as random intercept
%
%  Requires: Statistics and Machine Learning Toolbox
%% ============================================================
my_data = readtable("/Users/mac/Library/CloudStorage/OneDrive-UniversityofPittsburgh/SML/Projects/fNIR_Project/DataLocal/EMG/emgEffectSizeTestData_sTAs.csv");

%% --- 1. Prepare data (assumes my_data is already a table) ----------------
my_data.Group   = categorical(my_data.Group);
my_data.Visit   = categorical(my_data.Visit);
my_data.Subject = categorical(my_data.Subject);


%% --- 2. Fit the mixed-effects model (equivalent to lmer in R) ------------
%  REML=true matches R's default REML=TRUE in lmer()
lme = fitlme(my_data, ...
    'Beta_Reactive ~ Group * Visit + (1|Subject)', ...
    'FitMethod', 'REML');

disp('=== Mixed Model Summary (lme) ===');
disp(lme);


%% --- 3. Type III ANOVA (equivalent to anova(m) in R with lmerTest) -------
%  MATLAB's anova() on a LinearMixedModel uses Type 3 tests with
%  Satterthwaite denominator df by default -- same as lmerTest in R.
anova_tbl = anova(lme);
disp('=== ANOVA Table ===');
disp(anova_tbl);


%% --- 4. Extract ANOVA values (skip Intercept row) ------------------------
%  anova_tbl rows: (Intercept), Group, Visit, Group:Visit
F_vals = anova_tbl.FStat(2:end);   % F statistics
df1    = anova_tbl.DF1(2:end);     % numerator df
df2    = anova_tbl.DF2(2:end);     % denominator df (Satterthwaite)
terms  = anova_tbl.Term(2:end);    % effect names
n_eff  = numel(F_vals);            % number of fixed effects (excl. intercept)


%% --- 5. Compute SS for each effect and SS_residual -----------------------
%
%  R's effectsize::eta_squared for lmer models uses:
%    Partial eta² = SS_effect / (SS_effect + SS_residual_model)
%    where SS_residual_model = lmer sigma² * df_residual
%
%  To reconstruct SS_effect from MATLAB's F-table, we need the
%  denominator MS for each effect's F-test:
%
%    Within-subjects effects (Visit, Group:Visit):
%      F-denominator ≈ lme.MSE  (within-person residual variance)
%      SS_effect = F * df1 * lme.MSE
%
%    Between-subjects effect (Group):
%      F-denominator = MS_between_error
%                    = sigma²_e + n_obs_per_subj * sigma²_b
%      where sigma²_b = random intercept variance (between-person)
%            sigma²_e = lme.MSE (within-person residual variance)
%            n_obs_per_subj = avg non-missing obs per subject

% Model residual SS  (same as sum(sigma(m)^2) * df.residual(m) in R)
SS_res = lme.MSE * lme.DFE;

% Random intercept variance (sigma^2_b)
vc       = covarianceParameters(lme);
sigma2_b = double(vc{1});   % 1x1 matrix → scalar; variance of Subject intercepts
sigma2_e = lme.MSE;         % within-person residual variance

% Average non-missing observations per subject (accounts for missing data)
G = findgroups(my_data.Subject);
obs_per_subj = splitapply( ...
    @(x) sum(~isnan(x)), my_data.Beta_Reactive, G);
n_per_subj = mean(obs_per_subj);   % ~1.881 with 3 subjects missing data

% Denominator MS for between-subjects Group F-test
%   (standard expected-mean-square formula for random-intercept design)
MS_between = sigma2_e + n_per_subj * sigma2_b;

% Compute SS for each effect
%   Row order after removing Intercept: Group, Visit, Group:Visit
%   Group (i=1) is between-subjects; Visit & Group:Visit are within-subjects
SS_eff = zeros(n_eff, 1);
for i = 1:n_eff
    if i == 1
        SS_eff(i) = F_vals(i) * df1(i) * MS_between;  % between-subjects
    else
        SS_eff(i) = F_vals(i) * df1(i) * sigma2_e;    % within-subjects
    end
end


%% --- 6. Partial Eta Squared ----------------------------------------------
%  Matches effectsize::eta_squared(m)
%  eta²_partial = SS_effect / (SS_effect + SS_residual_model)
eta_sq = SS_eff ./ (SS_eff + SS_res); %group, visit, groupxvisit


%% --- 7. Cohen's f --------------------------------------------------------
%  Matches effectsize::cohens_f(m)
%  f = sqrt(eta² / (1 - eta²))
cohens_f = sqrt(eta_sq ./ (1 - eta_sq));


%% --- 8. Confidence Intervals (95%, using noncentral F distribution) ------
%  Method: invert the noncentral F CDF to find CI on the noncentrality
%  parameter (ncp), then convert ncp → SS → eta².
%
%  For ncp_lower: ncfcdf(F_obs, df1, df2, ncp_L) = 1 - alpha/2
%  For ncp_upper: ncfcdf(F_obs, df1, df2, ncp_U) = alpha/2
%
%  ncp → SS: SS_effect(ncp) = ncp * MS_denominator
%  SS → eta²: eta² = SS / (SS + SS_res)
%
%  Note: effectsize reports 95% CI by default.

alpha   = 0.05;
eta_CI  = zeros(n_eff, 2);
opts    = optimset('TolX', 1e-8, 'Display', 'off');

for i = 1:n_eff

    % Select the denominator MS for this effect's F-test
    if i == 1
        MS_denom = MS_between;   % Group (between-subjects)
    else
        MS_denom = sigma2_e;     % Visit / Group:Visit (within-subjects)
    end

    fi  = F_vals(i);
    d1i = df1(i);
    d2i = df2(i);

    % --- Lower CI on ncp (truncated at 0) ---
    % Find ncp_L such that P(F(d1,d2,ncp_L) >= fi) = 1 - alpha/2
    %   equivalent to: ncfcdf(fi, d1, d2, ncp_L) = alpha/2
    cdf_at0 = ncfcdf(fi, d1i, d2i, 0);   % CDF at ncp=0
    if cdf_at0 <= alpha/2
        % fi is so extreme that even ncp=0 gives CDF <= alpha/2 → ncp_L = 0
        ncp_L = 0;
    else
        ncp_L = fzero( ...
            @(ncp) ncfcdf(fi, d1i, d2i, ncp) - alpha/2, ...
            [0, fi * d1i * 100 + 10], opts);
        ncp_L = max(ncp_L, 0);
    end

    % --- Upper CI on ncp ---
    % Find ncp_U such that P(F(d1,d2,ncp_U) >= fi) = alpha/2
    %   equivalent to: ncfcdf(fi, d1, d2, ncp_U) = 1 - alpha/2
    search_upper = fi * d1i * 100 + 100;
    ncp_U = fzero( ...
        @(ncp) ncfcdf(fi, d1i, d2i, ncp) - (1 - alpha/2), ...
        [0, search_upper], opts);
    ncp_U = max(ncp_U, 0);

    % Convert ncp → SS → eta²
    SS_lo = ncp_L * MS_denom;
    SS_hi = ncp_U * MS_denom;
    eta_CI(i, 1) = SS_lo / (SS_lo + SS_res);
    eta_CI(i, 2) = SS_hi / (SS_hi + SS_res);
end


%% --- 9. Display results --------------------------------------------------

fprintf('\n');
fprintf('============================================================\n');
fprintf(' Partial Eta-Squared  [effectsize::eta_squared(m)]\n');
fprintf('============================================================\n');
fprintf('%-18s  %8s  %10s  %10s\n', 'Parameter', 'Eta2_p', '95%_CI_Lo', '95%_CI_Hi');
fprintf('%-18s  %8s  %10s  %10s\n', repmat('-',1,18), repmat('-',1,8), ...
        repmat('-',1,10), repmat('-',1,10));
for i = 1:n_eff
    fprintf('%-18s  %8.4f  %10.4f  %10.4f\n', ...
        terms{i}, eta_sq(i), eta_CI(i,1), eta_CI(i,2));
end

fprintf('\n');
fprintf('============================================================\n');
fprintf(' Cohen''s f  [effectsize::cohens_f(m)]\n');
fprintf('============================================================\n');
fprintf('%-18s  %8s  %10s  %10s\n', 'Parameter', 'Cohens_f', '95%_CI_Lo', '95%_CI_Hi');
fprintf('%-18s  %8s  %10s  %10s\n', repmat('-',1,18), repmat('-',1,8), ...
        repmat('-',1,10), repmat('-',1,10));
for i = 1:n_eff
    f_CI = sqrt(eta_CI(i,:) ./ (1 - eta_CI(i,:)));
    fprintf('%-18s  %8.4f  %10.4f  %10.4f\n', ...
        terms{i}, cohens_f(i), f_CI(1), f_CI(2));
end

fprintf('\n');
fprintf('------------------------------------------------------------\n');
fprintf(' Intermediate values (for verification)\n');
fprintf('------------------------------------------------------------\n');
fprintf('  sigma²_e  (within-person residual var)  = %.6f\n', sigma2_e);
fprintf('  sigma²_b  (between-person intercept var) = %.6f\n', sigma2_b);
fprintf('  MS_between_error                         = %.6f\n', MS_between);
fprintf('  SS_residual (model)                      = %.6f\n', SS_res);
fprintf('  lme.DFE                                  = %.1f\n',  lme.DFE);
fprintf('  avg obs/subject                          = %.4f\n', n_per_subj);
fprintf('\n  SS per effect:\n');
for i = 1:n_eff
    fprintf('    %-18s  SS = %.6f\n', terms{i}, SS_eff(i));
end
fprintf('\n');
