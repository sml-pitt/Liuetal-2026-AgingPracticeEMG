%% Main analysis: identify group x visit interactions on the recruitment of reactive (naive) vs contextual (expert) patterns
% Decomposes EarlyAda muscle activity into Reactive and Contextual
% recruitment weights, then tests Group x Visit effects.
%
% Stage 1: OLS regression per participant-visit-muscle
%   EarlyAda = b0 + b_Reactive*Reactive + b_Contextual*Contextual + e
%   (NW-corrected SEs retained in workspace for use by Step6 sensitivity script)
%
% Stage 2: Mixed model via R (lmerTest / Satterthwaite df) per muscle
%   Beta ~ Group * Visit + (1|Participant)
%   Calls getEffectSizes_fromR() which runs lmer + effectsize in R and
%   returns betas (fixed-effect table) and effect_sizes (eta²/Cohen's f).
%
% Multiple comparison correction: FDR (BH) across 40 tests per family
% Nonparametric inference: Permutation FWER (max-statistic, MATLAB fitlme)
%
% Built-in sensitivity: Stage 2 re-run excluding high-VIF participants
%   per muscle; also uses getEffectSizes_fromR(), with comparison table and figures.
%   Ridge / weighted-Stage2 / single-stage sensitivities → Step6.
%
% Group coding:  1 = YA (AUC prefix), 2 = OA (AUF prefix)
% Visit coding:  1 = Pre,             2 = Post
%
% Unified sign convention (LME and effect sizes are consistent):
%   Group effect:  + = OA > YA  
%   Visit effect:  + = Post > P
%   Interaction:   + = OA delta > YA delta
%
% NOTE ON PERFORMANCE: getEffectSizes_fromR launches a fresh Rscript process
%   per call. With nMuscles muscles × 2 predictors × 2 model sets (primary +
%   VIF-sensitivity), total calls = 4 × nMuscles. Each call takes ~2-5 s.
%   For nMuscles = 20 expect ~3-7 min. Increase nPerm only after confirming
%   the pipeline runs end-to-end.

% ---------------- How is the bad muscle determined: -----------------------
% 1) SL manually examined and made decisions on 3/9/2026
% 1.1) first examinined regressor checkerboards of the key regressors ([resDir{vIdx,i} subjectsToPlotID{vIdx,i} 'Checkerboard_' saveSuffix '_RegTermOnly' '.png']) 
    % from step1 with normalization reference to OGBaseline, but without removing OGBaseline bias (only focused on the normalized data without bias removal)
% 1.2) In most cases, the traces from expdata were also inspected whenever possible, (i.e., if raw traces were generated before. 
    % some data had issues where the traces could not be generated, could go
    % back to revisit but I also believe inspection from the checkboard would
    % reveal highly problematic data that we would have seen in the trace). 
    % The raw trace inspection focused on OGBase, EarlyAda, AdaSteadyStates,
    % EarlyPositiveShorts because those are relevant terms in the regression.
    % Only marked data that looked clearly flat or clearly pure noise. There
    % was no check on cross talk of the muscles (in other words, we didn't
    % check if the muscle's activation profile matches what we would have
    % expected from the textbook). 
    % From there, data were marked in 2 categories in the excel file: Research/Shuqi/YANirsAutomaticityStudy/Data/AUCAUFMAUEMGQualityOverview.xlsx
    % In column D (clear flat) marked muscles that we are sure it is bad. 
    % Column E (conservative) marked muscles that we are a bit unsure/debatable
    % (it doens't look great but might be ok, or 
    % if is flat in some conditions that we care about but not in all the conditions).
    % When analyzing the data, we could choose the exclusion level by setting: emgAnalysis.obsolete_rmBadMscMtd
    % if it's set to emgAnalysis.obsolete_rmBadMscMtd.aggressive, will exclude muscles
    % included in column B and D (i.e., exclude all muscles that we have any
    % doubts).
    % if it's set to emgAnalysis.obsolete_rmBadMscMtd.conservative, will exclude muscles
    % included in column B only (i.e., only exclude muscles that we are sure
    % it's not good). 
    % if it's set to emgAnalysis.obsolete_rmBadMscMtd.none, no bad muscles from the
    % excel file will be excluded.
% 2) After this step, visualized scatter plots of the y vs reactive and y
    % vs contextual, observed 2D outliers still in the figure. So called isoutlier 
    % with the quartile methods on data that has step1's bad muscle already removed. 
    % Found outliers per variable (earlyada, reactive, contextual) and then
    % concatenated the unique entries together in a new file [dataResDir 'outlierMsByQuantile_rmBadM_' char(rmBadMuscleMethod) '.xlsx']
% 2.2) This file was again manually inspected, where SL checked all the muscles in this list
    % again, by reviewing the traces or checkerboard (if trace not available)
    % and the datasheet to identify any mentions of this muscle being loose,
    % disconnected, or had bad signals during the experiment. Based on the notes and the traces,
    % the muscles in this "outlier" file marked as y = could be outlier, maybe
    % = not sure, and n = not an outlier. 
% 2.3) The code can then choose to handle these additional outliers/bad
    % muscles by setting emgAnalysis.rmquartileOutlierMtd
    % if it's set to emgAnalysis.rmquartileOutlierMtd.none: no additional muscle will be removed.
    % if it's set to emgAnalysis.rmquartileOutlierMtd.y: will only remove the muscles marked as yes (this keeps
    % more data in)
    % if it's set to emgAnalysis.rmquartileOutlierMtd.maybe: will remove muscles marked as yes or maybe (this is
    % more aggressive, will remove muscles that we have any concerns, and leave
    % less data in)
% 3) Note that the bad muscle identification is based on data that has no
    % baseline removal, either in traces that are in raw mV units or in
    % checkboard where data is simply strechted to % where 0% = OGBaseMin and
    % 100% = OGBaseMax. However, the data analysis itself can be run on
    % bias removed data. For now I think it makes sense to do bad muscle
    % identificatoin on the data that's closet to raw format (no stretching
    % and no bias removing). Then move on to freely use data with further
    % manipulations like bias removal.


%--------------------- compare bad muscle removal methods impact--------------------------
% [~,visitName,resDir,yaData,oaData,data_bothleg,data_asym] = ...
%     emgAnalysis.Step2_1_loadEMGDataForReg(localData,getGroup,getIndiv);
% emgAnalysis.Step2_2_setupData_rmBadMs(saveResAndFigure,emgAnalysis.obsolete_rmBadMscMtd.none, ...
%     emgAnalysis.rmQuartOutlierMtd.none,byLegOrAsym,resDir,data_bothleg,data_asym);
% sgtitle('Returned final data after none-none');
% emgAnalysis.Step2_2_setupData_rmBadMs(saveResAndFigure,emgAnalysis.obsolete_rmBadMscMtd.conservative, ...
%     emgAnalysis.rmQuartOutlierMtd.none,byLegOrAsym,resDir,data_bothleg,data_asym);
% sgtitle('Returned final data after conservative-none');
% emgAnalysis.Step2_2_setupData_rmBadMs(saveResAndFigure,emgAnalysis.obsolete_rmBadMscMtd.aggressive, ...
%     emgAnalysis.rmQuartOutlierMtd.none,byLegOrAsym,resDir,data_bothleg,data_asym);
% sgtitle('Returned final data after aggressive-none');
% 
% emgAnalysis.Step2_2_setupData_rmBadMs(saveResAndFigure,emgAnalysis.obsolete_rmBadMscMtd.conservative, ...
%     emgAnalysis.rmQuartOutlierMtd.y,byLegOrAsym,resDir,data_bothleg,data_asym);
% sgtitle('Returned final data after conservative-y');
% emgAnalysis.Step2_2_setupData_rmBadMs(saveResAndFigure,emgAnalysis.obsolete_rmBadMscMtd.conservative, ...
%     emgAnalysis.rmQuartOutlierMtd.maybe,byLegOrAsym,resDir,data_bothleg,data_asym);
% sgtitle('Returned final data after conservative-maybe');

% --------------------------Results---------------------------------------
% Using emgAnalysis.obsolete_rmBadMscMtd.conservative vs emgAnalysis.obsolete_rmBadMscMtd.aggressive 
% return very similar results, both are better than emgAnalysis.obsolete_rmBadMscMtd.none, but not super
% different from each other.
% Using emgAnalysis.rmQuartOutlierMtd.y vs
% emgAnalysis.rmQuartOutlierMtd.maybe also give very similar results, both
% are better than emgAnalysis.rmQuartOutlierMtd.none, but not very
% different from each other.
% For now, decided to use conservative approach to keep as much data as possible.
% by using emgAnalysis.obsolete_rmBadMscMtd.conservative, and emgAnalysis.rmQuartOutlierMtd.y

%% Step1.1  Set up commonly used parameters
close all; clc; clear all;

saveResAndFigure     = true;
localData            = false;
getGroup             = 0;  getIndiv = 1;
byLegOrAsym          = emgAnalysis.legDatType.bothLegs;
rmBadMs              = emgAnalysis.obsolete_rmBadMscMtd.conservative;
rmquartileOutlierMtd = emgAnalysis.rmQuartOutlierMtd.y;
normMtd              = emgAnalysis.emgNormMethod.TMFast;
useAutoBadMsRmdData = true;
badMsRemoveMethod    = emgAnalysis.rmOutlierMtd.threeSD;


%define parameters whether or not to print and plot results from R
printRRes     = true; 
plotRRes      = false;
nPerm         = 10;   % TODO: increase to ≥1000 for final analysis
alpha         = utils.autoStudyConst.alpha_val;
vif_threshold = 5;
rng(42);

% ── Effect-size display parameter ──────────────────────────────────────────
% 'cohens_f'  → Cohen's f  from R effectsize::cohens_f()
% 'eta_sq'    → Partial eta-squared from R effectsize::eta_squared()
% Effect sizes are UNSIGNED by definition; for directional bar plots they are
% signed by the corresponding fixed-effect estimate (sign of est_grp / est_vis
% / est_int) so the figure conveys both magnitude and direction.
effectSizePlot = 'eta_sq';

%decide to run model with OGBase removed so that the model focus on
%decomposing the early adapt activity that's different than this muscle's
%baseline activity (i.e., activity resulting from the perturbation) into
%two patterns that are also bias removed to reflect impact from the expeirmental manipulations only.
%The non-ias removed data will be highly colinear because they are all
%activities from the same muscle, so the majority of the activity would be
%a scaled version of the typical activity profile of this muscle. The
%experimental manipulation may change the muscle profile's shape in some places but not drastically. 
%The baseline removal helps us to focus on unique activity changes in a
%given muscle due to the experimental conditions.
%Observation: even with OGBaseline removed the VIF doesn't improve. VIF
%gets better if we remove TMBase but I'm concerned that's due to the noise
%from the TMBase
% co_var_name = 'ContextualOGBaseRmd';
% re_var_name = 'ReactiveOGBaseRmd';
% y_var_name = 'EarlyAdasOGBaseRmd'; %this s after ada was there probably typo from previous stage.
co_var_name = 'Contextual';
re_var_name = 'Reactive';
y_var_name  = 'EarlyAda';

%% Step 1.2. Load data
if ~useAutoBadMsRmdData
    [~,visitName,resDir,yaData,oaData,data_bothleg,data_asym] = ...
        emgAnalysis.RegStep2_1_loadEMGDataForReg(localData,getGroup,getIndiv);

    %start diary before the removing bad ms call to record what are the
    %flagged muscles if were to manually flag muscles
    if saveResAndFigure
        if ~isfolder(resDir), mkdir(resDir); end
        dateStamp     = char(datetime);
        dateStamp     = regexprep(dateStamp,{' ',':'},{'-','-'});
        diaryFileName = [resDir filesep 'log-PrimaryAnalysis-run2stageLME_usebadMsRmvData_' num2str(useAutoBadMsRmdData) '_Group' ...
            num2str(getGroup) '_Ind' num2str(getIndiv) dateStamp '.log'];
        diary(diaryFileName)
    end

    [assumpCheckDir, sensitivityDir, dataResDir, data, ~, dataTblAll, commonMuscles, byLegOrAsym, ...
        vis2dOutlier, beforeRmBadMsStats, afterRmBadMsStats] = ...
        emgAnalysis.RegStep2_2_setupData_rmBadMs(saveResAndFigure, rmBadMs, ...
        rmquartileOutlierMtd, byLegOrAsym, resDir, data_bothleg, data_asym);

else
    [~, ~,resDir, ~] = setupDataPath('AUC', 'V01', '', '');   
    resDir = split(resDir,'Data');
    if ~isempty(normMtd)
        resDir = [resDir{1} filesep 'OAvsYAResults' filesep 'Group_21YA_21OA' filesep 'EMG' filesep ...
            'EMGV4_norm_cos' filesep ['NormBy' char(normMtd)] filesep];
    else
       resDir = [resDir{1} filesep 'OAvsYAResults' filesep 'Group_21YA_21OA' filesep 'EMG' filesep ...
            'EMGV4_norm_cos' filesep];
    end

    dataTblAll = load([resDir 'dataTbl_badMsRmvd_' char(badMsRemoveMethod) '.mat']);
    dataTblAll = dataTblAll.dataTblAll;

    resDir = [resDir filesep 'Regression' filesep char(badMsRemoveMethod) filesep];
    dataResDir = [resDir filesep 'ResultData' filesep];
    assumpCheckDir = [resDir filesep 'AssumptionCheck' filesep];
    sensitivityDir = [resDir filesep 'SensitivityAnalysis' filesep];
    commonMuscles = emgAnalysis.emgConsts.commonMuscles;
    %make all the fast go together, then slow, and make them categorical
    commonMuscles = categorical([commonMuscles(startsWith(commonMuscles,'f')),commonMuscles(startsWith(commonMuscles,'s'))])';
    
    if saveResAndFigure
        if ~isfolder(resDir), mkdir(resDir); end
        if ~isfolder(dataResDir), mkdir(dataResDir); end
        if ~isfolder(assumpCheckDir), mkdir(assumpCheckDir); end
        if ~isfolder(sensitivityDir), mkdir(sensitivityDir); end
        dateStamp     = char(datetime);
        dateStamp     = regexprep(dateStamp,{' ',':'},{'-','-'});
        diaryFileName = [resDir filesep 'log-PrimaryAnalysis-run2stageLME_usebadMsRmvData_' num2str(useAutoBadMsRmdData) '_Group' ...
            num2str(getGroup) '_Ind' num2str(getIndiv) dateStamp '.log'];
        diary(diaryFileName)
    end
end

%% Step 1.3. Set up variables that depend on information from the data
subs        = unique(dataTblAll.SubID);
nSubjects   = numel(subs);
visits      = unique(dataTblAll.visitFormatted);   % 1=Pre, 2=Post
nVisits     = numel(visits);
nTimePoints = length(unique(dataTblAll.intervalNum));
nMuscles    = length(commonMuscles);
group       = (cellfun(@(x) startsWith(x,'AUF'), cellstr(subs))) + 1;  % 1=YA, 2=OA, a column vector of 1 and 2s to indicate group membership of each subs

grpLabels = {'YA','OA'};
visLabels = {'Pre','Post'};
    
% ── Preallocate Stage 1 outputs ───────────────────────────────────────────
all_betas_Reactive    = nan(nSubjects,nVisits,nMuscles);
all_betas_Contextual  = nan(nSubjects,nVisits,nMuscles);
all_betas_intercept         = nan(nSubjects,nVisits,nMuscles);
all_r_squared         = nan(nSubjects,nVisits,nMuscles);
all_vif               = nan(nSubjects,1,nMuscles); % v=1 only: regressors are repeated

% NW-corrected SEs (OLS-based; written to workspace for Step6 sensitivity)
% Newey-West (NW) corrected standard errors (SE) are a method for adjusting OLS regression standard errors to be robust against heteroskedasticity and autocorrelation (HAC), commonly used in time-series data. Unlike robust standard errors (White), which only fix heteroskedasticity, NW standard errors produce unbiased inferences when residuals are correlated over time (autocorrelation)
all_se_Reactive       = nan(nSubjects,nVisits,nMuscles);
all_se_Contextual     = nan(nSubjects,nVisits,nMuscles);
all_nw_vif            = nan(nSubjects,nVisits,nMuscles);
all_rho               = nan(nSubjects,nVisits,nMuscles);

% Endogeneity flag rates
reset_flag_rate    = nan(nMuscles,1);
hausman_flag_rate  = nan(nMuscles,1);
feedback_flag_rate = nan(nMuscles,1);

% ── Preallocate Stage 2 primary outputs ──────────────────────────────────
% Fixed effects (from R betas struct)
p_interact_Reactive   = nan(nMuscles,1); est_interact_Reactive   = nan(nMuscles,1);
p_interact_Contextual = nan(nMuscles,1); est_interact_Contextual = nan(nMuscles,1);
p_vis_Reactive   = nan(nMuscles,1); est_vis_Reactive   = nan(nMuscles,1);
p_vis_Contextual = nan(nMuscles,1); est_vis_Contextual = nan(nMuscles,1);
p_grp_Reactive   = nan(nMuscles,1); est_grp_Reactive   = nan(nMuscles,1);
p_grp_Contextual = nan(nMuscles,1); est_grp_Contextual = nan(nMuscles,1);

% Observed t-statistics (from R betas struct; used for permutation FWER)
obs_t_interact_Re = nan(nMuscles,1); obs_t_interact_Co = nan(nMuscles,1);
obs_t_vis_Re = nan(nMuscles,1); obs_t_vis_Co = nan(nMuscles,1);
obs_t_grp_Re = nan(nMuscles,1); obs_t_grp_Co = nan(nMuscles,1);

% Effect sizes: store all three measures (point estimate + 95% CI)
% Naming: <measure>_<effect>_<predictor>   (e.g. etasq_int_Reactive)
% Signed by the corresponding fixed-effect estimate so bars are directional.
% Save all results and later on can decide which type to plot to avoid
% re-running step2 (permutation can be slow)
for pred_ = {'Reactive','Contextual'}
    for eff_ = {'int','grp','vis'}
        for meas_ = {'etasq','cohensf','omegasq'}
            vname    = sprintf('%s_%s_%s',    meas_{1}, eff_{1}, pred_{1});
            vname_ci = sprintf('%s_%s_%s_ci', meas_{1}, eff_{1}, pred_{1});
            eval([vname    ' = nan(nMuscles,1);']);
            eval([vname_ci ' = nan(nMuscles,2);']);
        end
        % Plotting arrays (populated from selected measure at Step 3.0)
        vname    = sprintf('es_%s_%s',    eff_{1}, pred_{1});
        vname_ci = sprintf('es_%s_%s_ci', eff_{1}, pred_{1});
        eval([vname    ' = nan(nMuscles,1);']);
        eval([vname_ci ' = nan(nMuscles,2);']);
    end
end

% Permutation null distributions (MATLAB fitlme — for FWER only)
perm_t_int_Re = nan(nPerm,nMuscles); perm_t_int_Co = nan(nPerm,nMuscles);
perm_t_vis_Re = nan(nPerm,nMuscles); perm_t_vis_Co = nan(nPerm,nMuscles);
perm_t_grp_Re = nan(nPerm,nMuscles); perm_t_grp_Co = nan(nPerm,nMuscles);

% ── Preallocate Stage 2 sensitivity analysis where all data is included even with high VIF outputs ─────────────────
vif_est_int_Re = nan(nMuscles,1); vif_p_int_Re = nan(nMuscles,1);
vif_est_int_Co = nan(nMuscles,1); vif_p_int_Co = nan(nMuscles,1);
vif_est_vis_Re = nan(nMuscles,1); vif_p_vis_Re = nan(nMuscles,1);
vif_est_vis_Co = nan(nMuscles,1); vif_p_vis_Co = nan(nMuscles,1);
vif_est_grp_Re = nan(nMuscles,1); vif_p_grp_Re = nan(nMuscles,1);
vif_est_grp_Co = nan(nMuscles,1); vif_p_grp_Co = nan(nMuscles,1);
vif_n_excluded       = nan(nMuscles,1);
vif_n_nonnan_inmodel = nan(nMuscles,2);
bad_ms_removed_n     = zeros(nMuscles,2);

fprintf('==========================================================\n');
fprintf('  MASS UNIVARIATE ANALYSIS: %d MUSCLES x 2 PREDICTORS\n',nMuscles);
fprintf('  Stage 1: OLS, %s = %s + %s + intercept \n',y_var_name,re_var_name,co_var_name);
fprintf('  Stage 2: R lmerTest (Satterthwaite df)\n');
fprintf('  Groups:  1=%s (AUC), 2=%s (AUF)\n',grpLabels{1},grpLabels{2});
fprintf('  Visits:  1=%s, 2=%s\n',visLabels{1},visLabels{2});
fprintf('==========================================================\n');

%%  Step2.1  ========== MAIN LOOP: STAGE 1 (OLS) ==========
tic
for m = 1:nMuscles
    fprintf('\n--- Stage 1 (OLS): Muscle %d / %d ---\n',m,nMuscles);

    reset_p_m    = nan(nSubjects,nVisits);
    hausman_p_m  = nan(nSubjects,nVisits);
    feedback_r_m = nan(nSubjects,nVisits);

    for s = 1:nSubjects
        for v = 1:nVisits
            curd  = dataTblAll(dataTblAll.SubID == subs(s) & ...
                    dataTblAll.visitFormatted == visits(v) & ...
                    dataTblAll.muscleNameOnly == commonMuscles(m),:);
            y_sv  = curd.(y_var_name);
            re_sv = curd.(re_var_name);
            co_sv = curd.(co_var_name);
            
            %if the reg or y is allnan, skip running the model. 
            if isempty(re_sv) || isempty(co_sv) || all(isnan(re_sv)) || ...
               all(isnan(co_sv)) || isempty(y_sv) || all(isnan(y_sv))
                bad_ms_removed_n(m) = bad_ms_removed_n(m)+1; %record # of models that couldn't be fitted due to missing data.
                continue;
            end
    
            % ── Collinearity (visit 1 only — regressors repeat across visits)
            if v == 1
                all_vif(s,1,m) = 1 / (1 - corr(re_sv,co_sv)^2);
            end

            % ── OLS solve, solve a model with constant, use inverse, solve
            % for y ~ re + cov + 1
            n    = length(y_sv);
            Xmat = [ones(n,1), re_sv, co_sv];
            b    = Xmat \ y_sv;
            all_betas_Reactive(s,v,m)   = b(2);
            all_betas_Contextual(s,v,m) = b(3);
            all_betas_intercept(s,v,m)        = b(1); %this is the intercept

            % ── R-squared
            yhat   = Xmat * b;
            resid  = y_sv - yhat;
            ss_res = sum(resid.^2);
            y_mean = mean(y_sv,'omitnan');
            ss_tot = sum((y_sv - y_mean).^2);
            all_r_squared(s,v,m) = max(1 - ss_res/(ss_tot + eps), 0); %bound R2 by 0.

            % ── Newey-West SE
            re_mean = mean(re_sv,'omitnan'); re_sd = std(re_sv,'omitnan');
            co_mean = mean(co_sv,'omitnan'); co_sd = std(co_sv,'omitnan');
            if re_sd < eps, re_sd = 1; end %if the sd is too small (basically none, set them to 1
            if co_sd < eps, co_sd = 1; end

            re_z = (re_sv - re_mean) / re_sd; %normalize the data, mean center and SD normalize
            co_z = (co_sv - co_mean) / co_sd;
            Xz   = [re_z, co_z];
            y_c  = y_sv - y_mean;
            XtX  = Xz' * Xz;
            Xty  = Xz' * y_c;
            I_p  = eye(2);

            b_z     = XtX \ Xty;
            H_r     = Xz * (XtX \ Xz');
            edf     = max(trace(H_r), 1);
            resid_z = y_c - Xz * b_z;

            %FIXME: to check for correctness ------ start ------------
            if n > 2
                rho_hat = corr(resid_z(1:end-1), resid_z(2:end)); %get correlation of residuals from data point n vs n +1
                rho_hat = max(min(rho_hat, 0.99), -0.99); %bound the rho to be between +-0.99, shouldn't be necessary
            else
                rho_hat = 0;
            end

            nw_bandwidth = min(floor(n/3), 3);
            nw_vif_val   = 1;
            for lag_k = 1:nw_bandwidth
                if (n - lag_k) > 1
                    rho_k = corr(resid_z(1:end-lag_k), resid_z(1+lag_k:end));
                    bartlett_w = 1 - lag_k/(nw_bandwidth + 1);
                    nw_vif_val = nw_vif_val + 2*bartlett_w*rho_k;
                end
            end
            nw_vif_val = max(nw_vif_val, 0.5);

            W_ols         = XtX \ I_p; % = inv(X'X) for OLS
            mse           = ss_res / max(n - edf, 1);
            cov_naive     = mse * W_ols;
            cov_corrected = cov_naive * nw_vif_val;

            all_se_Reactive(s,v,m)   = sqrt(max(cov_corrected(1,1),0)) / re_sd;
            all_se_Contextual(s,v,m) = sqrt(max(cov_corrected(2,2),0)) / co_sd;
            all_nw_vif(s,v,m) = nw_vif_val;
            all_rho(s,v,m)    = rho_hat;

            % ── Endogeneity: RESET
            yhat_f = Xmat * b;
            Xaug   = [Xmat, yhat_f.^2, yhat_f.^3];
            df2_r  = n - size(Xaug,2);
            if rank(Xaug) == size(Xaug,2) && df2_r > 0
                ss_u           = sum((y_sv - Xaug*(Xaug\y_sv)).^2);
                F_rs           = ((ss_res - ss_u)/2) / (ss_u/df2_r);
                reset_p_m(s,v) = 1 - fcdf(F_rs,2,df2_r);
            else
                reset_p_m(s,v) = NaN;
            end

            % ── Endogeneity: Hausman
            if n > 3
                yt = y_sv(2:end); ret = re_sv(2:end); cot = co_sv(2:end);
                Z  = [ones(n-1,1), re_sv(1:end-1), co_sv(1:end-1)];
                nt = n-1;
                if rank(Z) == size(Z,2)
                    v1h = ret - Z*(Z\ret);
                    v2h = cot - Z*(Z\cot);
                    Xr  = [ones(nt,1), ret, cot];
                    Xu  = [Xr, v1h, v2h];
                    df2_h = nt - size(Xu,2);
                    if rank(Xu) == size(Xu,2) && df2_h > 0
                        ss_r             = sum((yt - Xr*(Xr\yt)).^2);
                        ss_u             = sum((yt - Xu*(Xu\yt)).^2);
                        F_h              = ((ss_r - ss_u)/2) / (ss_u/df2_h);
                        hausman_p_m(s,v) = 1 - fcdf(F_h,2,df2_h);
                    else
                        hausman_p_m(s,v) = NaN;
                    end
                else
                    hausman_p_m(s,v) = NaN;
                end
            else
                hausman_p_m(s,v) = NaN;
            end

            % ── Endogeneity: Feedback
            r_fb_re = corr(resid(1:end-1), re_sv(2:end));
            r_fb_co = corr(resid(1:end-1), co_sv(2:end));
            feedback_r_m(s,v) = max(abs(r_fb_re), abs(r_fb_co));
        end
    end

    vr = ~isnan(reset_p_m(:));
    reset_flag_rate(m)    = sum(reset_p_m(vr) < 0.05) / max(sum(vr),1);
    vh = ~isnan(hausman_p_m(:));
    hausman_flag_rate(m)  = sum(hausman_p_m(vh) < 0.05) / max(sum(vh),1);
    feedback_flag_rate(m) = mean(feedback_r_m(:) > 0.2,'omitnan');
    %FIXME: to check for correctness ------ end ------------
end

fprintf('\n=== Stage 1 (OLS) Complete ===\n');
fprintf('Median R-squared: %.3f\n', median(all_r_squared(:),'omitnan'));
fprintf('Median VIF:       %.2f\n', median(all_vif(:),'omitnan'));
toc

%% Step2.2.1 ========== STAGE 1 FIT SUMMARY: R2, VIF ==========
fprintf('\n========== STAGE 1 FIT SUMMARY ==========\n');
%summarize VIF and R2 per muscle across all subjects and visits using
%median
stage1_fit_summary = nan(nMuscles,2);
for m = 1:nMuscles
    stage1_fit_summary(m,:) = [ ...
        median(all_r_squared(:,:,m),'all','omitnan'), ...
        median(all_vif(:,:,m),      'all','omitnan')];
end
stage1_fit_summary = array2table(stage1_fit_summary, ...
    'VariableNames',{'Median_R2','Median_VIF'}, ...
    'RowNames',cellstr(commonMuscles));
sortrows(stage1_fit_summary,'Median_R2','desc')

%print total high VIF percent models, then see if high vs low VIF models
%had similar R^2 ranges
fprintf('\n  ** High collinearity detected. **\n');
fprintf('  Total observations with extreme VIF: %d / %d (%.1f%%)\n', ...
    sum(all_vif(:) > vif_threshold), sum(~isnan(all_vif),'all'), ...
    100*sum(all_vif(:) > vif_threshold)/sum(~isnan(all_vif),'all'));
extreme_r2 = all_r_squared(abs(all_vif) > vif_threshold);
normal_r2  = all_r_squared(abs(all_vif) <= vif_threshold);
fprintf('  R^2 extreme VIF fits: median=%.3f, IQR=[%.3f,%.3f]\n', ...
    median(extreme_r2,'omitnan'), prctile(extreme_r2,25), prctile(extreme_r2,75));
fprintf('  R^2 normal  VIF fits: median=%.3f, IQR=[%.3f,%.3f]\n', ...
    median(normal_r2,'omitnan'),  prctile(normal_r2,25),  prctile(normal_r2,75));

%plot the fitted VIF and all R2 for all modles (subjects x visits x
%muscles = total models run in stage1, to get coefficient for beta react
%and beta context)
f = figure('Name','Stage 1 Diagnostics','units','normalized','outerposition',[0 0 1 1]);
subplot(1,2,1); histogram(all_vif(:));
xlabel('VIF (X1,X2)'); ylabel('Count');
title(sprintf('VIF, proportion >5/total non nan: %.2f', sum(all_vif(:)>vif_threshold)/sum(~isnan(all_vif(:)))));
xline(vif_threshold,'r--','Concern threshold');

subplot(1,2,2); histogram(all_r_squared(:));
xlabel('Stage 1 R^2'); ylabel('Count');
title(sprintf('R^2 (proportion > 0.5: %.2f)', sum(all_r_squared(:)>0.5)/sum(~isnan(all_r_squared(:)))));

if saveResAndFigure
    saveas(f,[assumpCheckDir 'stage1_vif_r2']);
    saveas(f,[assumpCheckDir 'stage1_vif_r2.png']);
end

%% Step2.2.2 ── VIF summary1 : by muscle
%by muscle, get total usable data (non-nan), total high VIF, %, for both
%groups, then by group
vifsummary = nan(nMuscles,12);
for m = 1:nMuscles
    curd = squeeze(all_vif(:,1,m));
    vifsummary(m,:) = [sum(curd>vif_threshold), sum(~isnan(curd)), sum(curd>vif_threshold)/sum(~isnan(curd)), ...
        sum(curd(group==1)>vif_threshold), sum(~isnan(curd(group==1))), ...
        sum(curd(group==1)>vif_threshold)/sum(~isnan(curd(group==1))), ...
        sum(curd(group==2)>vif_threshold), sum(~isnan(curd(group==2))), ...
        sum(curd(group==2)>vif_threshold)/sum(~isnan(curd(group==2))),...
        sum(curd<=vif_threshold),sum(curd(group==1)<=vif_threshold),sum(curd(group==2)<=vif_threshold)];
    
    %Used later: Recrod total # stage1 models excluded due to high VIF.
    vif_n_excluded(m) = sum(curd>vif_threshold); %the > by default filters out nan
    %also record total # of stage1 models that have low VIF
    vif_n_nonnan_inmodel(m) = sum(curd<=vif_threshold); %>= by default filters out nan
end
vifsummary(m+1:m+2,:) = [sum(vifsummary); mean(vifsummary)];
vifsummary(m+1:m+2,[3,6,9]) = vifsummary(m+1:m+2,[1,4,7]) ./ vifsummary(m+1:m+2,[2,5,8]);

vifsummary = array2table(vifsummary, ...
    'RowNames',[cellstr(commonMuscles);'Sum';'Mean'], ...
    'VariableNames',{sprintf('All>%d',vif_threshold),'All_notnan',sprintf('AllRatio>%d',vif_threshold), ...
    sprintf('%s>%d',grpLabels{1},vif_threshold),sprintf('%s_notnan',grpLabels{1}),sprintf('%sRatio>%d',grpLabels{1},vif_threshold), ...
    sprintf('%s>%d',grpLabels{2},vif_threshold),sprintf('%s_notnan',grpLabels{2}),sprintf('%sRatio>%d',grpLabels{2},vif_threshold),...
    'AllLowVIFSubCount',[grpLabels{1} 'LowVIFSubCount'],[grpLabels{2} 'LowVIFSubCount']});
vifsummary = [sortrows(vifsummary(1:end-2,:),'All>5','desc'); vifsummary(end-1:end,:)]

if saveResAndFigure
    writetable(vifsummary,[assumpCheckDir 'stage1_vif_summary.xlsx'],'WriteRowNames',true);
end

%% Step2.2.3. VIF summary2 : by group
%print out VIF median and %high VIF per muscle per group (20*2 lines)
fprintf('\n--- VIF by Group ---\n');
fprintf('%-12s %-8s %-10s %-10s\n','Muscle','Group','Median VIF','%>5');
for m = 1:nMuscles
    for g = 1:2
        vif_gv = squeeze(all_vif(group==g,1,m));
        vif_gv = vif_gv(~isnan(vif_gv));
        if ~isempty(vif_gv)
            fprintf('%-12s %-8s %-10.2f %-10.1f%%\n', ...
                char(commonMuscles(m)),grpLabels{g},median(vif_gv),100*mean(vif_gv>5));
        end
    end
end

%run stats to see if there is significant bias in group in the high VIF
%(does one group always consistently have high VIFs? if so maybe of concern or a finding that one group the 2 patterns are harder to separate.
%(no session effect here because both sessions used the same regressors)
%1st prepare the data for the test:
%flatten out all_vif to a long vector (keep non-nan values only), should be
%of size = ms * subs - nans
%for each flattened vif value, get its corresponding group membership and subject index
vif_long=[]; grp_vif=[]; subj_vif=[];
for s = 1:nSubjects
    for m = 1:nMuscles
        v_val = all_vif(s,1,m);
        if ~isnan(v_val)
            vif_long(end+1,1) = v_val;
            grp_vif(end+1,1)  = group(s);
            subj_vif(end+1,1) = s;
        end
    end
end
%set grp and sub as categorical so that subject can be random effect when
%running the test for group effect later.
T_vif_test = table(categorical(subj_vif),categorical(grp_vif),vif_long, ...
    'VariableNames',{'Subject','Group','VIF'});
lme_vif   = fitlme(T_vif_test,'VIF ~ Group + (1|Subject)');
[~,~,st_vif] = fixedEffects(lme_vif);
fprintf('\nVIF ~ Group test: est=%+.3f, p=%.4f\n', st_vif.Estimate(2),st_vif.pValue(2));
if st_vif.pValue(2) < alpha
    warning('Attention: VIF differed significantly between groups. Interpret the results with caution')
end

%% Step2.2.4 ── VIF summary3: by subjects. print out all subjects and muscles with VIF > threshold 
if n_extreme > 0
    fprintf('\n  %-8s %-8s %-8s %-8s %-10s\n','Muscle','Subject','Visit','VIF','R^2');
    fprintf('  %s\n',repmat('-',1,55));
    for m = 1:nMuscles
        for s = 1:nSubjects
            if abs(all_vif(s,1,m)) > vif_threshold
                fprintf('  %-8s %-8s %-8s %-8.2f %-10.3f\n', ...
                    char(commonMuscles(m)), subs(s), visLabels{1}, ...
                    all_vif(s,1,m), all_r_squared(s,1,m));
            end
        end
    end
end

%% Step2.3, STAGE 1 LINEARITY DIAGNOSTIC
fprintf('\n==========================================================\n');
fprintf('  STAGE 1 LINEARITY DIAGNOSTIC\n');
fprintf('==========================================================\n');
%diagnose by fitting another model y ~ x + yhat^2 + yhat^3 etc. and compare
%the new model vs the original model, if the F test is significant (the new
%model is significantly better) then there is indication of non-linearity 
reset_all = nan(nSubjects,nVisits,nMuscles);
for m = 1:nMuscles
    for s = 1:nSubjects
        for v = 1:nVisits
            curd  = dataTblAll(dataTblAll.SubID == subs(s) & ...
                    dataTblAll.visitFormatted == visits(v) & ...
                    dataTblAll.muscleNameOnly == commonMuscles(m),:);
            y_sv  = curd.EarlyAda; re_sv = curd.Reactive; co_sv = curd.Contextual;
            if isempty(re_sv)||isempty(co_sv)||all(isnan(re_sv))||...
               all(isnan(co_sv))||isempty(y_sv)||all(isnan(y_sv)); continue; end
            n      = length(y_sv);
            Xmat   = [ones(n,1),re_sv,co_sv];
            b_orig = [all_betas_intercept(s,v,m); all_betas_Reactive(s,v,m); all_betas_Contextual(s,v,m)];
            df1 = n - size(Xmat,2); %degress of freedom, sample size - # parameter
            yhat   = Xmat * b_orig;
            resid  = y_sv - yhat;
            ss_res = sum(resid.^2);
            Xaug   = [Xmat, yhat.^2, yhat.^3];
            df2    = n - size(Xaug,2); %degress of freedom, sample size - # parameters, use equation so that if we need, we can add even more higher order terms in Xaug
            if rank(Xaug) == size(Xaug,2) && df2 > 0
                ss_u             = sum((y_sv - Xaug*(Xaug\y_sv)).^2); %get the sum of squared error for the new model
                %get F-test stats to compare the 2 models, (SSE1 - SSE2)/(df1 - df2)/(SSE2/df2), df1-df2 = 2 because we only added 2 polynomial terms.
                F_rs             = ((ss_res - ss_u)/(df1-df2)) / (ss_u/df2); 
                %get the p-value for the F-test
                reset_all(s,v,m) = 1 - fcdf(F_rs,2,df2);
            else
                reset_all(s,v,m) = NaN;
            end
        end
    end
end

%get a summary of % models with significant p-values (rejecting linearity)
%in stage1 (relative to all models that were fitted, i.e., rest is not nan)
%If more than 15% of models aviolates non-linearity, we would consider it
%problematic (FIXME: not sure where the 15% come from)
valid_reset    = ~isnan(reset_all(:));
overall_reject = sum(reset_all(valid_reset) < alpha) / sum(valid_reset);
fprintf('\nOverall RESET rejection rate: %.0f%% (expect ~5%% under linearity)\n', overall_reject*100);
if     overall_reject > 0.15; fprintf('  ** Substantial nonlinearity detected. **\n');
elseif overall_reject > 0.10; fprintf('  Mild nonlinearity — linear approximation likely adequate.\n');
else;                          fprintf('  Linearity assumption is well supported.\n');
end

%print per muscle, proportion of models that had non-linearity, if higher
%than 20% mark it as flagged.
fprintf('\n--- RESET rejection rate by muscle ---\n');
fprintf('%-16s %-12s %-10s\n','Muscle','Reject %','Status');
fprintf('%s\n',repmat('-',1,32));
muscles_nonlinear = false(nMuscles,1);
ms = []; nonlinear_rates = []; status_string = {};
for m = 1:nMuscles
    resetcur = squeeze(reset_all(:,:,m));
    vr   = ~isnan(resetcur);
    rate = sum(resetcur(vr) < alpha) / sum(vr(:)); %proportion of nonlinear/ total non-nan models.
    if     rate > 0.20; status = 'FLAGGED'; muscles_nonlinear(m) = true;
    elseif rate > 0.10; status = 'CAUTION';
    else;               status = ''; %put nothing if it's ok.
    end
    ms(end+1) = m;
    nonlinear_rates(end+1) = rate*100;
    status_string{end+1} = status;
%     fprintf('%-8s %-8d %-12.0f%% %-10s\n',char(commonMuscles(m)),m,rate*100,status);
end
nonlinear_byms = array2table(cellstr(commonMuscles(ms)));
nonlinear_byms.rate = nonlinear_rates';
nonlinear_byms.status = status_string';
sortrows(nonlinear_byms,'rate','desc')

%print by group and visit, the ratio of non-linear vs total valid models.
fprintf('\n--- RESET rejection rate by Group x Visit ---\n');
cell_reject = nan(2,2);
for g = 1:2
    for v = 1:2
        cell_data  = squeeze(reset_all(group==g,v,:));
        cell_valid = ~isnan(cell_data(:));
        cell_reject(g,v) = sum(cell_data(cell_valid)<0.05)/sum(cell_valid);
        fprintf('%-8s %-8s %-12.2f%%\n',grpLabels{g},visLabels{v},cell_reject(g,v)*100);
    end
end

%test if there is significant group of session effect or interaction effect
%on the nonliearity rate, ideally should have none so that the
%non-linearity is randomly distributed across groups and sessions. If
%nonlinearity is heavily focused in 1 group or session combi, suggesting
%issues with that group & session or some information/findings about them
%(the y response cannot be linearity decomposed)
%1st create 4 long arrays of flattened ononlinearity rejection value, then
%for each row, the corresponding group, subject, and visit membership.
reset_long=[]; grp_rs=[]; vis_rs=[]; subj_rs=[];
for m = 1:nMuscles
    for s = 1:nSubjects
        for v = 1:nVisits
            if ~isnan(reset_all(s,v,m))
                %1 of 0s where 1 = violates nonlinearity, 0 = no violation
                reset_long=[reset_long; double(reset_all(s,v,m)<alpha)];
                grp_rs=[grp_rs; group(s)]; vis_rs=[vis_rs; v]; subj_rs=[subj_rs; s];
            end
        end
    end
end
%compare the 2-way anova by running a LME
T_reset   = table(categorical(subj_rs),categorical(grp_rs),categorical(vis_rs),reset_long, ...
    'VariableNames',{'Subject','Group','Visit','NonLinear'});
lme_reset = fitlme(T_reset,'NonLinear ~ Group * Visit + (1|Subject)');
[~,~,st_reset] = fixedEffects(lme_reset); %this will be in order: intercept, group, visit, interaction so later can hard-code by index
fprintf('\nNonlinearity ~ Group * Visit test:\n');
fprintf('  Group effect  (%s vs %s): est=%+.3f, p=%.4f\n', ...
    grpLabels{2},grpLabels{1},st_reset.Estimate(2),st_reset.pValue(2));
fprintf('  Visit effect  (%s vs %s): est=%+.3f, p=%.4f\n', ...
    visLabels{2},visLabels{1},st_reset.Estimate(3),st_reset.pValue(3));
fprintf('  Group x Visit:             est=%+.3f, p=%.4f\n', ...
    st_reset.Estimate(4),st_reset.pValue(4));

if     st_reset.pValue(4) < alpha; fprintf('\n  ** CRITICAL: Nonlinearity differs by Group x Visit. **\n');
elseif any(st_reset.pValue(2) < alpha); fprintf('\n  Nonlinearity differs by Group.\n');
elseif any(st_reset.pValue(3) < alpha); fprintf('\n  Nonlinearity differs by Visit.\n');
else;  fprintf('\n  Nonlinearity does not differ across conditions — bias cancels.\n');
end

%% Step2.3.2. Example linearity violation plot
highreset = find(reset_all < alpha);
if ~isempty(highreset) %plot the 1st example available
    %return the index into sub x visits x muscle for us to locate the
    %original data
    [ss,vs,ms] = ind2sub(size(reset_all),highreset);
    s = ss(1); v = vs(1); m = ms(1);
    curd  = dataTblAll(dataTblAll.SubID == subs(s) & ...
            dataTblAll.visitFormatted == visits(v) & ...
            dataTblAll.muscleNameOnly == commonMuscles(m),:);
    y_sv = curd.EarlyAda; re_sv = curd.Reactive; co_sv = curd.Contextual;
    
    %look per variable, plot y vs reactive
    %then impose polynomial 3 fit vs a linear (poly1 fit) to contrast the
    %non-linearity the polynomial curve should fit better
    f = figure();
    subplot(1,2,1); scatter(re_sv,y_sv,200,'.','DisplayName','data');
    xlabel('Reactive'); ylabel('EarlyAda'); axis square; hold on;
    sgtitle(sprintf('%s  Visit:%s  Muscle:%s\nRESET p=%.2f', ...
        char(subs(s)),visLabels{v},char(commonMuscles(m)),reset_all(s,v,m)));
    plot(sort(re_sv),polyval(polyfit(re_sv,y_sv,3),sort(re_sv)),'r-','LineWidth',2,'DisplayName','Poly3');
    plot(sort(re_sv),polyval(polyfit(re_sv,y_sv,1),sort(re_sv)),'k-','LineWidth',2,'DisplayName','Linear');
    subplot(1,2,2); scatter(co_sv,y_sv,200,'.','DisplayName','data');
    
    %repeat for the contextual term
    xlabel('Contextual'); ylabel('EarlyAda'); axis square; hold on;
    plot(sort(co_sv),polyval(polyfit(co_sv,y_sv,3),sort(co_sv)),'r-','LineWidth',2,'DisplayName','Poly3');
    plot(sort(co_sv),polyval(polyfit(co_sv,y_sv,1),sort(co_sv)),'k-','LineWidth',2,'DisplayName','Linear');
    legend();
    
    if saveResAndFigure
        saveas(f,[assumpCheckDir 'example_linearity_violation_' char(subs(s)) '_' ...
            visLabels{v} '_' char(commonMuscles(m)) '.png']);
    end
end

%Conclusion: there is some nonlinearity but we will not worry as much about
%it because the linear approximation is our first order approximation to
%solve the problem at hand, i.e., to see if we can decpose early adaptation
%behavior into reactive vs contextual patterns and observe savings over
%time and age difference.

%History-V1 Observations: if OGBase removed, still high colinearity, and sig group effect where
% the linearity violation is worse in YA.
%Linearity failure very common and worse in YA (higher rejection rate),
%significatn visit, group, and intereaction effect.

%% Step3 ========== MAIN LOOP: STAGE 2 (PRIMARY = LOW-VIF + PERMUTATION + FULL-DATA SENSITIVITY) ==========
fprintf('\n==========================================================\n');
fprintf('  STAGE 2: R lmerTest  |  Primary = low-VIF subjects only\n');
fprintf('           Effect sizes via R effectsize package\n');
fprintf('           Full-data sensitivity run in parallel\n');
fprintf('           Permutation null: MATLAB fitlme (FWER only)\n');
fprintf('==========================================================\n');
tic

% ── Helper: find a term index in betas.term by name (safe, returns NaN if missing)
findTerm = @(terms, name) find(strcmp(terms, name), 1, 'first');

    
for m = 1:nMuscles
    fprintf('\n--- Stage 2: Muscle %d / %d ---\n',m,nMuscles);

    % Build long-format table for this muscle (ALL subjects all visits for
    % this muscle since we will run 2-way ANOVA). The table would be
    % columns = sub, grp, visit, betas, and each row = 1 data point (e.g.,
    % 1 subject will have 2 rows for 2 visits)
    subj_col=[]; grp_col=[]; vis_col=[]; b_re_col=[]; b_co_col=[];
    for s = 1:nSubjects
        for v = 1:nVisits
            subj_col = [subj_col; s];
            grp_col  = [grp_col;  group(s)];
            vis_col  = [vis_col;  v];
            %This can be done by simply indexing out
            %all_betas_Reactive(:,:,m) and flatten it use reshape but the
            %double for loop way makes sure our sub, visit, group labels
            %are lined up correclty for each row.
            b_re_col = [b_re_col; all_betas_Reactive(s,v,m)];
            b_co_col = [b_co_col; all_betas_Contextual(s,v,m)];
        end
    end
    T_full = table(categorical(subj_col), categorical(grp_col), categorical(vis_col), ...
        b_re_col, b_co_col, ...
        'VariableNames',{'Subject','Group','Visit','Beta_Reactive','Beta_Contextual'});

    % ── Identify low-VIF subjects for the PRIMARY analysis ───────────────
    %find for this muscle, subs with low VIF (the <= also filters out nans)
    lowvif_subs = squeeze(all_vif(:,1,m)) <= vif_threshold; %this is 42x1
    row_keep_lowVIF = lowvif_subs(subj_col); %ths subj_col is 84x1 bc both visits are there, this indexing allows the output to have correct # of rows (e.g., if subj_col = [1 1], the lowvif_subs value in location1 will be indexed out twice.
    T = T_full(row_keep_lowVIF,:);   % PRIMARY table = low-VIF subjects only

    %check if enough data is left to run 2-way ANOVA, general rule is >=2
    %data per cell for main effect, and >=30 per cell for interaction
    %count remaining values per group and per visit
    cell_counts = [sum(T.Group == categorical(1) & T.Visit == categorical(1)),...
        sum(T.Group == categorical(1) & T.Visit == categorical(2)),...
        sum(T.Group == categorical(2) & T.Visit == categorical(1)),...
        sum(T.Group == categorical(2) & T.Visit == categorical(2))];
   	                  
    if any(cell_counts <=2) %not enough data to do anything,
        warning('Stage2:insufficientPrimary', ...
            'Muscle %d: insufficient low-VIF subjects for primary model (cell counts (in order: group1visit1, group1visit2, group2visit1, group2visit2 = [%d %d %d %d]). Skipping muscle.', ...
            m, cell_counts(1), cell_counts(2),cell_counts(3), cell_counts(4));
        continue
    end

    % ── PRIMARY LME via R (Satterthwaite df + effectsize package) ─────────
    %
    % getEffectSizes_fromR aexpects to fit a model:  Beta ~ Group * Visit + (1|Subject)
    %Set up a T table with column Beta for the current regressor (react
    %first then contextual). Both model fitting and effect size were taken
    %from R for consistency. The R output (beta estimates ) agrees with
    %MATLAB fitlm up to 0.1 or 0.01 (very close).
    % For the Contextual model we temporarily rename that column.
    fprintf('     [R] Reactive model (low-VIF primary)...\n');
    T_react = T;
    T_react.Beta = T_react.Beta_Reactive;
    [betas_Re, effsz_Re] = emgAnalysis.aiUtils.obsolete_getEffectSizes_fromR(T_react, printRRes, plotRRes);
%     temp = fitlme(T,'Beta_Reactive ~ Group * Visit + (1|Subject)')
    clear T_react
    
    T_context = T;
    T_context.Beta = T_context.Beta_Contextual;     % rename for R call
    fprintf('     [R] Contextual model (low-VIF primary)...\n');
    [betas_Co, effsz_Co] = emgAnalysis.aiUtils.obsolete_getEffectSizes_fromR(T_context, printRRes, plotRRes);
    clear T_context

    % Get Row indices of the grp, visit, and interaction terms from the struct returned by R (factor coding: reference = level 1)
    idx_grp = findTerm(betas_Re.term, 'Group2');
    idx_vis = findTerm(betas_Re.term, 'Visit2');
    idx_int = findTerm(betas_Re.term, 'Group2:Visit2');
    
    if isempty(idx_grp) || isempty(idx_vis) || isempty(idx_int)
        warning('Stage2:termNotFound', ...
            'Muscle %d: one or more fixed-effect terms not found in R output. Skipping.', m);
        continue
    end

    % ── Fixed effects — Reactive (PRIMARY = low-VIF)
    est_interact_Reactive(m) = betas_Re.estimate(idx_int); p_interact_Reactive(m) = betas_Re.p_val(idx_int);
    est_vis_Reactive(m) = betas_Re.estimate(idx_vis); p_vis_Reactive(m) = betas_Re.p_val(idx_vis);
    est_grp_Reactive(m) = betas_Re.estimate(idx_grp); p_grp_Reactive(m) = betas_Re.p_val(idx_grp);
    obs_t_interact_Re(m)     = betas_Re.t_val(idx_int); %t-test value of the beta from the 2-way anova model in R
    obs_t_vis_Re(m)     = betas_Re.t_val(idx_vis);
    obs_t_grp_Re(m)     = betas_Re.t_val(idx_grp);

    % ── Fixed effects — Contextual (PRIMARY = low-VIF)
    est_interact_Contextual(m) = betas_Co.estimate(idx_int); p_interact_Contextual(m) = betas_Co.p_val(idx_int);
    est_vis_Contextual(m) = betas_Co.estimate(idx_vis); p_vis_Contextual(m) = betas_Co.p_val(idx_vis);
    est_grp_Contextual(m) = betas_Co.estimate(idx_grp); p_grp_Contextual(m) = betas_Co.p_val(idx_grp);
    obs_t_interact_Co(m)       = betas_Co.t_val(idx_int);
    obs_t_vis_Co(m)       = betas_Co.t_val(idx_vis);
    obs_t_grp_Co(m)       = betas_Co.t_val(idx_grp);

    % ── Extract effect sizes from R (unsigned, then signed by fixed-effect direction)
    %first find the row index to get effect size for grp, visit,
    %interaction effects.
    % R effectsize terms: 'Group', 'Visit', 'Group:Visit'
    es_grp_idx_r = findTerm(effsz_Re.terms, 'Group');
    es_vis_idx_r = findTerm(effsz_Re.terms, 'Visit');
    es_int_idx_r = findTerm(effsz_Re.terms, 'Group:Visit');

    if ~isempty(es_grp_idx_r) && ~isempty(es_vis_idx_r) && ~isempty(es_int_idx_r)

        % ── Helper: extract raw (unsigned) value + CI for one measure/index
        %go to a field with name fld and index out the correct row, e.g.,
        %effsz_Re.eta_sq(1) where fld = 'eta_sq' and idx = 1
        getRaw    = @(es, fld,      idx) es.(fld)(idx);
        getRawCI  = @(es, fld_ci,   idx) es.([fld_ci])(idx,:);

        % ── Store all three measures for both predictors ──────────────────
        measures = { ...
            'etasq',    'eta_sq',    'eta_sq_ci';   ...
            'cohensf',  'cohens_f',  'cohens_f_ci'; ...
            'omegasq',  'omega_sq',  'omega_sq_ci'};

        effsz_pair = {effsz_Re, effsz_Co};
        pred_names = {'Reactive','Contextual'};
        eff_names  = {'int','grp','vis'};
        es_idx_r   = [es_int_idx_r, es_grp_idx_r, es_vis_idx_r];   % matches order below in est_vals
        est_vals   = [ ...
            est_interact_Reactive(m),   est_grp_Reactive(m),   est_vis_Reactive(m);   ...
            est_interact_Contextual(m), est_grp_Contextual(m), est_vis_Contextual(m)];

        for pi = 1:2                          % predictor index, loop through react, then context
            effsz_cur = effsz_pair{pi};
            pred      = pred_names{pi};

            for ei = 1:3                      % effect index (int / grp / vis)
                eff    = eff_names{ei};
                sgn    = sign(est_vals(pi, ei));
                r_idx  = es_idx_r(ei); %row index to get the current effect's effect size and CI

                for mi = 1:size(measures,1)   % measure index
                    prefix   = measures{mi,1};
                    fld      = measures{mi,2};
                    fld_ci   = measures{mi,3};

                    %extract value from the structs returned by R for each
                    %effect
                    raw_val = getRaw(effsz_cur, fld, r_idx);
                    raw_ci  = getRawCI(effsz_cur, fld_ci, r_idx);

                    % Omega² can be slightly negative when the true effect is
                    % zero; clamp to zero before applying sign so the bar
                    % direction still tracks the fixed-effect sign.
                    if strcmp(prefix,'omegasq')
                        raw_val = max(raw_val, 0);
                        raw_ci  = max(raw_ci,  0);
                    end
                    
                    %assign value to a corresponding variable for each
                    %effect size, e.g., etasq_int_Reactive(m) = raw_val * sgn;
                    pt_name  = sprintf('%s_%s_%s',    prefix, eff, pred);
                    ci_name  = sprintf('%s_%s_%s_ci', prefix, eff, pred);
                    eval([pt_name '(m) = raw_val * sgn;']);        % signed point estimate
                    eval([ci_name '(m,:) = raw_ci;']);               % unsigned CI (always ≥ 0)
                end
            end
        end
    else
        warning('Stage2:esTermNotFound','Muscle %d: effect-size terms not found in R output.',m);
    end

    % ── Permutation null distribution (MATLAB fitlme — for FWER only) ────
    % Shuffle the subjects
    % Uses MATLAB's fitlme on the low-VIF samples (primary)
    % so the permuted and observed t-statistics are on the same scale.
    % The primary observed t-stats come from R above.
    %
    % Permute the GROUP labels at the subject level within the low-VIF
    % sample so the null preserves the low-VIF subject identities.
    subj_unique = unique(double(string(T.Subject)));   % subject IDs retained in primary
    n_subs    = numel(subj_unique);

    fprintf('\n     starting permutation test (low-VIF sample, n=%d)', n_subs);
    for p = 1:nPerm
        if mod(p,500) == 0, fprintf('\n     permutation: %d/%d',p,nPerm); end
        perm_idx = randperm(n_subs); %generate random order within 1:n_primary
        T_shuffleGrp = T;
        for ii = 1:n_subs %this is permute within visits (visit labels were not swapped)
            s_target = subj_unique(ii);
            s_source = subj_unique(perm_idx(ii));
            idx_s = T.Subject == categorical(s_target);
            %swap the group labels of target and source (ii will have ii's
            %data but perm_idx(ii)'s group label
            T_shuffleGrp.Group(idx_s) = T.Group(T.Subject == categorical(s_source));
            %can also just swap the visit labels
            %or can do full random permutation
        end
        lme_p_re = fitlme(T_shuffleGrp,'Beta_Reactive ~ Group * Visit + (1|Subject)');
        lme_p_co = fitlme(T_shuffleGrp,'Beta_Contextual ~ Group * Visit + (1|Subject)');
        [~,~,sp_re] = fixedEffects(lme_p_re);
        [~,~,sp_co] = fixedEffects(lme_p_co);
        perm_t_int_Re(p,m) = sp_re.tStat(4); perm_t_int_Co(p,m) = sp_co.tStat(4);
        perm_t_vis_Re(p,m) = sp_re.tStat(3); perm_t_vis_Co(p,m) = sp_co.tStat(3);
        perm_t_grp_Re(p,m) = sp_re.tStat(2); perm_t_grp_Co(p,m) = sp_co.tStat(2);
        
        %TODO------- to finish and fix here to support 3 types of
        %permutations--------
        T_shuffleVisit = T;
        perm_idx = randperm(n_subs); %generate random order within 1:n_primary
        for ii = 1:n_subs
            s_target = subj_unique(ii);
            s_source = subj_unique(perm_idx(ii));
            idx_s = T.Subject == categorical(s_target);
            %swap the group labels of target and source (ii will have ii's
            %data but perm_idx(ii)'s group label
            T_shuffleGrp.Group(idx_s) = T.Group(T.Subject == categorical(s_source));
            %can also just swap the visit labels
            %or can do full random permutation
        end
        
        T_shuffleVisit = T;
        perm_idx = randperm(n_subs); %generate random order within 1:n_primary
        for ii = 1:n_subs
            s_target = subj_unique(ii);
            s_source = subj_unique(perm_idx(ii));
            idx_s = T.Subject == categorical(s_target);
            %swap the group labels of target and source (ii will have ii's
            %data but perm_idx(ii)'s group label
            T_shuffleGrp.Group(idx_s) = T.Group(T.Subject == categorical(s_source));
            %can also just swap the visit labels
            %or can do full random permutation
        end
        %TODO   end ------- to finish and fix here to support 3 types of
        %permutations--------
        
    end
    toc
    
    % ── FULL-DATA SENSITIVITY LME (all subjects, no VIF exclusion) ──────────
    % Stored in vif_* variable names per the established convention.
    grp_counts_full = [sum(T_full.Group == categorical(1)), ...
                       sum(T_full.Group == categorical(2))];

    if all(grp_counts_full >= 3) && height(T_full) >= 8
        try
            fprintf('     [R] Full-data Reactive model (sensitivity)...\n');
            [betas_Re_v, ~] = emgAnalysis.aiUtils.obsolete_getEffectSizes_fromR(T_full, printRRes, plotRRes);
            T_full_co = T_full;
            T_full_co.Beta_Reactive = T_full_co.Beta_Contextual;
            fprintf('     [R] Full-data Contextual model (sensitivity)...\n');
            [betas_Co_v, ~] = emgAnalysis.aiUtils.obsolete_getEffectSizes_fromR(T_full_co, printRRes, plotRRes);

            idx_grp_v = findTerm(betas_Re_v.term, 'Group2');
            idx_vis_v = findTerm(betas_Re_v.term, 'Visit2');
            idx_int_v = findTerm(betas_Re_v.term, 'Group2:Visit2');

            if ~isempty(idx_grp_v) && ~isempty(idx_vis_v) && ~isempty(idx_int_v)
                vif_est_int_Re(m) = betas_Re_v.estimate(idx_int_v); vif_p_int_Re(m) = betas_Re_v.p_val(idx_int_v);
                vif_est_vis_Re(m) = betas_Re_v.estimate(idx_vis_v); vif_p_vis_Re(m) = betas_Re_v.p_val(idx_vis_v);
                vif_est_grp_Re(m) = betas_Re_v.estimate(idx_grp_v); vif_p_grp_Re(m) = betas_Re_v.p_val(idx_grp_v);

                vif_est_int_Co(m) = betas_Co_v.estimate(idx_int_v); vif_p_int_Co(m) = betas_Co_v.p_val(idx_int_v);
                vif_est_vis_Co(m) = betas_Co_v.estimate(idx_vis_v); vif_p_vis_Co(m) = betas_Co_v.p_val(idx_vis_v);
                vif_est_grp_Co(m) = betas_Co_v.estimate(idx_grp_v); vif_p_grp_Co(m) = betas_Co_v.p_val(idx_grp_v);
            end

            vif_n_nonnan_inmodel(m,:) = [ ...
                sum(T_full.Group == categorical(1) & ~isnan(T_full.Beta_Reactive) & ~isnan(T_full.Beta_Contextual)), ...
                sum(T_full.Group == categorical(2) & ~isnan(T_full.Beta_Reactive) & ~isnan(T_full.Beta_Contextual))];

        catch ME
            fprintf('  [Full-data sens] Muscle %d: R call failed (%s)\n',m,ME.message);
        end
    else
        fprintf('  [Full-data sens] Muscle %d: skipped (insufficient n)\n',m);
    end
end
fprintf('\n=== Stage 2 Complete ===\n');
toc


%% TODO: 1. low VIF only should be the primary, and sensitivity should be
%with VIF
%2. modify the figure to plot sample size in panel 1 for each group, then
%interaction effect size; 3 rows, 4 columns (col1 and 4 are sample size
%which will be repeatded for each row, row1 = interaction, row2= main
%effect of age, row3 = main effect of size, for the muscles with
%significant interaction, write inter on the row and do not plot main
%effect.
%3. modify the raw bar plots to add individual dots (connect lines as an
%optional flag), in the middle 2 pannels, add the interaction effect size
%bar too when there is interacton.
%4. add raw traces plot to show 1 row per muscle: 8 columns: 1st OA: col1:
%early 6-# for day1 and col2: day 3, col3: early (2-5 strides) day1, col4:
%SS of day3; then repeat column5-8 for YA  to visualize if there is enough
%low VIF, does the fitted results match our intuition.
%5. add raw trace plot to show per muscle, 4 columns: 1 baseline, 2 SS of
%day3; repeat for OA first then YA. 
%6. add raw trace plot to see key contrast we care about.
% generate new plots per muscle (5 rows per figure, total of 4 figures for 20 muscles, here both groups are plotted together), using the stride choice of the ys determined above (from angle time constant analysis).
% 			1. Column1: (OA post-pre) - (YA post -pre), 
% 			2. Column 2-3 post-pre per group, for group effect
% Column 4-5 per session, OA-YA for session effect
%this is not the same as what we are comparing since we have the betas, but
%the rationale is that if the beta shows any significnace, the raw data
%should be different. If the raw data looks exactly the same perhaps we
%wouldn't expect the betas to be any different. 
%% Step 3.1 MULTIPLE COMPARISON CORRECTION — PRIMARY
fprintf('\n==========================================================\n');
fprintf('  MULTIPLE COMPARISON CORRECTION — PRIMARY\n');
fprintf('==========================================================\n');

fdr_int = emgAnalysis.aiUtils.bh_fdr([p_interact_Reactive; p_interact_Contextual], alpha);
fdr_vis = emgAnalysis.aiUtils.bh_fdr([p_vis_Reactive; p_vis_Contextual], alpha);
fdr_grp = emgAnalysis.aiUtils.bh_fdr([p_grp_Reactive; p_grp_Contextual], alpha);

%index out the multiple correction corrected value and put them into each
%variable's struct.
fdr_int_Reactive   = emgAnalysis.aiUtils.obsolete_subset_fdr(fdr_int, 1:nMuscles);
fdr_int_Contextual = emgAnalysis.aiUtils.obsolete_subset_fdr(fdr_int, (nMuscles+1):2*nMuscles);
fdr_vis_Reactive   = emgAnalysis.aiUtils.obsolete_subset_fdr(fdr_vis, 1:nMuscles);
fdr_vis_Contextual = emgAnalysis.aiUtils.obsolete_subset_fdr(fdr_vis, (nMuscles+1):2*nMuscles);
fdr_grp_Reactive   = emgAnalysis.aiUtils.obsolete_subset_fdr(fdr_grp, 1:nMuscles);
fdr_grp_Contextual = emgAnalysis.aiUtils.obsolete_subset_fdr(fdr_grp, (nMuscles+1):2*nMuscles);

fwer_int_all = emgAnalysis.aiUtils.obsolete_perm_fwer([obs_t_interact_Re; obs_t_interact_Co],[perm_t_int_Re, perm_t_int_Co]);
fwer_vis_all = emgAnalysis.aiUtils.obsolete_perm_fwer([obs_t_vis_Re; obs_t_vis_Co],[perm_t_vis_Re, perm_t_vis_Co]);
fwer_grp_all = emgAnalysis.aiUtils.obsolete_perm_fwer([obs_t_grp_Re; obs_t_grp_Co],[perm_t_grp_Re, perm_t_grp_Co]);

fwer_int_Reactive   = fwer_int_all(1:nMuscles);       fwer_int_Contextual = fwer_int_all((nMuscles+1):end);
fwer_vis_Reactive   = fwer_vis_all(1:nMuscles);       fwer_vis_Contextual = fwer_vis_all((nMuscles+1):end);
fwer_grp_Reactive   = fwer_grp_all(1:nMuscles);       fwer_grp_Contextual = fwer_grp_all((nMuscles+1):end);

%% Step 3.1.2 Multiple comparison correction — VIF-sensitivity
fdr_vif_int = emgAnalysis.aiUtils.bh_fdr([vif_p_int_Re; vif_p_int_Co], alpha);
fdr_vif_vis = emgAnalysis.aiUtils.bh_fdr([vif_p_vis_Re; vif_p_vis_Co], alpha);
fdr_vif_grp = emgAnalysis.aiUtils.bh_fdr([vif_p_grp_Re; vif_p_grp_Co], alpha);

fdr_vif_int_Re = emgAnalysis.aiUtils.obsolete_subset_fdr(fdr_vif_int, 1:nMuscles);
fdr_vif_int_Co = emgAnalysis.aiUtils.obsolete_subset_fdr(fdr_vif_int, (nMuscles+1):2*nMuscles);
fdr_vif_vis_Re = emgAnalysis.aiUtils.obsolete_subset_fdr(fdr_vif_vis, 1:nMuscles);
fdr_vif_vis_Co = emgAnalysis.aiUtils.obsolete_subset_fdr(fdr_vif_vis, (nMuscles+1):2*nMuscles);
fdr_vif_grp_Re = emgAnalysis.aiUtils.obsolete_subset_fdr(fdr_vif_grp, 1:nMuscles);
fdr_vif_grp_Co = emgAnalysis.aiUtils.obsolete_subset_fdr(fdr_vif_grp, (nMuscles+1):2*nMuscles);

%% Step 3.2  Select effect size measure for plotting

fprintf('\n=== Selecting effect size for figures: %s ===\n', effectSizePlot);

switch effectSizePlot
    case 'cohens_f'
        meas_prefix = 'cohensf';
        esShortLbl  = 'f';
        esThresh    = [0.10, 0.25, 0.40];   % small / medium / large (Cohen 1988)
        esThreshLbl = {'Small','Medium','Large'};
        esLabel     = "Cohen's \itf";
    case 'eta_sq'
        meas_prefix = 'etasq';
        esShortLbl  = '\eta^2_p';
        esThresh    = [0.01, 0.06, 0.14];   % small / medium / large (Cohen 1988)
        esThreshLbl = {'Small','Medium','Large'};
        esLabel     = 'Partial \eta^2';
    case 'omega_sq'
        meas_prefix = 'omegasq';
        esShortLbl  = '\omega^2_p';
        esThresh    = [0.01, 0.06, 0.14];   % small / medium / large (Cohen 1988)
        esThreshLbl = {'Small','Medium','Large'};
        esLabel     = 'Partial \omega^2';
    otherwise
        error('effectSizePlot must be ''cohens_f'' or ''eta_sq''');
end

for pred_ = {'Reactive','Contextual'}
    for eff_ = {'int','grp','vis'}
        src    = sprintf('%s_%s_%s',    meas_prefix, eff_{1}, pred_{1});
        src_ci = sprintf('%s_%s_%s_ci', meas_prefix, eff_{1}, pred_{1});
        dst    = sprintf('es_%s_%s',    eff_{1}, pred_{1});
        dst_ci = sprintf('es_%s_%s_ci', eff_{1}, pred_{1});
        eval([dst    ' = ' src    ';']);
        eval([dst_ci ' = ' src_ci ';']);
    end
end

%% Step 3.3  ========== RESULTS SUMMARY — PRIMARY ==========
fprintf('\n==========================================================\n');
fprintf('  RESULTS SUMMARY — PRIMARY\n');
fprintf('==========================================================\n');

fprintf('\n========== Reactive Recruitment ==========\n');
emgAnalysis.aiUtils.obsolete_print_results_table('Reactive','Group x Visit Interaction', ...
    est_interact_Reactive,p_interact_Reactive,fdr_int_Reactive,fwer_int_Reactive,es_int_Reactive,commonMuscles,alpha);
emgAnalysis.aiUtils.obsolete_print_results_table('Reactive','Visit Main Effect', ...
    est_vis_Reactive,p_vis_Reactive,fdr_vis_Reactive,fwer_vis_Reactive,[],commonMuscles,alpha);
emgAnalysis.aiUtils.obsolete_print_results_table('Reactive','Group Main Effect', ...
    est_grp_Reactive,p_grp_Reactive,fdr_grp_Reactive,fwer_grp_Reactive,[],commonMuscles,alpha);

fprintf('\n========== Contextual Recruitment ==========\n');
emgAnalysis.aiUtils.obsolete_print_results_table('Contextual','Group x Visit Interaction', ...
    est_interact_Contextual,p_interact_Contextual,fdr_int_Contextual,fwer_int_Contextual,es_int_Contextual,commonMuscles,alpha);
emgAnalysis.aiUtils.obsolete_print_results_table('Contextual','Visit Main Effect', ...
    est_vis_Contextual,p_vis_Contextual,fdr_vis_Contextual,fwer_vis_Contextual,[],commonMuscles,alpha);
emgAnalysis.aiUtils.obsolete_print_results_table('Contextual','Group Main Effect', ...
    est_grp_Contextual,p_grp_Contextual,fdr_grp_Contextual,fwer_grp_Contextual,[],commonMuscles,alpha);

%% Step 3.4 Stage2 primary model fixed effect sign (+ or - corresponding to 1 group is higher or 1 visit is higher, etc.)
fprintf('\n==========================================================\n');
fprintf('  DIRECTIONAL RESULTS (FDR < %.2f)\n',alpha);
fprintf('==========================================================\n');
fprintf('  Group (+)=%s>%s  Visit (+)=%s>%s  Interaction (+)=%sDelta>%sDelta\n', ...
    grpLabels{2},grpLabels{1},visLabels{2},visLabels{1},grpLabels{2},grpLabels{1});

for ename = {'Group x Visit Interaction','Visit Main Effect','Group Main Effect'}
    fprintf('\n--- %s ---\n',ename{1});
    fprintf('%-6s  Re(+) Re(-) Co(+) Co(-)\n','');
    switch ename{1}
        case 'Group x Visit Interaction'
            fR=fdr_int_Reactive; eR=est_interact_Reactive; fC=fdr_int_Contextual; eC=est_interact_Contextual;
        case 'Visit Main Effect'
            fR=fdr_vis_Reactive; eR=est_vis_Reactive; fC=fdr_vis_Contextual; eC=est_vis_Contextual;
        case 'Group Main Effect'
            fR=fdr_grp_Reactive; eR=est_grp_Reactive; fC=fdr_grp_Contextual; eC=est_grp_Contextual;
    end
    fprintf('FDR:   %-5d %-5d %-5d %-5d\n', ...
        sum(fR.sig & eR>0),sum(fR.sig & eR<0),sum(fC.sig & eC>0),sum(fC.sig & eC<0));
end

%% Step 3.5 ========== Primary model fit visualization: 1. heatmap with fixed effect signs, magnitude and significance after correction ==========
est_matrix_Re = [est_interact_Reactive,   est_vis_Reactive,   est_grp_Reactive];
sig_mask_Re   = [fdr_int_Reactive.sig,fdr_vis_Reactive.sig,fdr_grp_Reactive.sig];
est_matrix_Co = [est_interact_Contextual, est_vis_Contextual, est_grp_Contextual];
sig_mask_Co   = [fdr_int_Contextual.sig,fdr_vis_Contextual.sig,fdr_grp_Contextual.sig];

xLabels = { ...
    sprintf('Grp×Vis(+:\\Delta%s>\\Delta%s)',grpLabels{2},grpLabels{1}), ...
    sprintf('Visit(+:%s>%s)',visLabels{2},visLabels{1}), ...
    sprintf('Group(+:%s>%s)',grpLabels{2},grpLabels{1})};
nEffects  = 3;
msPerLeg  = nMuscles/2;

fig = figure('Name','FDR Results Overview','Position',[100 100 1100 700]);
for legs = 1:2
    for panel = 1:2
        ax = subplot(2,2,legs + (panel-1)*2);
        if panel==1; est_matrix=est_matrix_Re; sig_mask=sig_mask_Re; ptitle='Reactive Recruitment';
        else;        est_matrix=est_matrix_Co; sig_mask=sig_mask_Co; ptitle='Contextual Recruitment'; end
        mIdx = (1:msPerLeg) + (legs-1)*msPerLeg;
        imagesc(est_matrix(mIdx,:));
        colormap(ax,emgAnalysis.aiUtils.obsolete_redblue(256));
        mx=max(abs(est_matrix(mIdx,:)),[],'all');
        if mx>0, caxis(ax,[-mx,mx]); end
        colorbar(ax); hold(ax,'on');
        for mi=mIdx
            mi_loc = mi-(legs-1)*msPerLeg;
            for ei=1:nEffects
                if sig_mask(mi,ei)
                    rectangle('Position',[ei-0.5,mi_loc-0.5,1,1],'EdgeColor','k','LineWidth',3,'FaceColor','none');
                    text(ax,ei,mi_loc,sprintf('%.2f',est_matrix(mi,ei)),'HorizontalAlignment','center','VerticalAlignment','middle','Color','k','FontSize',7,'FontWeight','bold');
                else
                    text(ax,ei,mi_loc,sprintf('%.2f',est_matrix(mi,ei)),'HorizontalAlignment','center','VerticalAlignment','middle','Color',[0.55 0.55 0.55],'FontSize',6);
                end
            end
        end
        hold(ax,'off');
        set(ax,'XTick',1:nEffects,'XTickLabel',{},'YTick',1:msPerLeg,'YTickLabel',cellstr(commonMuscles(mIdx)),'TickLength',[0 0],'Box','on');
        ylabel(ax,'Muscle'); title(ax,ptitle);
        if panel==2
            xticklabels(ax,xLabels); ax.XTickLabelRotation=0;
        end
    end
end
sgtitle('LME Fixed Effect Estimates (Primary)  |  bold border = FDR significant','FontSize',11,'FontWeight','bold');
if saveResAndFigure
    saveas(fig,[resDir 'stage2_fixedeffects_heatmap_fdr_results']);
    saveas(fig,[resDir 'stage2_fixedeffects_heatmap_fdr_results.png']);
end


%% Step 3.5.2. Primary model fit visualization 2: bar plot for interaction effect size per leg per regressor
% Bar direction reflects sign of fixed-effect estimate (OA∆ > YA∆ = positive).
% Thresholds shown are for the chosen effectSizePlot measure.
fig_int = figure('Name','Interaction Effect Sizes','Position',[100 100 800 500]);
for legs = 1:2
    mIdx = (1:msPerLeg) + (legs-1)*msPerLeg;
    subplot(2,2,legs);
    barh(1:msPerLeg, es_int_Reactive(mIdx), 'FaceColor',[0.5 0.5 0.5]); hold on;
    si = find(fdr_int_Reactive.sig(mIdx));
    barh(si, es_int_Reactive(mIdx(si)), 'FaceColor',[0.8 0.2 0.2]);
    xlabel(sprintf('%s  (+=%s\\Delta>%s\\Delta)', char(esLabel), grpLabels{2}, grpLabels{1}));
    ylabel('Muscle'); title(sprintf('Reactive — Interaction (%s)', char(esLabel)));
    % Reference lines (signed, since bars can be negative)
    xline([ esThresh(2), -esThresh(2)],'k:', 'LineWidth',1.2);
    xline([ esThresh(3), -esThresh(3)],'k--','LineWidth',1.2);
    xline(0,'k-');
    text(esThresh(2),  msPerLeg+0.4, esThreshLbl{2}, 'FontSize',7,'HorizontalAlignment','center');
    text(esThresh(3),  msPerLeg+0.4, esThreshLbl{3}, 'FontSize',7,'HorizontalAlignment','center');
    hold off;
    yticks(1:msPerLeg); yticklabels(cellstr(commonMuscles(mIdx)));
    ax = gca(); ax.YDir = 'reverse';

    subplot(2,2,legs+2);
    barh(1:msPerLeg, es_int_Contextual(mIdx), 'FaceColor',[0.5 0.5 0.5]); hold on;
    si = find(fdr_int_Contextual.sig(mIdx));
    barh(si, es_int_Contextual(mIdx(si)), 'FaceColor',[0.2 0.4 0.8]);
    xlabel(sprintf('%s  (+=%s\\Delta>%s\\Delta)', char(esLabel), grpLabels{2}, grpLabels{1}));
    ylabel('Muscle'); title(sprintf('Contextual — Interaction (%s)', char(esLabel)));
    xline([ esThresh(2), -esThresh(2)],'k:', 'LineWidth',1.2);
    xline([ esThresh(3), -esThresh(3)],'k--','LineWidth',1.2);
    xline(0,'k-');
    text(esThresh(2), msPerLeg+0.4, esThreshLbl{2}, 'FontSize',7,'HorizontalAlignment','center');
    text(esThresh(3), msPerLeg+0.4, esThreshLbl{3}, 'FontSize',7,'HorizontalAlignment','center');
    hold off;
    yticks(1:msPerLeg); yticklabels(cellstr(commonMuscles(mIdx)));
    ax = gca(); ax.YDir = 'reverse';
end
sgtitle(sprintf('Group × Visit Interaction Effect Sizes (Primary)  [%s]\n(+)=%s\\Delta>%s\\Delta  |  colored = FDR sig', ...
    char(esLabel), grpLabels{2}, grpLabels{1}), 'FontSize',10,'FontWeight','bold');
if saveResAndFigure
    saveas(fig_int,[resDir 'stage2_effectsize_interaction_' effectSizePlot]);
    saveas(fig_int,[resDir 'stage2_effectsize_interaction_' effectSizePlot '.png']);
end

%% Step 3.5.3. Primary model fit visualization 3: bar plot to see all effects + effect size visual
plotScatter = false;
colD_grp = [0.35 0.15 0.55];
colD_vis = [0.10 0.55 0.35];
yD_grp = 2.0; yD_vis = 1.0; yLimD = [0.3, 2.7]; dBW = 0.40;

colOA    = [11  114 185]./255;
colYA    = [214  84  39]./255;
bWidth   = 0.55;
yOA      = [4.0, 3.0];
yYA      = [2.0, 1.0];
yLimBeta = [0.2, 5.3];

for regressors = {'Reactive','Contextual'}
    cur_betas  = eval(['all_betas_' regressors{1}]);
    es_int_cur = eval(['es_int_' regressors{1}]);
    es_grp_cur = eval(['es_grp_' regressors{1}]);
    es_vis_cur = eval(['es_vis_' regressors{1}]);

    mu_Re = nan(nMuscles,nVisits,2);
    sd_Re = nan(nMuscles,nVisits,2);
    for m = 1:nMuscles
        for v = 1:nVisits
            for g = 1:2
                vals = cur_betas(group==g,v,m);
                mu_Re(m,v,g) = mean(vals,'omitnan');
                sd_Re(m,v,g) = std(vals,'omitnan');
            end
        end
    end

    fdr_int_cur = eval(['fdr_int_' regressors{1}]);
    fdr_vis_cur = eval(['fdr_vis_' regressors{1}]);
    fdr_grp_cur = eval(['fdr_grp_' regressors{1}]);

    % est_grp / est_vis for current regressor (used as sign reference in labels)
    est_grp_cur = eval(['est_grp_' regressors{1}]);
    est_vis_cur = eval(['est_vis_' regressors{1}]);

    fig_bv = figure('Name',[regressors{1} ' Betas — Group x Visit'], ...
        'Position',[50 50 1550 950]);
    tl = tiledlayout(msPerLeg,6,'TileSpacing','compact','Padding','tight');
    title(tl, sprintf('%s \\beta — Mean±SD  |  Filled=Pre, Outline=Post  |  Col 3&6: %s (■purple=grp  ■teal=vis; shown when main sig, no interaction)', ...
        regressors{1}, char(esLabel)), ...
        'FontSize',13,'FontWeight','bold');

    axC12=gobjects(msPerLeg,1); axC3=gobjects(msPerLeg,1);
    axC45=gobjects(msPerLeg,1); axC6=gobjects(msPerLeg,1);
    leg_done=false;

    for li = 1:msPerLeg
        m1=li; m2=li+msPerLeg;
        for panel = 1:2
            if panel==1; ax_b=nexttile([1,2]); axC12(li)=ax_b; m_cur=m1;
            else;        ax_b=nexttile([1,2]); axC45(li)=ax_b; m_cur=m2; end
            hold(ax_b,'on'); ph=gobjects(0);

            for v = 1:nVisits
                if ~isnan(mu_Re(m_cur,v,2))
                    if v==1; h=barh(ax_b,yOA(v),mu_Re(m_cur,v,2),bWidth,'FaceColor',colOA,'EdgeColor',colOA,'DisplayName',[grpLabels{2} ' ' visLabels{1}]);
                    else;    h=barh(ax_b,yOA(v),mu_Re(m_cur,v,2),bWidth,'FaceColor','none','EdgeColor',colOA,'DisplayName',[grpLabels{2} ' ' visLabels{2}]); end
                    if panel==1, ph(end+1)=h; end
                    errorbar(ax_b,mu_Re(m_cur,v,2),yOA(v),sd_Re(m_cur,v,2),sd_Re(m_cur,v,2),'horizontal','Color',[0.3 0.3 0.3],'LineWidth',1,'CapSize',3,'HandleVisibility','off');
                end
                if ~isnan(mu_Re(m_cur,v,1))
                    if v==1; h=barh(ax_b,yYA(v),mu_Re(m_cur,v,1),bWidth,'FaceColor',colYA,'EdgeColor',colYA,'DisplayName',[grpLabels{1} ' ' visLabels{1}]);
                    else;    h=barh(ax_b,yYA(v),mu_Re(m_cur,v,1),bWidth,'FaceColor','none','EdgeColor',colYA,'DisplayName',[grpLabels{1} ' ' visLabels{2}]); end
                    if panel==1, ph(end+1)=h; end
                    e1=errorbar(ax_b,mu_Re(m_cur,v,1),yYA(v),sd_Re(m_cur,v,1),sd_Re(m_cur,v,1),'horizontal','Color',[0.3 0.3 0.3],'LineWidth',1,'CapSize',3,'DisplayName','SD');
                    if (panel==1 && v==2), ph(end+1)=e1; end
                end
            end
            if ~any(isnan(mu_Re(m_cur,:,2)))
                plot(ax_b,mu_Re(m_cur,:,2),yOA,'-o','Color',colOA*0.7,'LineWidth',1.5,'MarkerSize',4,'MarkerFaceColor',colOA*0.7,'MarkerEdgeColor','none','HandleVisibility','off');
            end
            if ~any(isnan(mu_Re(m_cur,:,1)))
                plot(ax_b,mu_Re(m_cur,:,1),yYA,'-o','Color',colYA*0.7,'LineWidth',1.5,'MarkerSize',4,'MarkerFaceColor',colYA*0.7,'MarkerEdgeColor','none','HandleVisibility','off');
            end
            xline(ax_b,0,':','Color',[0.6 0.6 0.6],'LineWidth',0.8,'HandleVisibility','off');
            ylim(ax_b,yLimBeta);
            set(ax_b,'YTick',mean([yYA,yOA]),'YTickLabel',char(commonMuscles(m_cur)), ...
                'YDir','normal','FontSize',13,'TickLength',[0 0],'Box','off');
            if li==msPerLeg; xlabel(ax_b,['\beta ' regressors{1}],'FontSize',13);
            else;            set(ax_b,'XTickLabel',{}); end
            if ~leg_done && panel==1 && ~isempty(ph)
                legend(ax_b,ph,'Location','northoutside','Orientation','horizontal','NumColumns',2,'FontSize',11);
                leg_done=true;
            end
            hold(ax_b,'off');

            % ── Effect size tile ─────────────────────────────────────────
            ax_es=nexttile;
            if panel==1; axC3(li)=ax_es; else; axC6(li)=ax_es; end
            hold(ax_es,'on');
            if li==1
                xline(ax_es, [ esThresh(2), -esThresh(2)],'k:', esThreshLbl{2},'LineWidth',1.2);
                xline(ax_es, [ esThresh(3), -esThresh(3)],'k--',esThreshLbl{3},'LineWidth',1.2);
            else
                xline(ax_es, [ esThresh(2), -esThresh(2)],'k:','LineWidth',1.2);
                xline(ax_es, [ esThresh(3), -esThresh(3)],'k--','LineWidth',1.2);
                xline(ax_es, 0,'k-');
            end

            noInt  = ~fdr_int_cur.sig(m_cur);
            sigGrp = fdr_grp_cur.sig(m_cur);
            sigVis = fdr_vis_cur.sig(m_cur);
            yCentre = mean(yLimD);

            if ~noInt
                text(ax_es,0,yCentre,'* interaction','FontSize',11,'FontWeight','bold','Color',colD_grp*0.7,'HorizontalAlignment','center','VerticalAlignment','middle');
            elseif sigGrp || sigVis
                if sigGrp
                    barh(ax_es,yD_grp,es_grp_cur(m_cur),dBW,'FaceColor',colD_grp,'EdgeColor','none');
                    text(ax_es,0,yD_grp,sprintf(' %s=%.2f',esShortLbl,es_grp_cur(m_cur)), ...
                        'FontSize',11,'Color',colD_grp*0.8,'HorizontalAlignment','left','VerticalAlignment','middle');
                end
                if sigVis
                    barh(ax_es,yD_vis,es_vis_cur(m_cur),dBW,'FaceColor',colD_vis,'EdgeColor','none');
                    text(ax_es,0,yD_vis,sprintf(' %s=%.2f',esShortLbl,es_vis_cur(m_cur)), ...
                        'FontSize',11,'Color',colD_vis*0.8,'HorizontalAlignment','left','VerticalAlignment','middle');
                end
            else
                text(ax_es,0,yCentre,'n/s','FontSize',11,'Color',[0.72 0.72 0.72],'HorizontalAlignment','center','VerticalAlignment','middle');
            end

            ytickVals={}; ytickLbls={};
            %put vis first because if both vig and grp are significant, i
            %want my ytick val to be sorted in order 1,2
            if noInt&&sigVis, ytickVals{end+1}=yD_vis; ytickLbls{end+1}='*vis'; end
            if noInt&&sigGrp, ytickVals{end+1}=yD_grp; ytickLbls{end+1}='*grp'; end

            ylim(ax_es,yLimD);
            set(ax_es,'YTick',[ytickVals{:}],'YTickLabel',ytickLbls,'FontSize',13,'TickLength',[0 0],'Box','off');
            if li==1;        title(ax_es, esLabel, 'FontSize',13,'FontWeight','bold'); end
            if li==msPerLeg; xlabel(ax_es,esShortLbl,'FontSize',13);
            else;            set(ax_es,'XTickLabel',{}); end
            hold(ax_es,'off');
        end
    end
    linkaxes([axC12;axC45],'x');
    linkaxes([axC3; axC6],'x');

    if saveResAndFigure
        saveas(fig_bv,[resDir 'stage2_' regressors{1} '_betas_group_visit_' effectSizePlot]);
        saveas(fig_bv,[resDir 'stage2_' regressors{1} '_betas_group_visit_' effectSizePlot '.png']);
    end
end
toc

%% Step4. ======== Sensitivity Comparison: model with all data vs model without high VIF data points ========
%% Step 4.1 Printout report estimates sign change and how p-value and significant changed
%The values wont' be the same but ideally they should
%remain consistent to draw our conclusions (e.g., sign is the same, what
%used to signifciant in main model remains significant in the sensitivity
%model)
fprintf('\n==========================================================\n');
fprintf('  VIF-EXCLUSION SENSITIVITY ANALYSIS\n');
fprintf('  Stage 2 re-run excluding VIF > %.1f per muscle\n',vif_threshold);
fprintf('==========================================================\n');

effect_names_cmp  = {'Interaction','Visit','Group'};
prim_est_Re_all   = {est_interact_Reactive,   est_vis_Reactive,   est_grp_Reactive};
prim_p_Re_all     = {p_interact_Reactive,     p_vis_Reactive,     p_grp_Reactive};
prim_fdr_Re_all   = {fdr_int_Reactive,   fdr_vis_Reactive,   fdr_grp_Reactive};
vif_est_Re_all    = {vif_est_int_Re,     vif_est_vis_Re,     vif_est_grp_Re};
vif_p_Re_all      = {vif_p_int_Re,       vif_p_vis_Re,       vif_p_grp_Re};
vif_fdr_Re_all    = {fdr_vif_int_Re,     fdr_vif_vis_Re,     fdr_vif_grp_Re};

prim_est_Co_all   = {est_interact_Contextual, est_vis_Contextual, est_grp_Contextual};
prim_p_Co_all     = {p_interact_Contextual,   p_vis_Contextual,   p_grp_Contextual};
prim_fdr_Co_all   = {fdr_int_Contextual, fdr_vis_Contextual, fdr_grp_Contextual};
vif_est_Co_all    = {vif_est_int_Co,     vif_est_vis_Co,     vif_est_grp_Co};
vif_p_Co_all      = {vif_p_int_Co,       vif_p_vis_Co,       vif_p_grp_Co};
vif_fdr_Co_all    = {fdr_vif_int_Co,     fdr_vif_vis_Co,     fdr_vif_grp_Co};

% Build comparison table (rows = muscle × effect × predictor)
cmp_rows = {};
for e = 1:3
    for m = 1:nMuscles
        for pr = 1:2
            if pr == 1
                pEst = prim_est_Re_all{e}(m); pPval = prim_p_Re_all{e}(m);
                pSig = prim_fdr_Re_all{e}.sig(m);
                vEst = vif_est_Re_all{e}(m);  vPval = vif_p_Re_all{e}(m);
                vSig = vif_fdr_Re_all{e}.sig(m);
                predName = 'Reactive';
            else
                pEst = prim_est_Co_all{e}(m); pPval = prim_p_Co_all{e}(m);
                pSig = prim_fdr_Co_all{e}.sig(m);
                vEst = vif_est_Co_all{e}(m);  vPval = vif_p_Co_all{e}(m);
                vSig = vif_fdr_Co_all{e}.sig(m);
                predName = 'Contextual';
            end

            if isnan(vEst)
                chng = 'SKIP'; sign_chng = false;
            else
                sign_chng = sign(pEst) ~= sign(vEst);
                if     pSig && vSig  && ~sign_chng; chng = 'both_sig';
                elseif ~pSig && ~vSig;               chng = 'both_NS';
                elseif pSig  && ~vSig;               chng = 'sig->NS';
                elseif ~pSig && vSig;                chng = 'NS->sig';
                elseif sign_chng;                    chng = 'SIGN_FLIP';
                else;                                chng = 'both_NS';
                end
            end

            cmp_rows{end+1} = {char(commonMuscles(m)), effect_names_cmp{e}, predName, ...
                pEst, pPval, pSig, vEst, vPval, vSig, vif_n_excluded(m), ...
                vif_n_nonnan_inmodel(m,1), vif_n_nonnan_inmodel(m,2), sign_chng, chng};
        end
    end
end

cmpTbl = table( ...
    cellfun(@(r) r{1}, cmp_rows, 'UniformOutput',false)', ...
    cellfun(@(r) r{2}, cmp_rows, 'UniformOutput',false)', ...
    cellfun(@(r) r{3}, cmp_rows, 'UniformOutput',false)', ...
    cellfun(@(r) r{4}, cmp_rows)', ...
    cellfun(@(r) r{5}, cmp_rows)', ...
    cellfun(@(r) r{6}, cmp_rows)', ...
    cellfun(@(r) r{7}, cmp_rows)', ...
    cellfun(@(r) r{8}, cmp_rows)', ...
    cellfun(@(r) r{9}, cmp_rows)', ...
    cellfun(@(r) r{10}, cmp_rows)', ...
    cellfun(@(r) r{11}, cmp_rows)', ...
    cellfun(@(r) r{12}, cmp_rows)', ...
    cellfun(@(r) r{13}, cmp_rows)', ...
    cellfun(@(r) r{14}, cmp_rows, 'UniformOutput',false)', ...
    'VariableNames',{'Muscle','Effect','Predictor', ...
        'Prim_Est','Prim_p','Prim_FDRsig', ...
        'VIF_Est', 'VIF_p', 'VIF_FDRsig', ...
        'N_excluded(unique)',...
        ['N_nonnan_inModel_Grp_' grpLabels{1}],...
        ['N_nonnan_inModel_Grp_' grpLabels{2}],...
        'SignChange','ChangeCategory'});
%the excluded + n_inmodel may not be equal to 84 because the excluded is #
%subjects only without counting for sessions while in model is the actual
%data points which account for sessions.
% Print summary

fprintf('\n--- Change summary across muscles × effects × predictors ---\n');
cats = {'both_sig','both_NS','sig->NS','NS->sig','SIGN_FLIP','SKIP'};
for c = 1:numel(cats)
    fprintf('  %-12s : %d\n',cats{c},sum(strcmp(cmpTbl.ChangeCategory,cats{c})));
end

fprintf('\n--- Muscles with noteworthy changes (not both_sig / both_NS) ---\n');
notable = cmpTbl(~ismember(cmpTbl.ChangeCategory,{'both_sig','both_NS','SKIP'}),:);
if ~isempty(notable)
    disp(notable(:,{'Muscle','Effect','Predictor','Prim_Est','Prim_p','VIF_Est','VIF_p', ...
        ['N_nonnan_inModel_Grp_' grpLabels{1}], ['N_nonnan_inModel_Grp_' grpLabels{2}], 'ChangeCategory'}));
else
    fprintf('  None — primary results fully robust to VIF exclusion.\n');
end

if saveResAndFigure
    writetable(cmpTbl,[sensitivityDir 'stage2_vifSens_comparison_table.xlsx']);
    fprintf('\n  Comparison table saved.\n');
end

%% Step 4.2.1. Visual to compare primary vs high VIF exlucded model fit: scatter comparing full vs high VIF excluded model: plot estimates of the 2 models in x vs y, fill color and border color indicates significance change and sign change
% 6 panels (3 effects × 2 predictors); points coloured by change category

col_both_sig  = [0 0 0];
col_both_ns   = [0.75 0.75 0.75];
col_sig_ns    = [0.90 0.55 0.00];
col_ns_sig    = [0.20 0.70 0.30];
col_sign_flip = [0.85 0.10 0.10];
col_skip      = [0.95 0.95 0.95];

fig_sc = figure('Name','VIF-Excl Scatter Comparison','Position',[50 50 1200 700]);
tl_sc = tiledlayout(2,3,'TileSpacing','compact','Padding','tight');
title(tl_sc, ...
    'Primary vs VIF-excluded Estimates | black=bothSig  grey=bothNS  orange=sig→NS  green=NS→sig  | red border=signFlip', ...
    'FontSize',10,'FontWeight','bold');

eff_fields_Re  = {est_interact_Reactive,  est_vis_Reactive,  est_grp_Reactive};
eff_fields_Co  = {est_interact_Contextual,est_vis_Contextual,est_grp_Contextual};
vif_fields_Re  = {vif_est_int_Re,    vif_est_vis_Re,    vif_est_grp_Re};
vif_fields_Co  = {vif_est_int_Co,    vif_est_vis_Co,    vif_est_grp_Co};
fdr_prim_Re    = {fdr_int_Reactive,  fdr_vis_Reactive,  fdr_grp_Reactive};
fdr_prim_Co    = {fdr_int_Contextual,fdr_vis_Contextual,fdr_grp_Contextual};
fdr_vif_Re_all2= {fdr_vif_int_Re,   fdr_vif_vis_Re,    fdr_vif_grp_Re};
fdr_vif_Co_all2= {fdr_vif_int_Co,   fdr_vif_vis_Co,    fdr_vif_grp_Co};

panel_idx = 0;
for e = 1:3
    for pr = 1:2
        panel_idx = panel_idx + 1;
        ax = nexttile(tl_sc, panel_idx);
        hold(ax,'on');

        if pr == 1
            xd = eff_fields_Re{e}; yd = vif_fields_Re{e};
            fP = fdr_prim_Re{e};   fV = fdr_vif_Re_all2{e};
            predStr = 'Reactive';
        else
            xd = eff_fields_Co{e}; yd = vif_fields_Co{e};
            fP = fdr_prim_Co{e};   fV = fdr_vif_Co_all2{e};
            predStr = 'Contextual';
        end

        for m = 1:nMuscles
            if isnan(yd(m))
                %if this data point don't exist in the sensitivity analysis
                %(all excluded), plot just the x dot with the pale color
                %and no edge
                scatter(ax,xd(m),xd(m),50,col_skip,'MarkerEdgeColor','none','HandleVisibility','off');
                continue;
            end
            if     fP.sig(m) && fV.sig(m);  col = col_both_sig;
            elseif ~fP.sig(m)&& ~fV.sig(m); col = col_both_ns;
            elseif fP.sig(m) && ~fV.sig(m); col = col_sig_ns;
            elseif ~fP.sig(m)&& fV.sig(m);  col = col_ns_sig;
            else;                            col = col_both_ns;
            end
            edge_col = 'k';
            if sign(xd(m)) ~= sign(yd(m)), edge_col = col_sign_flip; end
            scatter(ax,xd(m),yd(m),55,col,'filled','MarkerEdgeColor',edge_col,'LineWidth',1.5,'HandleVisibility','off');
            text(ax,xd(m),yd(m),sprintf('  %d',m),'FontSize',6,'Color',[0.4 0.4 0.4]);
        end

        lim_vals = [xd; yd(~isnan(yd))];
        lims     = [min(lim_vals)*1.2, max(lim_vals)*1.2];
        if ~any(isnan(lims)) && diff(lims) > 0
            plot(ax,lims,lims,'k--','LineWidth',1);
        end
        xline(ax,0,':','Color','k','LineWidth',1);
        yline(ax,0,':','Color','k','LineWidth',1);
        xlabel(ax,'Primary estimate');
        ylabel(ax,'VIF-excluded estimate');
        title(ax,sprintf('%s — %s',effect_names_cmp{e},predStr),'FontSize',9);
        axis(ax,'square'); box(ax,'on');
        hold(ax,'off');
    end
end

lh = axes(fig_sc,'Position',[0.01,0.01,0.01,0.01],'Visible','off');
h  = [patch(lh,NaN,NaN,col_both_sig), patch(lh,NaN,NaN,col_both_ns), ...
      patch(lh,NaN,NaN,col_sig_ns),   patch(lh,NaN,NaN,col_ns_sig), ...
      patch(lh,NaN,NaN,col_sign_flip)];
legend(h,{'both sig','both NS','sig→NS','NS→sig','sign flip'}, ...
    'Location','southoutside','Orientation','horizontal','FontSize',9);

if saveResAndFigure
    saveas(fig_sc,[sensitivityDir 'stage2_vifSens_scatter_comparison']);
    saveas(fig_sc,[sensitivityDir 'stage2_vifSens_scatter_comparison.png']);
end

%% Step 4.2.2 (This is hard to process the figure in the above section is better.) Visual 2: primary vs sensitivity fit heatmap to compare fixed effect size and significance (black box) change (yellow box)
% Two-row heatmap: row 1 = primary, row 2 = VIF-excluded
% Sign changes flagged with a red overlay; sig→NS or NS→sig with yellow
result_sets(1).label      = 'Primary (all N)';
result_sets(1).est_mat_Re = [est_interact_Reactive,   est_vis_Reactive,   est_grp_Reactive];
result_sets(1).est_mat_Co = [est_interact_Contextual, est_vis_Contextual, est_grp_Contextual];
result_sets(1).sig_Re     = [fdr_int_Reactive.sig, fdr_vis_Reactive.sig, fdr_grp_Reactive.sig];
result_sets(1).sig_Co     = [fdr_int_Contextual.sig,fdr_vis_Contextual.sig,fdr_grp_Contextual.sig];

result_sets(2).label      = sprintf('VIF-excluded (VIF>%.0f removed)',vif_threshold);
result_sets(2).est_mat_Re = [vif_est_int_Re, vif_est_vis_Re, vif_est_grp_Re];
result_sets(2).est_mat_Co = [vif_est_int_Co, vif_est_vis_Co, vif_est_grp_Co];
result_sets(2).sig_Re     = [fdr_vif_int_Re.sig, fdr_vif_vis_Re.sig, fdr_vif_grp_Re.sig];
result_sets(2).sig_Co     = [fdr_vif_int_Co.sig, fdr_vif_vis_Co.sig, fdr_vif_grp_Co.sig];

for legs = 1:2
    mIdx = (1:msPerLeg) + (legs-1)*msPerLeg;
    fig_cmp = figure('Name',sprintf('VIF-Excl Comparison Leg%d',legs),'Position',[100 100 1200 700]);
    tl = tiledlayout(2,2,'TileSpacing','compact','Padding','tight');
    sgtitle(sprintf('Primary vs VIF-Excluded Sensitivity — Leg %d | Bold=FDR sig | Red=sign flip | Yellow=sig change',legs), ...
        'FontSize',10,'FontWeight','bold');

    for rs = 1:2
        for panel = 1:2 % panel 1 = Reactive, panel 2 = Contextual
            ax = nexttile;
            if panel==1
                est_m = result_sets(rs).est_mat_Re(mIdx,:);
                sig_m = result_sets(rs).sig_Re(mIdx,:);
                ptitle = ['Reactive — ' result_sets(rs).label];
            else
                est_m = result_sets(rs).est_mat_Co(mIdx,:);
                sig_m = result_sets(rs).sig_Co(mIdx,:);
                ptitle = ['Contextual — ' result_sets(rs).label];
            end

            imagesc(est_m);
            colormap(ax, emgAnalysis.aiUtils.obsolete_redblue(256));
            mx = max(abs(est_m(:)));
            if mx > 0, caxis(ax,[-mx,mx]); end
            colorbar(ax); hold(ax,'on');

            for mi_loc = 1:msPerLeg
                mi = mIdx(mi_loc);
                for ei = 1:nEffects
                    % Border colour encodes change category (only for row 2 = VIF)
                    if rs == 2
                        if panel==1
                            pEst_c = result_sets(1).est_mat_Re(mi,ei); pSig_c = result_sets(1).sig_Re(mi,ei);
                            vEst_c = result_sets(rs).est_mat_Re(mi,ei); vSig_c = result_sets(rs).sig_Re(mi,ei);
                        else
                            pEst_c = result_sets(1).est_mat_Co(mi,ei); pSig_c = result_sets(1).sig_Co(mi,ei);
                            vEst_c = result_sets(rs).est_mat_Co(mi,ei); vSig_c = result_sets(rs).sig_Co(mi,ei);
                        end
                        if ~isnan(vEst_c) && sign(pEst_c) ~= sign(vEst_c)
                            bdr = [0.9 0.1 0.1]; lw = 3;
                        elseif ~isnan(vEst_c) && (pSig_c ~= vSig_c)
                            bdr = [0.9 0.7 0.0]; lw = 2.5;
                        elseif sig_m(mi_loc,ei)
                            bdr = [0 0 0];       lw = 2.5;
                        else
                            bdr = []; lw = 0;
                        end
                    else
                        bdr = sig_m(mi_loc,ei)*[0 0 0]; lw = 2.5*sig_m(mi_loc,ei);
                        if ~sig_m(mi_loc,ei), bdr=[]; lw=0; end
                    end

                    if ~isempty(bdr) && lw > 0
                        rectangle('Position',[ei-0.5,mi_loc-0.5,1,1],'EdgeColor',bdr,'LineWidth',lw,'FaceColor','none');
                    end
                    txtcol = [0.55 0.55 0.55];
                    if sig_m(mi_loc,ei), txtcol=[0 0 0]; end
                    if ~isnan(est_m(mi_loc,ei))
                        text(ax,ei,mi_loc,sprintf('%.2f',est_m(mi_loc,ei)), ...
                            'HorizontalAlignment','center','VerticalAlignment','middle', ...
                            'Color',txtcol,'FontSize',7, ...
                            'FontWeight',emgAnalysis.aiUtils.obsolete_ternary(sig_m(mi_loc,ei),'bold','normal'));
                    else
                        text(ax,ei,mi_loc,'—','HorizontalAlignment','center','VerticalAlignment','middle','Color',[0.8 0.8 0.8],'FontSize',7);
                    end
                end
            end
            hold(ax,'off');
            set(ax,'XTick',1:nEffects,'XTickLabel',xLabels,'XTickLabelRotation',0, ...
                'YTick',1:msPerLeg,'YTickLabel',cellstr(commonMuscles(mIdx)), ...
                'TickLength',[0 0],'Box','on','FontSize',8);
            title(ax,ptitle,'FontSize',9); ylabel(ax,'Muscle');
        end
    end

    if saveResAndFigure
        saveas(fig_cmp,[sensitivityDir sprintf('stage2_vifSens_heatmap_leg%d',legs)]);
        saveas(fig_cmp,[sensitivityDir sprintf('stage2_vifSens_heatmap_leg%d.png',legs)]);
    end
end

%% Step 4.3 VIF-excluded beta bars (same layout as primary; significance = VIF-excl FDR)
% Effect sizes reuse primary ES values (same OLS betas, same R calls).
vif_fdr_all = { ...
    {fdr_vif_int_Re, fdr_vif_vis_Re, fdr_vif_grp_Re}, ...
    {fdr_vif_int_Co, fdr_vif_vis_Co, fdr_vif_grp_Co}};
vif_es_int = {es_int_Reactive, es_int_Contextual};
vif_es_grp = {es_grp_Reactive, es_grp_Contextual};
vif_es_vis = {es_vis_Reactive, es_vis_Contextual};

for regressors = {'Reactive','Contextual'}
    ridx      = 1 + strcmp(regressors{1},'Contextual');
    cur_betas = eval(['all_betas_' regressors{1}]);

    mu_vif = nan(nMuscles,nVisits,2);
    sd_vif = nan(nMuscles,nVisits,2);
    for m = 1:nMuscles
        highVIF_s = squeeze(all_vif(:,1,m)) > vif_threshold;
        highVIF_s(isnan(squeeze(all_vif(:,1,m)))) = false;
        for v = 1:nVisits
            for g = 1:2
                keep = group==g & ~highVIF_s;
                vals = cur_betas(keep,v,m);
                mu_vif(m,v,g) = mean(vals,'omitnan');
                sd_vif(m,v,g) = std(vals,'omitnan');
            end
        end
    end

    fdr_int_cur = vif_fdr_all{ridx}{1};
    fdr_vis_cur = vif_fdr_all{ridx}{2};
    fdr_grp_cur = vif_fdr_all{ridx}{3};
    es_int_cur  = vif_es_int{ridx};
    es_grp_cur  = vif_es_grp{ridx};
    es_vis_cur  = vif_es_vis{ridx};

    fig_bv = figure('Name',[regressors{1} ' VIF-excl Betas'],'Position',[50 50 1550 950]);
    tl = tiledlayout(msPerLeg,6,'TileSpacing','compact','Padding','tight');
    title(tl, sprintf('%s \\beta (VIF-excl) — Mean±SD  |  Filled=Pre, Outline=Post  |  %s significance = VIF-excl FDR', ...
        regressors{1}, char(esLabel)), 'FontSize',13,'FontWeight','bold');

    axC12=gobjects(msPerLeg,1); axC3=gobjects(msPerLeg,1);
    axC45=gobjects(msPerLeg,1); axC6=gobjects(msPerLeg,1);
    leg_done = false;

    for li = 1:msPerLeg
        m1 = li; m2 = li + msPerLeg;
        for panel = 1:2
            if panel==1; ax_b=nexttile([1,2]); axC12(li)=ax_b; m_cur=m1;
            else;        ax_b=nexttile([1,2]); axC45(li)=ax_b; m_cur=m2; end
            hold(ax_b,'on'); ph=gobjects(0);

            for v = 1:nVisits
                if ~isnan(mu_vif(m_cur,v,2))
                    if v==1; h=barh(ax_b,yOA(v),mu_vif(m_cur,v,2),bWidth,'FaceColor',colOA,'EdgeColor',colOA,'DisplayName',[grpLabels{2} ' ' visLabels{1}]);
                    else;    h=barh(ax_b,yOA(v),mu_vif(m_cur,v,2),bWidth,'FaceColor','none','EdgeColor',colOA,'DisplayName',[grpLabels{2} ' ' visLabels{2}]); end
                    if panel==1, ph(end+1)=h; end
                    errorbar(ax_b,mu_vif(m_cur,v,2),yOA(v),sd_vif(m_cur,v,2),sd_vif(m_cur,v,2),'horizontal','Color',[0.3 0.3 0.3],'LineWidth',1,'CapSize',3,'HandleVisibility','off');
                end
                if ~isnan(mu_vif(m_cur,v,1))
                    if v==1; h=barh(ax_b,yYA(v),mu_vif(m_cur,v,1),bWidth,'FaceColor',colYA,'EdgeColor',colYA,'DisplayName',[grpLabels{1} ' ' visLabels{1}]);
                    else;    h=barh(ax_b,yYA(v),mu_vif(m_cur,v,1),bWidth,'FaceColor','none','EdgeColor',colYA,'DisplayName',[grpLabels{1} ' ' visLabels{2}]); end
                    if panel==1, ph(end+1)=h; end
                    e1=errorbar(ax_b,mu_vif(m_cur,v,1),yYA(v),sd_vif(m_cur,v,1),sd_vif(m_cur,v,1),'horizontal','Color',[0.3 0.3 0.3],'LineWidth',1,'CapSize',3,'DisplayName','SD');
                    if (panel==1 && v==2), ph(end+1)=e1; end
                end
            end
            if ~any(isnan(mu_vif(m_cur,:,2)))
                plot(ax_b,mu_vif(m_cur,:,2),yOA,'-o','Color',colOA*0.7,'LineWidth',1.5,'MarkerSize',4,'MarkerFaceColor',colOA*0.7,'MarkerEdgeColor','none','HandleVisibility','off');
            end
            if ~any(isnan(mu_vif(m_cur,:,1)))
                plot(ax_b,mu_vif(m_cur,:,1),yYA,'-o','Color',colYA*0.7,'LineWidth',1.5,'MarkerSize',4,'MarkerFaceColor',colYA*0.7,'MarkerEdgeColor','none','HandleVisibility','off');
            end
            xline(ax_b,0,':','Color',[0.6 0.6 0.6],'LineWidth',0.8,'HandleVisibility','off');
            ylim(ax_b,yLimBeta);
            set(ax_b,'YTick',mean([yYA,yOA]),'YTickLabel', ...
                sprintf('%s(%s=%d,%s=%d)',char(commonMuscles(m_cur)), ...
                grpLabels{1},vif_n_nonnan_inmodel(m_cur,1), ...
                grpLabels{2},vif_n_nonnan_inmodel(m_cur,2)), ...
                'YDir','normal','FontSize',13,'TickLength',[0 0],'Box','off');
            if li==msPerLeg; xlabel(ax_b,['\beta ' regressors{1}],'FontSize',13);
            else;            set(ax_b,'XTickLabel',{}); end
            if ~leg_done && panel==1 && ~isempty(ph)
                legend(ax_b,ph,'Location','northoutside','Orientation','horizontal','NumColumns',2,'FontSize',11);
                leg_done=true;
            end
            hold(ax_b,'off');

            % ── Effect size tile ─────────────────────────────────────────
            ax_es = nexttile;
            if panel==1; axC3(li)=ax_es; else; axC6(li)=ax_es; end
            hold(ax_es,'on');
            if li==1
                xline(ax_es,[ esThresh(2),-esThresh(2)],'k:', esThreshLbl{2},'LineWidth',1.2);
                xline(ax_es,[ esThresh(3),-esThresh(3)],'k--',esThreshLbl{3},'LineWidth',1.2);
            else
                xline(ax_es,[ esThresh(2),-esThresh(2)],'k:','LineWidth',1.2);
                xline(ax_es,[ esThresh(3),-esThresh(3)],'k--','LineWidth',1.2);
                xline(ax_es,0,'k-');
            end

            noInt  = ~fdr_int_cur.sig(m_cur);
            sigGrp = fdr_grp_cur.sig(m_cur);
            sigVis = fdr_vis_cur.sig(m_cur);
            yCentre = mean(yLimD);

            if ~noInt
                text(ax_es,0,yCentre,'* interaction','FontSize',11,'FontWeight','bold', ...
                    'Color',colD_grp*0.7,'HorizontalAlignment','center','VerticalAlignment','middle');
            elseif sigGrp || sigVis
                if sigGrp
                    barh(ax_es,yD_grp,es_grp_cur(m_cur),dBW,'FaceColor',colD_grp,'EdgeColor','none');
                    text(ax_es,0,yD_grp,sprintf(' %s=%.2f',esShortLbl,es_grp_cur(m_cur)), ...
                        'FontSize',11,'Color',colD_grp*0.8,'HorizontalAlignment','left','VerticalAlignment','middle');
                end
                if sigVis
                    barh(ax_es,yD_vis,es_vis_cur(m_cur),dBW,'FaceColor',colD_vis,'EdgeColor','none');
                    text(ax_es,0,yD_vis,sprintf(' %s=%.2f',esShortLbl,es_vis_cur(m_cur)), ...
                        'FontSize',11,'Color',colD_vis*0.8,'HorizontalAlignment','left','VerticalAlignment','middle');
                end
            else
                text(ax_es,0,yCentre,'n/s','FontSize',11,'Color',[0.72 0.72 0.72],'HorizontalAlignment','center','VerticalAlignment','middle');
            end

            ytickVals={}; ytickLbls={};
            if noInt&&sigVis, ytickVals{end+1}=yD_vis; ytickLbls{end+1}='*vis'; end
            if noInt&&sigGrp, ytickVals{end+1}=yD_grp; ytickLbls{end+1}='*grp'; end

            ylim(ax_es,yLimD);
            set(ax_es,'YTick',[ytickVals{:}],'YTickLabel',ytickLbls,'FontSize',13,'TickLength',[0 0],'Box','off');
            if li==1;        title(ax_es, esLabel, 'FontSize',13,'FontWeight','bold'); end
            if li==msPerLeg; xlabel(ax_es, esShortLbl,'FontSize',13);
            else;            set(ax_es,'XTickLabel',{}); end
            hold(ax_es,'off');
        end
    end
    linkaxes([axC12;axC45],'x');
    linkaxes([axC3; axC6],'x');

    if saveResAndFigure
        saveas(fig_bv,[sensitivityDir 'stage2_vifSens_' regressors{1} '_betas_group_visit_' effectSizePlot]);
        saveas(fig_bv,[sensitivityDir 'stage2_vifSens_' regressors{1} '_betas_group_visit_' effectSizePlot '.png']);
    end
end
toc

if saveResAndFigure, diary off; end