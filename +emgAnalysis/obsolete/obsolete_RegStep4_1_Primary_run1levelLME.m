%TODO: refactor to 1) rename this as a folder +emg
%2) move the EMG relevant utils into utils inside emg and refactor all
%helper into one static helper
%3) separate the functions from AI as utils_ai for easier cleanup/more
%inspection later vs things I wrote mainly as utils.


%% Step1. Load and check data calling a script from the previous step
%close all; clc; %clear all;
localData = false;
getGroup = 0 ; getIndiv = 1;
saveResAndFigure = false;
byLegOrAsym = emgAnalysis.legDatType.bothLegs; %1=all muscle, 2 = asym
rmquartileOutlierMtd = emgAnalysis.rmQuartOutlierMtd.none;
rmBadMs = emgAnalysis.obsolete_rmBadMscMtd.none;

[n_subjects,visitName,resDir,yaData,oaData, data_bothleg, data_asym] = emgAnalysis.Step2_1_loadEMGDataForReg(localData,getGroup,getIndiv);

% Step1.2. set up log
if saveResAndFigure
    dateStamp = char(datetime);
    dateStamp = regexprep(dateStamp, {' ',':'},{'-','-'});
    diaryFileName = [resDir filesep 'log-PrimaryAnalysis-runLME_Group' num2str(getGroup) '_Ind' num2str(getIndiv) dateStamp '.log'];
    diary(diaryFileName)
end

[assumpCheckDir, dataResDir, data, subs, dataTblAll, commonMuscles, byLegOrAsym, vis2dOutlier,beforeRmBadMsStats,afterRmBadMsStats] = emgAnalysis.Step2_2_setupData_rmBadMs(saveResAndFigure,...
    rmBadMs,rmquartileOutlierMtd, byLegOrAsym, resDir,data_bothleg,data_asym);
%save a copy of the full data table.
dataTblFull = dataTblAll;

%% Step3. Primary analysis: Fit LME with random intercepts and random slopes for X1 and X2 for each subject and a nested commonMuscles per subject
% Step3.1. prepare to run the model, make categorical variables AND do outlier removal preparation AND remove nan rows to speed up computing later
%clc; close all;
fitByMuscle = false;

%set up fixed variables
rmMethods = enumeration('emgAnalysis.rmOutlierMtd');
%initialize variables to save data
allLmes = cell(length(rmMethods),4, length(commonMuscles)); %rmmethods x mdl types x commonMuscles. RmMethod = no removal, hard cutoff, 3mad; Mdl types = base vs full vs fixed effect only vs random effect only
dataDescriptiveStats = cell(length(rmMethods),length(commonMuscles)); %for each outlier removal method
aics = cell(length(rmMethods),2, length(commonMuscles)); %rmMethods x mdlType (full vs baseline) x commonMuscles
bics = cell(length(rmMethods),2, length(commonMuscles)); %rmMethods x mdlType (full vs baseline) x commonMuscles
bestFits = cell(length(rmMethods),2, length(commonMuscles)); %rmMethods x mdlType (full vs baseline) x commonMuscles
meanACF = nan(length(rmMethods),2, length(commonMuscles)); %rmMethods x mdlType (full vs baseline) x commonMuscles
meanAbsACF = nan(length(rmMethods),2, length(commonMuscles)); %rmMethods x mdlType (full vs baseline) x commonMuscles
p_baseVsFull = nan(length(rmMethods), length(commonMuscles));
p_randOnlyVsFull = nan(length(rmMethods), length(commonMuscles));
p_fixOnlyVsFull = nan(length(rmMethods), length(commonMuscles));

% Try to ask user inputs for not easily tracable assumption test results: homoscedasticity, influential points in
%linearity plot, shape of QQ plot, violations of normality
%severity, kurtosis, skewness of data
% Define the questions
prompts = {'Influential points pulling the linearity figure? (Y/N): ','Clear outliers in data? (Y/N): ',...
    'Violation of homoscedasticity? (Y/N): ', ...
    'Violation of normality in residuals? (Y/N): ','Residual QQ plot shape, L = Line? (S/J/L): ','Random effect normality violations (Y/N): ',...
    'Random effect QQ plot shape, L = Line? (S/J/L): '};
% Initialize a cell array to store answers
asspCheckAns = cell(length(rmMethods), 2, length(commonMuscles),length(prompts)); %rmMethods x mdlType (full vs baseline) x commonMuscles x questions

%% 
for rmIdx = 1%:3 %in order: none, hardcut3, 3MAD, 3SD
    rmMethod = rmMethods(rmIdx);
    %I don't like how much data was being rejected by doing 3MAD, prefer
    %hardcutoff (excluding physiologically unlikely response, speed change
    %won't increase amplitude by more than 3fold)
    fprintf('\nHandling outlier with: %s\n',char(rmMethod))
    
    for m = 1:numel(commonMuscles)
        %save to a muscle specific directory
        if fitByMuscle
            assumpCheckDirCur = [assumpCheckDir filesep char(commonMuscles(m)) filesep];
            if saveResAndFigure
                if ~isfolder(assumpCheckDirCur)
                    mkdir(assumpCheckDirCur);
                end
            end
        else
            assumpCheckDirCur = assumpCheckDir;
        end
        
        if fitByMuscle
            %filter out rows for the current muscle only
            dataTbl = dataTblAll(dataTblAll.muscleNameOnly == commonMuscles(m),:);
        else
            dataTbl = dataTblAll;
        end %else just run the mdl once and break out the inner for loop
    
        %now also remove outlier data following a selected method
        [dataTbl,rmStats] = utils.rmOutliersAndNansFromTbl(dataTbl, {'EarlyAda','Reactive','Contextual'}, rmMethod,{'group','SubID','visitFormatted','muscleNameOnly'},...
            saveResAndFigure,[assumpCheckDirCur filesep char(byLegOrAsym) filesep char(rmMethod)]);

        % Visualize the variables in the model + generate descriptive stats
        dataDescriptiveStats{rmIdx,m} = utils.obsolete_visualizeDistributions(dataTbl, {'EarlyAda', 'Reactive', 'Contextual'},...
            'GroupBy', 'visitFormatted',...
            'SaveFigs', saveResAndFigure, ...          % Save figures
            'SavePath', [assumpCheckDirCur filesep char(byLegOrAsym) filesep char(rmMethod) 'groupByVisit'],...
            'sgTitleSuffix',sprintf('Data=%s,Rm=%s',char(byLegOrAsym),char(rmMethod)));
        dataDescriptiveStats{rmIdx,m} = utils.obsolete_visualizeDistributions(dataTbl, {'EarlyAda', 'Reactive', 'Contextual'},...
            'GroupBy', 'group',...
            'SaveFigs', saveResAndFigure, ...          % Save figures
            'SavePath', [assumpCheckDirCur filesep char(byLegOrAsym) filesep char(rmMethod) 'groupByAgeGrp'],...
            'sgTitleSuffix',sprintf('Data=%s,Rm=%s',char(byLegOrAsym),char(rmMethod)));

        %Reference value: Skewness > 1 or < -1: Highly skewed (consider transformation)
        %Kurtosis > 3: Heavy-tailed (outliers present)
        %large diff btw mean and median = skewed.

        % Check if the outcome variable has natural bounds
        fprintf('EarlyAda range: [%.3f, %.3f]\n', min(dataTbl.EarlyAda), max(dataTbl.EarlyAda));

        %% Step 3.2., let's first check for linearity
        utils.obsolete_lmeHelper.checkLinearity(dataTbl, 'EarlyAda', {'Reactive', 'Contextual'}, ...
            'GroupVars', {'group', 'visitFormatted'},...
            'SaveFigs', saveResAndFigure, ...          % Save figures
            'SavePath', [assumpCheckDirCur filesep char(byLegOrAsym) filesep char(rmMethod)],...
            'sgTitleSuffix',sprintf(' Data=%s, Rm=%s',char(byLegOrAsym),char(rmMethod))); % Where to save);

        %% Step 3.3: Fit the model (start with simpler model first, then run full model with diagonal covariance)
        %Note ideally i want to fit a full model with full covariance (default),
        %but that models seems to take a long time to run (unsure how long is the
        %real completion time, need to test overnight)
        % fprintf('\nRunning the main model with subjects and nested commonMuscles as random effect.')
        % tic
        % lme = fitlme(dataTbl, ...
        %     'EarlyAda ~ group*visitFormatted*Reactive + group*visitFormatted*Contextual  + (1 + Reactive + Contextual | SubID) + (1 + Reactive + Contextual | SubID:muscleLabels)',...
        %     'verbose',1)
        % toc
        % %This is taking very long to run.

        %start with the simpler model, let each muscle and each person vary
        %(but don't let each muscle's subinterval vary, all sub-interval per
        %muscle should have the same random slope and intercept)
        fprintf('Fitting baseline model...\n');
        tic;
        if fitByMuscle
            lme_baseline = fitlme(dataTbl, 'EarlyAda ~ Reactive*group*visitFormatted + Contextual*group*visitFormatted + (1|SubID)',...
                'verbose',0);
        else
            lme_baseline = fitlme(dataTbl, 'EarlyAda ~ Reactive*group*visitFormatted + Contextual*group*visitFormatted + (1|SubID) + (1|SubID:muscleNameOnly)',...
                'verbose',0);
        end
        toc;

        % Full model with diagonal covariance ( main model)
        fprintf('Fitting full model with diagonal covariance...\n');
        tic;
        if fitByMuscle
            lme_full = fitlme(dataTbl, ...
                'EarlyAda ~ group*visitFormatted*Reactive + group*visitFormatted*Contextual  + (1 + Reactive + Contextual | SubID)',...
                'verbose',0,...
                'CovariancePattern', {'Diagonal'}, ...
                'FitMethod', 'REML');
        else
            lme_full = fitlme(dataTbl, ...
                'EarlyAda ~ group*visitFormatted*Reactive + group*visitFormatted*Contextual  + (1 + Reactive + Contextual | SubID) + (1 + Reactive + Contextual | SubID:muscleNameOnly)',...
                'verbose',0,...
                'CovariancePattern', {'Diagonal', 'Diagonal'}, ...
                'FitMethod', 'REML');
        end
        toc;

        % Now fit a model with the time interval
        tic;
        if fitByMuscle
            lme_full_wtTime = fitlme(dataTbl, ...
                'EarlyAda ~ intervalNum + group*visitFormatted*Reactive + group*visitFormatted*Contextual  + (1 + Reactive + Contextual | SubID)',...
                'verbose',0,...
                'CovariancePattern', {'Diagonal'}, ...
                'FitMethod', 'REML');
        else
            lme_full_wtTime = fitlme(dataTbl, ...
                'EarlyAda ~ group*visitFormatted*Reactive + group*visitFormatted*Contextual  + (1 + Reactive + Contextual | SubID) + (1 + Reactive + Contextual | SubID:muscleNameOnly)',...
                'verbose',0,...
                'CovariancePattern', {'Diagonal', 'Diagonal'}, ...
                'FitMethod', 'REML');
        end
        toc;
                
        % Now fit 2 reference models: 1) with fixed effect only to chck that the random effect is beneficial
        %2) one with random effect only to check that regressors are capturing
        %something beyond the randomness of the data.
        tic
        lme_ref_fixedonly = fitlme(dataTbl, ...
            'EarlyAda ~ group*visitFormatted*Reactive + group*visitFormatted*Contextual',...
            'verbose',0,...
            'FitMethod', 'REML');
        toc

        tic;
        if fitByMuscle
            lme_ref_randomonly = fitlme(data, 'EarlyAda ~ 1 + (1+Reactive+Contextual|SubID)', ...
                'CovariancePattern', {'Diagonal'}, ...
                'verbose',0,...
                'FitMethod', 'REML');
        else
            lme_ref_randomonly = fitlme(data, 'EarlyAda ~ 1 + (1+Reactive+Contextual|SubID) + (1+Reactive+Contextual|SubID:muscleLabels)', ...
                'CovariancePattern', {'Diagonal', 'Diagonal'}, ...
                'verbose',0,...
                'FitMethod', 'REML');
        end
        toc;

        % Compare the base vs full model, if full model is better (p<0.05) suggesting the
        % random effect is necessary and proceed to interpret full (preferred
        % anyway)
        [temp,~] = compare(lme_baseline, lme_full) %this function needs to have the complex model as the 2nd argument
        p_baseVsFull(rmIdx,m) = temp.pValue(2); %get teh 2nd row = full vs baseline, row1 = reference?
        [temp,~] = compare(lme_ref_randomonly, lme_full)
        p_randOnlyVsFull(rmIdx,m) = temp.pValue(2);
        [temp,~] = compare(lme_ref_fixedonly, lme_full)
        p_fixOnlyVsFull(rmIdx,m) = temp.pValue(2);
        clear temp

        %Run time: with diagnoval variance, even the full model took only 1-2 min to run.
        %Why the diagnonal is ok: full covariance is needed is within subject we
        %believe the slope for reac,contex, and intercept are correlated; but i
        %don't think that's the case, it seems to be an odd assumption (maybe they
        %are, higher react/lower contextual? but i'm not sure), so to speed up
        %model fitting we will assume within person and within muscle, slope for react, context, and,
        %intercept, are independent and fit with a diagonal covariance pattern.
        allLmes(rmIdx,:,m) = {lme_baseline,lme_full,lme_ref_randomonly,lme_ref_fixedonly};
        mdlNames = {'RandIntcep','RandIntcepAndSlope','RandomOnly','FixedOnly'};

        %Safetycheck: check quick that my random effect term is correct
        %If no removal, use both legs, should be missing 14 from AUF07 and 2
        %from AUF05 only, resulting in total nested random effect =
        %21*28+20*20-14-2 = 972
    %     temp = unique(strcat(cellstr(dataTbl.SubID),cellstr(dataTbl.muscleNameOnly)));
    %     fullsub = cellstr(unique(dataTbl.SubID));
    %     fullms = cellstr(unique(dataTbl.muscleNameOnly));
    %     oasub = fullsub(startsWith(fullsub,'AUF'));
    %     [idx2, idx1] = ndgrid(1:numel(fullms), 1:numel(oasub));
    %     all_combinations = strcat(oasub(idx1(:)).',fullms(idx2(:)).');
    %     fullms = fullms(~contains(fullms,{'HIP','RF','SEMB','TFL'}));
    %     yasub = fullsub(startsWith(fullsub,'AUC'));
    %     [idx2, idx1] = ndgrid(1:numel(fullms), 1:numel(yasub));
    %     all_combinations = [all_combinations,strcat(yasub(idx1(:)).',fullms(idx2(:)).')];
    %     % Use the indices to create a new cell array of combinations
    %     % Note the transpose (.') to get a column of combinations
    %     missingCombs = setdiff(all_combinations',temp);

        %% Step 3.5. Check model assumption in the residuals (homoscedasticity, normality, temporal correlation) with descriptive figures + stats
        for mdl = 2%:2 %diagnose the first 2 only
            mdlName = mdlNames{mdl}; %other options: Mdl_randInter, mdl_randInterSlop
            curMdl = allLmes{rmIdx,mdl,m};
                %check model assumptions from the residual, also try to identify if the
            %residual pattern comes from specific group/visit or commonMuscles
            utils.obsolete_lmeHelper.checkAssumptions(curMdl, sprintf('ByGpVisitsRandInterOnly Data=%s, Rm=%s, Mdl=%s',char(byLegOrAsym),char(rmMethod),mdlName),...
                saveResAndFigure, [assumpCheckDirCur filesep char(byLegOrAsym) filesep char(rmMethod) 'ByGpVisits_' mdlName],...
                {'group','visitFormatted'},{'Reactive','Contextual'});

            utils.obsolete_lmeHelper.plotResidualsByGroups(curMdl, curMdl.Variables, {'muscleNameOnly'}, ...
                'SaveFig', saveResAndFigure, ...        % Save the figure
                'SavePath', [assumpCheckDirCur filesep char(byLegOrAsym) filesep char(rmMethod) 'BycommonMuscles_' mdlName 'resid_diagnosis_resVsFittedByGrp']);

            %the following basically are the repeats of the step above but with
            %more ways to visualize the residuals + do a statistial test
            residTable = dataTbl(:,{'group','SubID','visitFormatted','muscleLabels','muscleNameOnly'});
            residTable.(['resid' mdlName]) = residuals(curMdl);
            residStats = utils.obsolete_visualizeDistributions(residTable, {['resid' mdlName]},...
                'GroupBy', 'visitFormatted',...
                'SaveFigs', saveResAndFigure, ...          % Save figures
                'SavePath', [assumpCheckDirCur filesep char(byLegOrAsym) filesep char(rmMethod) 'resid_distr_' mdlName],...
                'sgTitleSuffix',sprintf('Residual Data=%s,Rm=%s,Mdl=%s',char(byLegOrAsym),char(rmMethod),mdlName));

            %now check what would a best fitting error family for this model.
            %TODO: the log(gamma) doesn't quite work here because the log was a
            %link fucntion applied between x and y which means y ~log(x) but
            %this doesn't mean we can log(resid) and expect it to follow a
            %gamma distribution.
            [bestFits{rmIdx,mdl,m}, aics{rmIdx,mdl,m}, bics{rmIdx,mdl,m}] = utils.obsolete_compare_distributions(residTable.(['resid' mdlName]),sprintf('Rmidx=%d, Mdl=%d, MdlName=%s',rmIdx,mdl,mdlName), true);

            %repeated measure is ok with LME, but time was not explicitly modeled in my case, 
            %so still need to check for autocorrelation and if high should
            %consider adding an AR(1) term. Setting a itereatively reweighted
            %least squre with AR1 seems appropriate for this dataset.
            [acf_values,meanACF(rmIdx,mdl,m),meanAbsACF(rmIdx,mdl,m)] = utils.obsolete_lmeHelper.checkAutoCorr(curMdl, 'SubID', 'visitFormatted', 'muscleLabels',mdlName);
            figure(); autocorr(curMdl.residuals)
            
            %Here let's log the user inspection results
            % Loop through the questions
            for i = 1:length(prompts)
                validAns = split(prompts{i},'(');
                validAns = split(validAns(2),'/');
                validAns = strrep(validAns,'): ','');
                valid_input = false;
                while ~valid_input
                    % Ask the question and get text input
                    answer = input(prompts{i}, 's'); 

                    % Check for a valid 'Y' or 'N' (case-insensitive)
                    if ismember(answer, validAns)
                        asspCheckAns{rmIdx,mdl,m,i} = answer; % Store the answer
                        valid_input = true;
                    else
                        fprintf('Invalid input. Please enter %s \n',strjoin(validAns,' or '));
                    end
                end
            end
%             clear validAns valid_input
            close all; clc
        end

        %Result: 3. With 3MAD removal, the Kurtois is 4-6, skewness is 0.6-0.83 (ok). QQ plot remains
        %a S shape, the normality test has p value close to 0 in both sw test
        %and ks test. There is some auto correlation in the residual (some
        %positive and some negative), the mean is 0.09 without absolute value
        %which makes the auto correlation manageable. In the absolute value 0.26 autocorreation
        %is not negligible, but not severe. (the range for managable and not
        %severe comes from Claude). Suggest running bootstrapping and
        %permutation testing (nonparametric approach)

        %% OPTIONAL (NOT PREFERRED) Now let's try transform the data,  particualrly the contextual
        %     dataTbl.context_exp = exp(dataTbl.Contextual);
        %     dataTbl.context_sqrd = dataTbl.Contextual.^2;
        %     
        %     fprintf('Exp transform the contextual, Fitting baseline model...\n');
        %     tic;
        %     lme_baseline_exp = fitlme(dataTbl, 'EarlyAda ~ Reactive*group*visitFormatted + context_sqrd*group*visitFormatted + (1|SubID) + (1|SubID:muscleLabels)',...
        %         'verbose',1);
        %     toc;
        %     %check model assumptions from the residual: 
        %     utils.obsolete_lmeHelper.checkAssumptions(lme_baseline_exp, sprintf('RandInterceptOnly Data=%s, Rm=%s',char(byLegOrAsym),char(rmMethod)),...
        %         saveResAndFigure, [assumpCheckDirCur filesep char(byLegOrAsym) filesep char(rmMethod) 'RandInterOnly_'],{'group','visitFormatted'});
        % 
        %     fprintf('Exp transform the contextual, Fitting full model with diagonal covariance...\n');
        %     tic;
        %     lme_full_exp = fitlme(dataTbl, ...
        %         'EarlyAda ~ group*visitFormatted*Reactive + group*visitFormatted*context_exp  + (1 + Reactive + context_sqrd | SubID) + (1 + Reactive + context_exp | SubID:muscleLabels)',...
        %         'verbose',1,...
        %         'CovariancePattern', {'Diagonal', 'Diagonal'}, ...
        %         'FitMethod', 'REML');
        %     toc;
        %     %check model assumptions from the residual: 
        %     utils.obsolete_lmeHelper.checkAssumptions(lme_full_exp, sprintf('randInterSlope Data=%s, Rm=%s',char(byLegOrAsym),char(rmMethod)),...
        %         saveResAndFigure, [assumpCheckDirCur filesep char(byLegOrAsym) filesep char(rmMethod) 'randInterSlope_'],{'group','visitFormatted'});
        % 
        %     %Results: exp or sqar made little to no difference. --> conclude we
        %     %won't do, becasue we want to preserve intrepretability of our linear
        %     %regressors.
        if ~fitByMuscle
            break;
        end
    end
end
    
if saveResAndFigure
    save([dataResDir 'EMGV2_bymuscle_ans1_20.mat'],'allLmes','dataDescriptiveStats','aics','bics','bestFits','meanACF','meanAbsACF','p_baseVsFull','p_randOnlyVsFull','p_fixOnlyVsFull','asspCheckAns')
end
%% Step 3.6: Summarize best fitting distribution family for the error + summarize the assumption violation frequencies + when full mdl fitted better than base/fix/rand only models
close all; clc
fprintf('\nProportion of model where full is better than baseline mdl (higher is better): %.2f\n',sum(p_baseVsFull<0.05,'all')./sum(~isnan(p_baseVsFull),'all'))
fprintf('Proportion of model where full is better than fixed only (higher is better): %.2f\n',sum(p_fixOnlyVsFull<0.05,'all')./sum(~isnan(p_fixOnlyVsFull),'all'))
fprintf('Proportion of model where full is better than random only (higher is better): %.2f\n',sum(p_randOnlyVsFull<0.05,'all')./sum(~isnan(p_randOnlyVsFull),'all'))
fprintf('\nBest fitting error family\n')
summary(categorical(reshape(bestFits(~cellfun(@isempty,bestFits)),[],1)))

%plot the AICs and BICs
figure();
subplot(2,2,1); plot(cell2mat(squeeze(aics(1,2,:)))); legend({'Normal','Laplace','t (Location-Scale)','Gamma (shifted)'})
ylabel('AIC'); xlabel('Muscle Idx');
subplot(2,2,2); plot(cell2mat(squeeze(bics(1,2,:)))); legend({'Normal','Laplace','t (Location-Scale)','Gamma (shifted)'})
ylabel('BIC'); xlabel('Muscle Idx');
aic_cur = cell2mat(squeeze(aics(1,2,:)));
subplot(2,2,3); plot(aic_cur - aic_cur(:,3)); legend({'Normal - t','Laplace - t','ref','Gamma (shifted) - t'})
ylabel('\DeltaAIC from t'); xlabel('Muscle Idx');
bic_cur = cell2mat(squeeze(bics(1,2,:)));
subplot(2,2,4); plot(bic_cur - bic_cur(:,3)); legend({'Normal - t','Laplace - t','ref','Gamma (shifted) - t'})
ylabel('\DeltaBIC from t'); xlabel('Muscle Idx');
%t is the beste performing family, sometimes laplace is better, but in
%those cases the AIC difference is very very small. The 3 cases laplace is
%worse the difference is way bigger than the difference between t and
%laplace when laplace was better --> concluding that t-distirbution is the
%best fitting family.

%summarize the user input
fprintf('\n')
for i = [1,2,3,4,6]
    answer = reshape(asspCheckAns(:,:,:,i),[],1);
    answer = answer(~cellfun(@isempty,answer));
    fprintf('Proportion of model answering N (higher the better) to %s: %.2f\n',prompts{i},sum(ismember(answer,'N'))./length(answer))
end
fprintf('\n')
for i = [5,7]
    answer = reshape(asspCheckAns(:,:,:,i),[],1);
    answer = answer(~cellfun(@isempty,answer));
    fprintf('Answer distribution to %s.\n',prompts{i})
    summary(categorical(answer));
end

% Plot the autocorrelation
figure(); subplot(1,2,1);plot(reshape(meanACF(1,2,:),[],1),'.','MarkerSize',20);
hold on; yline(0.3,'k--','DisplayName','Weak'); yline(0.6,'r--','DisplayName','Moderate'); ylim([0 1])
title('Mean ACF lag 1, <0.2 is minimal, 0.2-0.4 is moderate');
xlabel('Mdl Idx'); ylabel('Mean ACF')
xticklabels(commonMuscles);
subplot(1,2,2);plot(reshape(meanAbsACF(1,2,:),[],1),'.','MarkerSize',20)
hold on; yline(0.3,'k--','DisplayName','Weak'); yline(0.6,'r--','DisplayName','Moderate'); ylim([0 1])
title('Mean abs(ACF) lag 1')
xlabel('Mdl Idx'); ylabel('Mean |ACF|')
xticklabels(commonMuscles);
%Can use the Akoglu reference because the autocorrelation value is a
%pearson's correlation between y(t) and y(t+1) where <=0.3 is weak, <= 0.6
%is moderate, and >0.6 is strong.

%% Step 3.7: Export the data to run the model in R with more supported functionality
if saveResAndFigure 
    dataTbl = dataTblAll;
    temp = cellstr(string(dataTbl.muscleLabels));
    temp = cellfun(@(x) x(end-1:end), temp, 'UniformOutput', false);
    temp = str2double(temp);
    dataTbl.idxInStride = temp;
    dataTbl = movevars(dataTbl, 'idxInStride', 'After', 'muscleLabels');
    writetable(dataTbl,[dataResDir 'prepostonly_allcommonMuscles_data.csv']);
    dataTbl(~ismember(dataTbl.muscleNameOnly,commonMuscles),:) = [];
    writetable(dataTbl,[dataResDir 'prepostonly_commoncommonMuscles_data.csv']);
    clear temp dataTbl
end
 
%% Step 3.6: Does the beta estimation (size) and signifiance change a lot depends on data removal method?
%Since previous steps showed full model is always better, focus on full
%model here
close all; clc
for rmIdx = 1:3 %
    for m = 1:numel(commonMuscles)
        fprintf('Extracting interactions for %s\n', char(rmMethods(rmIdx)));
        %Extract the fixed effects of interest, focus on full model (col2)
        [beta, betaNames, stats] = fixedEffects(allLmes{rmIdx,2,m});
        coefTable = dataset2table(stats);
        % Find the interactions of interests
        interaction_idx = contains(betaNames.Name, {'group_YA:visitFormatted_Pre:Reactive'}) | contains(betaNames.Name, {'group_YA:visitFormatted_Pre:Contextual'});
        interaction_results = coefTable(interaction_idx, :);
        if rmIdx == 2
            interaction_results_ref = interaction_results;
        end
        %calculate % change in beta size (we will consider 10% as ok, and we
        %will use hardcut3 as reference
        interaction_results.betaPercChangeFromRef = (interaction_results.Estimate - interaction_results_ref.Estimate)./interaction_results_ref.Estimate;
        disp(interaction_results);
    end
end

%Results: 
% Removal method |  Data removal amount   |          Descriptive stats                        |   Linearity plot                                    |     Residual Diagnosis
% non            |      0                 |  heavily skewed (skewness in 10-30) and           |   extremely non-linear for both variables,          |Won’t interpret because too much outlier and we can’t handle them with robust
%                |                        |     tailed (kurtosis in 300, 900, and 1600+),     |      pulling from extreme outliers (values 20+,     |                                       
%                |                        |   QQ plot shows flat then sharp rising (J shape)  |   i.e., 20,00% of baseline which is not realistic ) |	
%                |                            |                                                   |                                                     |
% hardcutoff at [-3,3] |	2%                | Still skewed (skewness in 1-2) and tailed         |     Linearity is ok with reactive,                  |
%                      |                      |(kurtosis in 7 – 20) .QQ plot now is more S shaped |	  but not good (J shape) with contextual component 	| In both full and baseline models, fails homoscedasticity, residuals becomes 
%                      |                      |                                                   |                                                     |      more variable (higher variance) as fitted value increases, failed normality 
%                      |                      |                                                   |                                                     |      (looks normal but heavily tailed, S shaped QQ plot) 
%                      |                      |                                                   |                                                     |      Full model is better than baseline model
%                                             |                                                   |                                                     |
% 3MAD           |	22%                   | Skewness is improved (skewness < 1), a little tailed |       Linearity is ok for reactive, for contextual |  In both full and baseline models, much better
%                |                         |  still (Kurtosis 3-4.5). Visually much better       |         seems to be a blob with no relationship    |    but stil fails homoscedasticity, residual variance increases 
%                |                         |  but QQ plot is still an S shape                    |         (circle of points not in any linear shape) |     than decreases for fitted value (middle fitted value has max residual), 
%                |                                                                                                                                    |   fails normality (still shows an S shaped QQ plot)
%                |                                                                               |                                                    |     Full model is better than baseline model 
% 3SD            | 1%                    | skewness is in (1-5) and remains                    | J shape, not good linearity for both regressors  |  In both fulland baseline models, resdiaul var increases with fitted values,normality violated S shape. Full fits better than baseline. High autocorrelations
%                                        | heavily tailed, Kutosis in 11 -
%                                        | 53, S shaped QQ plot
%BIC, AIC keeps decreasing as we remove more data (none > 3SD > hardcut3 > 3MAD)
%In all cases (didn't test for none), the full model fitted better than the
%fixed effect or random effect only model (lower AIC, BIC, and pvalue = 0 when
%using compare)

%Results: 1. a lot of outlier, some outlier removal is needed.
%2. reactive is pretty linear for all excpet for young post, not surprising because it's the same
%transition as the early adapt.
%3. fitting is the most improved using 3MAD but the data rejection is also
%the max (22%). Even so, still has heavy tail and fails homoscetasticity.
%3SD removes very little data (less than the the hardcutoff)

%Questions considered in diagnosis:
%1. Pattern of your 25% data loss due to 3MAD: Was it random across groups/visits/commonMuscles?
%   most outliers in earlyada come from sGLU5, fSEMB2, sLG2, sSOL12,
%   fBF03,06,11 (no clear patterns, not a muscle dominanting the removal,
%   different intervals per muscle contributed)
%   Older adults had more outliers than younger adults
%   Pre had the most outliers in earlyAda.
%2. The residual vs fitted pattern does it come from specific group/visit
%or commonMuscles?
%   no clear patterns, seems to have contribution from all. Kurtosis value
%   is max from sMG (8.52 while others are between 4-6). 
%   TODO: run sensitivity analysis What to look for: If coefficients change < 10% → the muscle isn't influential, ignore it
%   if it changes a lot, needs further consideration.
%       Reporting template: "Sensitivity analysis excluding the muscle with highest residual kurtosis (kurtosis=8, n=[X] observations) showed consistent results (Δβ < [Y]%), confirming our findings were not driven by this source of heterogeneity."
%3. is there temporal correlation that's undealt with
%   yes, ACF (corr(x,x-1) for 3MAD full model per muscle per participants) avg = 0.276 (without absolute value)
%   if we take absolute value, the mean(|ACF|) = 0.12 because we have
%   some positive and some negative autocorrelations.
%   full model has lower ACF than the base model
%4. Done: remove the practice data at this level's model fitting
%5. what does it look like if we fit group median only?
%       yes, the median model share similar assumption violations of the
%       linear model, suggesting non-parametric method should be considered
%       and the normality, homoscedasticity and autocorrelation violation
%       are part of the data characteristic and not an artifact from the
%       fact we have too many data and they are too noisy (though the
%       median data is less noisy and shows better linear patterns between regressor and output variable)
%6. To deal with the auto correlation, try Ted's model to solve with
%iteratively reweighted least squares + robust
%   This shoudn't be a concern, the  temporal correlation is present in
%   both x and y; however, across rows the residuals will likely be
%   temoprally correlated and i do not plan to to include time as a
%   regressor (which would help)
%7. Plot ACF of residuals. Spike at lag 1 = consider AR-1
%structure in the model.
%   the residual autocorrelation is a U shape that max at 0, then gradually
%   goes down, then go back up again around 11 and 12 (which is expected
%   because the stride window is cyclic, ime 11 and 12 is HS-1 and HS-2
%   which will be highly correlated with HS again. The average auto
%   correlation over subjects, commonMuscles, and sessions is between 0.2-0.4,
%   suggesting moderaste autocorrelation ans an AR(1) term might be
%   beneficial. 
%8. does the interaction fixed effect term change a lot in both beta
%estimates and significance 1) when we remove more data, or 2) use robust
%AR fitting
%   1) comapre btw hardcutoff3, 3MAD, 3SD, sign of beta didn't change, p
%   remained signfiicant for all, but beta value %change is 36% and 19% for
%   3MAD comapred to hardcutoff at 3 for reactive and contextual
%   interaction respectively, which is considered a large change; the
%   %change is 1.3% and 1.4% between hard-cutoff and 3SD, which is expected
%   because the data removal was 2% vs 1% in hardcutoff, 3SD, but 22% in
%   3MAD.
%9. fit the model per muscle, then run the distribution diagnosis on
%reisudals + autoregressive diagnosis on residuals in MATLAB + check is
%homoscedasticity still an issue
%   1) 50% data show violations of homoscedasticity with majority coincide
%   with influential points in 2D space of y vs x1 or y vs x2
%   and outliers in the original data. ---> homoscedasticity and data
%   outlier is an issue even if running per muscle.
%   2) 100% of data show violations of normality in the residuals and 90% show
%   normality violation in the random effect --> violation of normality is
%   a main issue and most violation due to heavy tailedness (majority had S
%   shaped QQ plot)
%   3) Residual distribution family is mostly t-distribution
%   4) Autocorrelation is between weak to moderate
%  e.g.1. for fLG, homoscedasticity still violated, residual still showed high skewness (slightly > 1) and
%  high kurtosis (~7), qQ plot still showed S shape. The same pattern is
%  observed for the random effect. Autocorrelation still in (0.3, 0.4)
%  suggesting these assumption violations should be handled...
%  The example with fLG doesn't show severer outleir issues and no data
%  that's pulling the linearity figure. Best fitting family is Laplace with
%  t-distribution a close second
%  e.g.2 for fTA, residual skewness <1, still showed high kurtosis, S shaped QQ
%  plot, violations of normality, autocorrelation still in (0.3,0.4). t is
%  the best fitting distrbution for errors
%  BUT homoscedasticity is ok, randomeffect is normal.
%  e.g.3 for fVL, much wrose, residual is S or J shape (flat at bottom but high values in the end suggesting 
%  heavy tails in the right end. Very high skewness and very high kurtosis (94). 
%  violations of normality in both errors and the random effect. Homoscedasticity might be ok, slight fanning shape
%  t is best fitting family. Extreme values definitly is pulling the model
%  fit (unhandled influential points). Higher autocorrelations > 0.4
%  e.g.4 for fVMs, S shaped residual QQ plot, high skewness and high kurtosis;
%  same with the random effect. homoscedasticity ivolated with fanning
%  shape. Contextual vs y show some influential points pulling the line, y
%  vs reactive is slightly better. Best fitting familty is t distribution.
%  Autocorerlation in (0.2, 0.4) range
%  The issue remains even per muscle, the outlier is not real outlier...
%  Need a better way to identify and remove the true outlier (flat muscle)
%  first, then here we should keep all the data and acknowledge that some
%  model is not fittable/not valid bc of the influential points
%10. Ran the more complex model (AR1+t distribution + robust) in R, tried
%on 2 commonMuscles:
%   the error distribution seems to be better (t captures the distribution
%   will). AR is fixe for some muscle but not all. Homoscedasticity is hard
%   to say.
%   TODO1: need to check fro VM/VL influential points handlling
%%TODO2: the comaprison of p-value and beta estimates (ideally < 10% diff,
%or at least same sign, and same relative difference) will be between the
%baseline model (simplest with Gaussian, no AR) vs the most complex.
%hopefully they will be consistent. if so, can argue that simple model is
%sufficient.
%TODO3: go back to etract data again and revisit "bad"/outlier commonMuscles as
%flat commonMuscles.
%TODO4: then run the bootstrap (permutation testing + bootstrapping), leave
%the data untransformed and some assumption violations undealt with and
%use nonparametric method to get more robsut estimation of parameters

%% Plot the interaction coefficients
% [slopes,fs] = utils.obsolete_lmeHelper.plot3WaySlopesWithPairwise(lme, data, {'Adapt', 'NonAdapt'}, 'group', 'visit')
% for i =1:numel(fs)
%     fs(i); %somehow first figure doesn't work with the sgtitle
%     sgtitle(sprintf('RmvOutlier=%d, R2Adjusted = %.2f',rmOutlierFlag,lme.Rsquared.Adjusted))
%     if saveResAndFigure
%         saveas(fs(i),[resDir varNames{i} '_fitlME_slopeComp_rmOutlier_' num2str(rmOutlierFlag) char(byLegOrAsym) '.fig'])
%         saveas(fs(i),[resDir varNames{i} '_fitlME_slopeComp_rmOutlier_' num2str(rmOutlierFlag) char(byLegOrAsym) '.png'])
%     end
% end
% 
% %% printout results
% if saveResAndFigure
%     diary(['log-mdlOutput-' char(byLegOrAsym) '.log'])
% end
% clc
% fprintf('\n...........dataset removeoutlier = %d  ...........\n',rmOutlierFlag)
% lme
% lme.Rsquared
% fprintf('\n...........Pairwise Adapt Slope ...........\n')
% slopes{1}.PairwiseContrast
% slopes{1}.PairwiseP
% 
% fprintf('\n...........Pairwise NonAdapt Slope ...........\n')
% slopes{2}.PairwiseContrast
% slopes{2}.PairwiseP
% 
diary off

%% Step 4.1. Run the group median model for comparison (is the assumption violation not present any more if using group median), 
%i.e., is the violation due to how noisy the data is
getGroupOld = getGroup; getIndivOld = getIndiv;
getGroup = 1 ; getIndiv = 0;
resDirGrp = strrep(resDir,['Group' num2str(getGroupOld)],['Group' num2str(getGroup)]);
resDirGrp = strrep(resDirGrp,['Ind' num2str(getIndivOld)],['Ind' num2str(getIndiv)]);
assumpCheckDirGrp = [resDirGrp filesep 'AssumptionCheck' filesep];
clear getGroupOld getIndivOld %remove temp variables
if saveResAndFigure
    if ~isfolder(resDirGrp)
        mkdir(resDirGrp);
    end
    if ~isfolder(assumpCheckDirGrp)
        mkdir(assumpCheckDirGrp);
    end
    diaryFileName = [resDirGrp filesep 'log-PrimaryAnalysis-runLME_Group' num2str(getGroup) '_Ind' num2str(getIndiv) dateStamp '.log'];
    diary(diaryFileName)
end

[~,~,~,yaDataGrp,oaDataGrp, data_bothleg_grp, data_asym_grp] = emgAnalysis.loadEMGDataForReg(localData,getGroup,getIndiv);
if byLegOrAsym == emgAnalysis.legDatType.bothLegs
    dataGrp = data_bothleg_grp;
elseif byLegOrAsym == emgAnalysis.legDatType.asym
    dataGrp = data_bothleg_grp;
end

%safety check, check that we should have
if sum(ismember(dataGrp.group,'OA')) ~= 28*12*3 %28 commonMuscles x 12 intervals * 3 sessions
    error('OA Group data size did not match expected, check your input.')
end
if sum(ismember(dataGrp.group,'YA')) ~= 20*12*3 %20 commonMuscles x 12 intervals * 3 sessions
    error('YA Group data size did not match expected, check your input.')
end

%% Step 4.2. Set up the table to always use session1 regressors for all ys (i.e., repeat the regressor in rows for v02 and v03)
regressors  = {'Reactive','Contextual'};
% {'SubID','VisitIdx','Trans1OG','Trans2TM','EarlyAda','Adapt','NonAdapt',...
%         'AdaptSwapLeg','EnvTranOGminusTM','EnvTranTMminusOG','NonAdaptWtEnvTrans',...
%         'OGPostEarly','TMPostEarly','Reactive','Contextual'});
for rIdx = 1:numel(regressors)
    dataGrp.([regressors{rIdx} 'ByVisit']) = dataGrp.(regressors{rIdx}); %save the original var into a new name so it's not lost.
    for visit = 2:3
        if ~isempty(dataGrp.(regressors{rIdx})(dataGrp.VisitIdx == visit))
            %first let's check the muscle labels are in the same order,
            %likely yes, but i'm paranoid and want to make sure the
            %dataGrp order is preserved
            if isequal(dataGrp.muscleLabels(dataGrp.VisitIdx == visit),...
                dataGrp.muscleLabels(dataGrp.VisitIdx == 1))
                    dataGrp.(regressors{rIdx})(dataGrp.VisitIdx == visit) = dataGrp.(regressors{rIdx})(dataGrp.VisitIdx == 1);
            else
                error('Mismatching muscle labels, check your dataGrp order for %s.',subs{s})
            end
        end
    end  
end

%% Step 4.3. Run the group model without data removal
%Step4.3.1. prepare the data
clc; close all;
allLmes_grp = cell(1,2); %no removal, hard cutoff, 3mad vs 2 cols: base vs full
dataDescriptiveStats_grp = cell(1,1); %for each outlier removal method
%I don't like how much data was being rejected by doing 3MAD, prefer
%hardcutoff (excluding physiologically unlikely response, speed change
%won't increase amplitude by more than 3fold)
rmMethod = emgAnalysis.rmOutlierMtd.none;

fprintf('\n.............Ftting group model........')
fprintf('\nHandling outlier with: %s\n',char(rmMethod))
%reset dataTbl
dataTbl = dataGrp(:,{'group','SubID','visitFormatted','muscleLabels','muscleNameOnly','EarlyAda','Reactive','Contextual'});
%remove practice day to fit the primary model
dataTbl(ismember(dataTbl.visitFormatted,{'Practice'}),:) = [];

dataTbl = utils.setCategoricalInTable(dataTbl,{'group','SubID','visitFormatted','muscleLabels','muscleNameOnly'});

%now also remove outlier data following a selected method
[dataTbl,rmStats] = utils.rmOutliersAndNansFromTbl(dataTbl, {'EarlyAda','Reactive','Contextual'}, rmMethod,{'group','SubID','visitFormatted','muscleNameOnly'}, ...
    saveResAndFigure, [assumpCheckDirGrp filesep char(byLegOrAsym) filesep  char(rmMethod)]);

% Visualize the variables in the model + generate descriptive stats
dataDescriptiveStats_grp{1} = utils.obsolete_visualizeDistributions(dataTbl, {'EarlyAda', 'Reactive', 'Contextual'},...
    'GroupBy', 'visitFormatted',...
    'SaveFigs', saveResAndFigure, ...          % Save figures
    'SavePath', [assumpCheckDirGrp filesep char(byLegOrAsym) filesep  char(rmMethod)],...
    'sgTitleSuffix',sprintf('GroupData=%s,Rm=%s',char(byLegOrAsym),char(rmMethod)));
%Reference value: Skewness > 1 or < -1: Highly skewed (consider transformation)
%Kurtosis > 3: Heavy-tailed (outliers present)
%large diff btw mean and median = skewed.

% Check if the outcome variable has natural bounds
fprintf('EarlyAda range: [%.3f, %.3f]\n', min(dataTbl.EarlyAda), max(dataTbl.EarlyAda));

% Step 4.3.2, let's first check for linearity
utils.obsolete_lmeHelper.checkLinearity(dataTbl, 'EarlyAda', {'Reactive', 'Contextual'}, ...
    'GroupVars', {'group', 'visitFormatted'},...
    'SaveFigs', saveResAndFigure, ...          % Save figures
    'SavePath', [assumpCheckDirGrp filesep char(byLegOrAsym) filesep  char(rmMethod)],...
    'sgTitleSuffix',sprintf('Group Data=%s, Rm=%s',char(byLegOrAsym),char(rmMethod))); % Where to save);

% Step 4.3.3: Fit the model (start with simpler model first, then run full model with diagonal covariance)
%start with the simpler model
fprintf('Fitting baseline model...\n');
tic;
lme_baseline = fitlme(dataTbl, 'EarlyAda ~ Reactive*group*visitFormatted + Contextual*group*visitFormatted + (1|muscleLabels)',...
    'verbose',1);
toc;

% Full model with diagonal covariance ( main model)
fprintf('Fitting full model with diagonal covariance...\n');
tic;
lme_full = fitlme(dataTbl, ...
    'EarlyAda ~ group*visitFormatted*Reactive + group*visitFormatted*Contextual  + (1 + Reactive + Contextual | muscleLabels)',...
    'verbose',1,...
    'CovariancePattern', {'Diagonal'}, ...
    'FitMethod', 'REML');
toc;

% Compare the base vs full model, if full model is better (p<0.05) suggesting the
% random effect is necessary and proceed to interpret full (preferred
% anyway)
compare(lme_baseline, lme_full)

%Run time: with diagnoval variance, even the full model took only 1-2 min to run.
%Why the diagnonal is ok: full covariance is needed is within subject we
%believe the slope for reac,contex, and intercept are correlated; but i
%don't think that's the case, it seems to be an odd assumption (maybe they
%are, higher react/lower contextual? but i'm not sure), so to speed up
%model fitting we will assume within person and within muscle, slope for react, context, and,
%intercept, are independent and fit with a diagonal covariance pattern.
allLmes_grp(1,:) = {lme_baseline,lme_full};

% Step 4.3.4. Check model assumption in the residuals (homoscedasticity, normality, temporal correlation) with descriptive figures + stats
mdlName = 'full'; %other options: Mdl_randInter, mdl_randInterSlop
curMdl = lme_full;
    %check model assumptions from the residual, also try to identify if the
%residual pattern comes from specific group/visit or commonMuscles
utils.obsolete_lmeHelper.checkAssumptions(curMdl, sprintf('ByGpVisitsRandInterOnly Group Data=%s, Rm=%s, Mdl=%s',char(byLegOrAsym),char(rmMethod),mdlName),...
    saveResAndFigure, [assumpCheckDirGrp filesep char(byLegOrAsym) filesep  char(rmMethod) 'ByGpVisits_' mdlName],...
    {'group','visitFormatted'},regressors);

utils.obsolete_lmeHelper.plotResidualsByGroups(curMdl, curMdl.Variables, {'muscleNameOnly'}, ...
    'SaveFig', saveResAndFigure, ...        % Save the figure
    'SavePath', [assumpCheckDirGrp filesep char(byLegOrAsym) filesep   char(rmMethod) 'BycommonMuscles_' mdlName 'resid_diagnosis_resVsFittedByGrp']);

residTable = dataTbl(:,{'group','SubID','visitFormatted','muscleLabels','muscleNameOnly'});
residTable.(['resid' mdlName]) = residuals(curMdl);
residStats= utils.obsolete_visualizeDistributions(residTable, {['resid' mdlName]},...
    'GroupBy', 'visitFormatted',...
    'SaveFigs', saveResAndFigure, ...          % Save figures
    'SavePath', [assumpCheckDirGrp filesep char(byLegOrAsym) filesep  char(rmMethod) 'resid_distr_' mdlName],...
    'sgTitleSuffix',sprintf('Residual Group Data=%s,Rm=%s,Mdl=%s',char(byLegOrAsym),char(rmMethod),mdlName));

acf_values = utils.obsolete_lmeHelper.checkAutoCorr(curMdl, 'SubID', 'visitFormatted', 'muscleLabels',mdlName);
figure(); boxplot(acf_values)

%Results: 1. even the median model had high Kurtosis (6-8, 3MAD<group median <
%hardcutoff 3), some skewness (earlyAda up to 1.4 but regressors <1; 3MAD <
%skewness < hardcutoff). S shaped QQ plot
%2. linearity plot looks good (high linearity with reactive), bad with
%contextual from day1 but better with contextual at post.
%3. Homoscedasticity minor violation seems to increase residual variance as
%fitted value increases; normality might be violated (S shaped QQ plot),
%variable residual is similar between age/session groups, some commonMuscles had
%high kurtosis (fVL = 7.48, sMG and sVM = 10, majority at 3-6), maybe
%slightly better than individual fit. Pre had higher kurtosis than post
%(similar as seen in individual fit)
%4. residual not normal (severe violation, S shape and very small p-value <
%1e-21)
%5. autocorrelatino: 0.289 for abs, and 0.22 for mean direclty, the abs
%mean is similar to individual fit, but the direct mean is higher than
%individual fit, suggesting similar or higher level of auto correlation
%issues.
%---> In conclusion, the assumption failure is consistent whether we run
%individual as mixed effect or the group median model, which gives us
%confidence that the individual model is better + nonparametric method
%should be used to bootstrap the estimates and permutation test the
%p-value.

diary off
%% Step 4.2. check if convergence was easier without the nesting (yes, took 3 sec use sub or commonMuscles, once a nested term is introduced it came significantly slower
%even with verbose as 1, there was not output.
% fprintf('\nRunning the main model with subjects as random effect.')
% tic
% dataTbl = data(:,{'group','SubID','visitFormatted','muscleLabels','EarlyAda','Reactive','Contextual'});
% lme_subOnly = fitlme(dataTbl, ...
%     'EarlyAda ~ group*visitFormatted*Reactive + group*visitFormatted*Contextual  + (1 + Reactive + Contextual | SubID:muscleLabels)',...
%     'verbose',1)
% toc
% %% Run diagnosis of the model
% 
% %Result: the diagnosis is not good, residual is S shaped and show
% %violations of homoscedasticity.
% %Need to evaluate if it's influential points, or run robust regression, not
% %supported in Matlab. For now, try the extreme, remove outliers.
% 
% close all; clc
% varNames = {'Adapt','NonAdapt'};

% 
% %% for each model, check for flat data and remove those commonMuscles --> won't do, not flat, they seem to just have very high values, let the model deal with it.
% %do it per subject, per variable, per muscle, once flat found, mark it as
% %nan, regression will ignore it.
% % set up muscle orders
% muscleOrderOA={'TA', 'PER', 'SOL', 'LG', 'MG', 'BF', 'SEMB', 'SEMT', 'VM', 'VL', 'RF', 'TFL', 'GLU', 'HIP'};
% muscleOrderYA={'TA', 'PER', 'SOL', 'LG', 'MG', 'BF', 'SEMT', 'VM', 'VL', 'GLU'};
% yaSub = subs(contains(subs,'AUC'));
% oaSub = subs(contains(subs,'AUF'));
% 
% %go ahead and do the outlier removal for all variables in the table.
% data_outlierRmvd = emgAnalysis.emgRegressionHelper.rmvOutlierPerMuscleVisitSub(data,...
%     data.Properties.VariableNames(~ismember(data.Properties.VariableNames,{'SubID','VisitIdx','VisitName','muscleLabels','group','visit'})),...
%     muscleOrderOA,oaSub, 'SubID','muscleLabels','VisitIdx');
% 
% data_outlierRmvd = emgAnalysis.emgRegressionHelper.rmvOutlierPerMuscleVisitSub(data_outlierRmvd,...
%     data_outlierRmvd.Properties.VariableNames(~ismember(data_outlierRmvd.Properties.VariableNames,{'SubID','VisitIdx','VisitName','muscleLabels','group','visit'})),...
%     muscleOrderYA,yaSub, 'SubID','muscleLabels','VisitIdx');
% 
% dataFull = data;
% 
% %% Prepare data and check assumptions, Plot the data to get a sense of the distirbution check for colinearity
% for rmOutlierFlag = 0:1
%     if rmOutlierFlag 
%         data = data_outlierRmvd;
%     else
%         data = dataFull;
%     end
%     
%     % Convert categorical predictors
%     data.SubID = categorical(data.SubID);
%     data.visit = categorical(data.visit);
%     data.group = categorical(data.group);
% 
%     % % % Center continuous predictors, this makes the value less interpretable,
%     % % not preferred.
%     % for vIdx = 1:numel(regressor_dpY)
%     %     data.(regressor_dpY{vIdx}) = data.(regressor_dpY{vIdx}) - mean(data.(regressor_dpY{vIdx}));
%     % end
%     f = figure(); f2 = figure();
%     for i = 1:numel(regressor_dpY)
%         figure(f); subplot(3,ceil(length(regressor_dpY)/3),i);
%         qqplot(data.(regressor_dpY{i}));
%         title([regressor_dpY{i} ' RmOutlier=' num2str(rmOutlierFlag)])
%         figure(f2); subplot(3,ceil(length(regressor_dpY)/3),i);
%         histogram(data.(regressor_dpY{i}),5);
%         title([regressor_dpY{i} ' RmOutlier=' num2str(rmOutlierFlag)])
%     end
% 
%     %Data is very skewed, I suspect it's the outlier, very extreme pos/neg
%     %values exists.
%     %After outlier removal, it;s slightly better but the skewness didn't change
%     %(the data is structured bc of the gait cycle, so maybe this is normal?)
% 
%     % now check for colinearity of the full regressor (with repeated values?)
%     %VIF doesn't deal with nan well, so first take them out
%     emgAnalysis.emgRegressionHelper.checkVIF(data(~any(isnan(data{:,{'Adapt','NonAdapt'}}),2),:),...
%         {'Adapt','NonAdapt'})
% 
%     emgAnalysis.emgRegressionHelper.checkVIF(data(~any(isnan(data{:,{'Adapt','NonAdapt','EnvTranOGminusTM'}}),2),:),...
%         {'Adapt','NonAdapt','EnvTranOGminusTM'})
% 
%     emgAnalysis.emgRegressionHelper.checkVIF(data(~any(isnan(data{:,{'Reactive','Contextual'}}),2),:),...
%         {'Reactive','Contextual'})
%     %This remains low for all scenarios
%     %After outlier removal, VIF remains low.
%     sgtitle(['Data distribution RmvOutlier ' num2str(rmOutlierFlag) ' Group=' num2str(getGroup) ' Indiv=' num2str(getIndiv)])
%     if saveResAndFigure
%         saveas(f,[resDir 'DataDist_rmOutlier_' num2str(rmOutlierFlag) char(byLegOrAsym) '_qq' '_Group' num2str(getGroup) '_Indiv' num2str(getIndiv) '.fig'])
%         saveas(f,[resDir 'DataDist_rmOutlier_' num2str(rmOutlierFlag) char(byLegOrAsym) '_qq' '_Group' num2str(getGroup) '_Indiv' num2str(getIndiv) '.png'])
%         
%         saveas(f2,[resDir 'DataDist_rmOutlier_' num2str(rmOutlierFlag) char(byLegOrAsym) '_hist' '_Group' num2str(getGroup) '_Indiv' num2str(getIndiv) '.fig'])
%         saveas(f2,[resDir 'DataDist_rmOutlier_' num2str(rmOutlierFlag) char(byLegOrAsym) '_hist' '_Group' num2str(getGroup) '_Indiv' num2str(getIndiv) '.png'])
%     end
% 
% 
% end
% 
% 
% 
% % % %% now let's try the same model with outlier removed. 
% % % lme_outlierRmv = fitlme(data_outlierRmvd, ...
% % %     'EarlyAda ~ group*visit*Adapt + group*visit*NonAdapt  + (1 + Adapt + NonAdapt | SubID)')
% % % % Run diagnosis of the model
% % % f = utils.obsolete_lmeHelper.checkAssumptions(lme_outlierRmv);
% % % sgtitle('Diagnosis OutlierRmv')
% % % saveas(f,[resDir 'EarlyAda_PabloMdl_Diagnosis_rmOutlier_1' char(byLegOrAsym) '.fig'])
% % % saveas(f,[resDir 'EarlyAda_PabloMdl_Diagnosis_rmOutlier_1' char(byLegOrAsym) '.png'])
% % % %Result: it's slightly better but still not great, residual skewed,
% % % %espetially the upper quantile; homowcedasticity also violated, residual
% % % %likely positive for negative fitted val, then negative for positive fitted
% % % %val.
% % % 
% % % %%
% % % % utils.obsolete_lmeHelper.plotLMEInteraction(lme_outlierRmv, data,...
% % % %     'Adapt','group','VisitIdx','EarlyAda',{'Adapt','NonAdapt'})
% % % 
% % % %% now run the chat gpt code to visualize this results.
% % % close all; clc
% % % varNames = {'Adapt','NonAdapt'};
% % % [slopes,fs] = utils.obsolete_lmeHelper.plot3WaySlopesWithPairwise(lme_full, dataFull, {'Adapt', 'NonAdapt'}, 'group', 'VisitIdx')
% % % for i =1:numel(fs)
% % %     fs(i)
% % %     niceNames = xticklabels;
% % %     niceNames = strrep(niceNames,'false','YA');
% % %     niceNames = strrep(niceNames,'true','OA');
% % %     niceNames = strrep(niceNames,'1','Pre');
% % %     niceNames = strrep(niceNames,'2','Prac');
% % %     niceNames = strrep(niceNames,'3','Post');
% % %     xticklabels(niceNames);
% % %     sgtitle(sprintf('RmvOutlier=0, R2Adjusted = %.2f',lme_full.Rsquared.Adjusted))
% % %     saveas(fs(i),[resDir varNames{i} '_fitlME_slopeComp' char(byLegOrAsym) '.fig'])
% % %     saveas(fs(i),[resDir varNames{i} '_fitlME_slopeComp' char(byLegOrAsym) '.png'])
% % % end
% % % 
% % % %TODO: this can be made better by specifiying the table better (group =
% % % %ya,oa directly, and visit = v01,v02, etc)
% % % 
% % % [slopes_outlierRmd,fs] = utils.obsolete_lmeHelper.plot3WaySlopesWithPairwise(lme_outlierRmv, data_outlierRmvd, {'Adapt', 'NonAdapt'}, 'group', 'VisitIdx')
% % % for i =1:numel(fs)
% % %     fs(i)
% % %     niceNames = xticklabels;
% % %     niceNames = strrep(niceNames,'false','YA');
% % %     niceNames = strrep(niceNames,'true','OA');
% % %     niceNames = strrep(niceNames,'1','Pre');
% % %     niceNames = strrep(niceNames,'2','Prac');
% % %     niceNames = strrep(niceNames,'3','Post');
% % %     xticklabels(niceNames);
% % %     sgtitle(sprintf('RmvOutlier=1, R2Adjusted = %.2f',lme_outlierRmv.Rsquared.Adjusted))
% % %     saveas(fs(i),[resDir varNames{i} '_fitlME_slopeComp_rmOutlier' char(byLegOrAsym) '.fig'])
% % %     saveas(fs(i),[resDir varNames{i} '_fitlME_slopeComp_rmOutlier' char(byLegOrAsym) '.png'])
% % % end
% % % 
% % % %% Printout
% % % clc
% % % fprintf('\n...........full dataset model ...........\n')
% % % lme_full
% % % lme_full.Rsquared
% % % fprintf('\n...........Pairwise Adapt Slope ...........\n')
% % % slopes{1}.PairwiseContrast
% % % slopes{1}.PairwiseP
% % % 
% % % fprintf('\n...........Pairwise NonAdapt Slope ...........\n')
% % % slopes{2}.PairwiseContrast
% % % slopes{2}.PairwiseP
% % % 
% % % fprintf('\n...........Outlier removed model ...........\n')
% % % lme_outlierRmv
% % % lme_outlierRmv.Rsquared
% % % fprintf('\n...........Pairwise Adapt Slope outlier removed ...........\n')
% % % slopes_outlierRmd{1}.PairwiseContrast
% % % slopes_outlierRmd{1}.PairwiseP
% % % 
% % % fprintf('\n...........Pairwise NonAdapt Slope ...........\n')
% % % slopes_outlierRmd{2}.PairwiseContrast
% % % slopes_outlierRmd{2}.PairwiseP
% % % 
% % % %% 
% % % coeffTable = dataset2table(lme.Coefficients);
% % % disp('Fixed-Effects Coefficients:');
% % % disp(coeffTable);
% % % 
% % % % --- 2. Interaction Plot ---
% % % % We will visualize the 3-way interaction for the first continuous variable
% % % figure('Color', 'w');
% % % plotSlice(lme); 
% % % title('Interaction Slices for Mixed Model');
% % % 
% % % % Alternative: Detailed interaction plot for a specific continuous variable (e.g., x1)
% % % % Use 'randomEffects', false to show the population-level trend
% % % figure('Color', 'w');
% % % stats = plotInteraction(lme, catVars{1}, catVars{2}, 'Continuous', contVars{1});
% % % ylabel(responseVar);
% % % grid on;
% 
% %% make sure i understood this, test if running a simpler model is my R2 lower, if so meaning the R2 is valid and our regressors are valid.
% % lme2 = fitlme(data, ...
% %     'EarlyAda ~ group*VisitIdx*Adapt')
% % lme2.Rsquared
% 
% %perhaps helpful torun the tranditional model for visualizations (at least
% %for the checkerboards and for beta plots for comparisons)
% 
% %% Run the group median model for comparison
% medianResDir = [resDir filesep 'GpMedianMdl' filesep];
% close all; clc
% diary([medianResDir 'log-mdlOutput.log'])
% medianMdls = {};
% for gp = 1:2 %ya, then oa
%     if gp == 1
%         groupID = 'ya';
%         data = yaData;
%     elseif gp == 2
%         groupID = 'oa';
%         data = oaData;
%     end
%     possibleTypes = enumeration('emgAnalysis.legDatType');
%     for i = 1:numel(possibleTypes)
%         if possibleTypes(i) == emgAnalysis.legDatType.bothLegs
%             dataPerFlip = data.allData;
%         elseif possibleTypes(i) == emgAnalysis.legDatType.asym
%             dataPerFlip = data.allData_asym;
%         end
%         char(byLegOrAsym) = ['_' char(possibleTypes(i))];
%         %first get regressors per group, that stays the same regardless of the
%         %visits
%         data_regressor = dataPerFlip(dataPerFlip.VisitIdx == 1,{'Adapt','NonAdapt'});
%         emgAnalysis.emgRegressionHelper.checkVIF(data_regressor,{'Adapt','NonAdapt'})
%         % Run the regression model -> Will do later as a group
%         % {'Trans1OG','Trans2TM','EarlyAda','Adapt','NonAdapt',...
%         %     'AdaptSwapLeg','EnvTranOGminusTM','EnvTranTMminusOG','NonAdaptWtEnvTrans',...
%         %     'OGPost','TMPost','Reactive','Contextual'});
%         %now get the yvar
%         y = [dataPerFlip{dataPerFlip.VisitIdx == 1,'EarlyAda'},...
%             dataPerFlip{dataPerFlip.VisitIdx == 2,'EarlyAda'},...
%             dataPerFlip{dataPerFlip.VisitIdx == 3,'EarlyAda'}];
%         y = array2table(y, 'VariableNames',{'EarlyAdaPre','EarlyAdaPrac','EarlyAdaPost'});
%         normalizeData = false;
%         %run the Early adapt model
%         [medianMdls(i, :),~,~,f] = emgAnalysis.emgRegressionHelper.runRegressionNirs([y,data_regressor],...
%             {'EarlyAdaPre ~ Adapt + NonAdapt','EarlyAdaPrac ~ Adapt + NonAdapt','EarlyAdaPost ~ Adapt + NonAdapt',},...
%             normalizeData, saveResAndFigure, medianResDir, [groupID char(byLegOrAsym) '_earlyAda_Pablo_Coef'],[groupID ' ' char(byLegOrAsym)]);
%     end
% end
% diary off
% 
% %% Visualize the regressors and the output
% 
% %% Step4. Run the group model per session to get a sense of the data progression
% % for vIdx = 1:numel(visitName)
% %     for flip = [1,2]
% %         % Run the regression model -> Will do later as a group
% %         % {'Trans1OG','Trans2TM','EarlyAda','Adapt','NonAdapt',...
% %         %     'AdaptSwapLeg','EnvTranOGminusTM','EnvTranTMminusOG','NonAdaptWtEnvTrans',...
% %         %     'OGPost','TMPost','Reactive','Contextual'});
% %         normalizeData = false;
% %         %run the Early adapt model
% %         currModels = cell(1,1);
% %         currModels{1}= emgAnalysis.emgRegressionHelper.runRegressionNirs(Data,{'EarlyAda ~ Adapt + NonAdapt'},...
% %             normalizeData, saveResAndFigure, resDir{vIdx,i}, [subjectsToPlotID{vIdx,i} char(byLegOrAsym) '_earlyAda_Pablo']);
% %         %run the TM and OGPost together to plot them together, always
% %         %run with the env trans regressor, if it's not needed, will
% %         %show up as not significant
% %         currModels(2:3) = emgAnalysis.emgRegressionHelper.runRegressionNirs(Data,{'Trans1OG ~ Adapt + NonAdapt + EnvTranOGminusTM','Trans2TM ~ Adapt + NonAdapt + EnvTranTMminusOG'},...
% %             normalizeData, saveResAndFigure, resDir{vIdx,i}, [subjectsToPlotID{vIdx,i} char(byLegOrAsym) '_Trans_PabloEnv']);
% %         %TODO: could potentially run a forward selection to see if all
% %         %3 regressors will be selected. For now I want to do hypothesis
% %         %driven. 
% %         % fit without intercept
% %         % emgAnalysis.emgRegressionHelper.runRegressionNirs(Data,{'Trans1OG ~ Adapt + NonAdapt + EnvTranOGminusTM-1','Trans2TM ~ Adapt + NonAdapt + EnvTranTMminusOG-1'},...
% %         %     normalizeData, saveResAndFigure, resDir{vIdx,i}, [subjectsToPlotID{vIdx,i} char(byLegOrAsym)]); %results very similar with or without intercept, the pattern of each regressor's magnitude remains the same
% %         %Note R2 is not valid since we fitted with no constant (not
% %         %sure why we don't want the constant to first take care of the
% %         %mean?)
% %         %Run the same model now normalizing the regressor by it's norm.
% %         %(shrink each vector to unit vector). The regression will focus
% %         %on direction only and not magnitude. This doesn't seem to make
% %         %a lot of sense to me right now.
% %         % emgAnalysis.emgRegressionHelper.runRegressionNirs(Data,{'Trans1OG ~ Adapt + NonAdapt + EnvTranOGminusTM','Trans2TM ~ Adapt + NonAdapt + EnvTranTMminusOG'},...
% %         %     true, saveResAndFigure, resDir{vIdx,i}, [subjectsToPlotID{vIdx,i} char(byLegOrAsym)]);
% %         
% %         if flip == 2
% %             % Run dulce's model of y ~ contextual + reactive, fit with constants
% %             % The fit is way better if using asym, individual leg doesn't
% %             % fit good. So run for asym only. 
% %             % Note ingeneral asym fit is better for both the transition model as
% %             % well as dulce's model. Pablo's model seems to fit better than
% %             % Dulce's model.
% %             currModels{4} = emgAnalysis.emgRegressionHelper.runRegressionNirs(Data,{'EarlyAda ~ Reactive + Contextual'},...
% %                 normalizeData, saveResAndFigure, resDir{vIdx,i}, [subjectsToPlotID{vIdx,i} char(byLegOrAsym) '_earlyAda_Dulce']);
% %             currModels(5:6) = emgAnalysis.emgRegressionHelper.runRegressionNirs(Data,{'OGPost ~ Reactive + Contextual','TMPost ~ Reactive + Contextual'},...
% %                 normalizeData, saveResAndFigure, resDir{vIdx,i}, [subjectsToPlotID{vIdx,i} char(byLegOrAsym) '_Trans_Dulce']);
% %         end
% %     end
% % end
% 
% %% Step5. main analysis, use all data together.
% %% Step5.1. first fitler out data that has no variance (moving window var < certain thresholds)
% %Also maybe filter out data that has huge values (outliers?)
% 
% %% Step 5. run the linear mixed effect model