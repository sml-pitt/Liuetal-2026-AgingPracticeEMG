%% Step0. Load data and set up log.
close all; clc; 
saveResAndFigure     = true;
loadRegData = true;
normMtd  = emgAnalysis.emgNormMethod.TMFast;
badMsRemoveMethod    = emgAnalysis.rmOutlierMtd.threeSD;
biasRmCond            = emgAnalysis.emgConsts.rmBiasTMBase;
loadBadMsRemovedData = true;
rmvBadStrides = false;

if ~exist('dataOA','var')  %assume no variable defined, start from scartch define them
    clearvars -except saveResAndFigure loadRegData normMtd badMsRemoveMethod biasRmCond loadBadMsRemovedData rmvBadStrides
    [OAIds, YAIds,dataPath, dataOA, dataYA, resDirRmdBiasRoot, ~] = ...
        emgAnalysis.loadDataStartLog(true, '-find-x1react-timeconstant', saveResAndFigure,[],[],[],...
        loadRegData, normMtd, badMsRemoveMethod, biasRmCond, loadBadMsRemovedData, rmvBadStrides);
else
    clearvars -except OAIds YAIds dataPath dataOA dataYA saveResAndFigure loadRegData normMtd badMsRemoveMethod biasRmCond loadBadMsRemovedData rmvBadStrides
    %if dataOA exists, assume the correct data is loaded (run this right after createRegBeta)
    %don't load again for speed.
    %don't take any output variables since they were set, skip them and
    %only get the resDir, calling the function to just start the log.
    [~, ~,~, ~, ~, resDirRmdBiasRoot, ~] = ...
        emgAnalysis.loadDataStartLog(false, '-find-x1react-timeconstant', saveResAndFigure,[],[],[],...
        loadRegData, normMtd, badMsRemoveMethod, biasRmCond, loadBadMsRemovedData, rmvBadStrides);
end

resDirRmdBiasTimeCons = [resDirRmdBiasRoot filesep dataName filesep 'timeconstants' filesep];
if saveResAndFigure && (~isfolder(resDirRmdBiasTimeCons)), mkdir(resDirRmdBiasTimeCons); end
    
%% Step 0.1. Define common non changing constatns
%using standard alpha
alpha = utils.autoStudyConst.alpha_val;
vif_threshold = emgAnalysis.emgConsts.vif_threshold;
visitLabels = emgAnalysis.emgConsts.visitNameFormatted([1,3]);
grpLabels = emgAnalysis.emgConsts.groupNameFormatted;
paramByMsBase = ([strcat('Normf',emgAnalysis.emgConsts.yaMuscleOrder(end:-1:1)) ,...
    strcat('Norms',emgAnalysis.emgConsts.yaMuscleOrder(end:-1:1))]);
msNames = strrep(paramByMsBase,'Norm',''); %include f and s, in the same order

%% Step 1. Inspect time constant of the reactive component and determine time window to use
%i.e., equivalent question is during what time window is it beneficial to
%have the reactive component. If it's 1-5 (overlap with the reactive
%component itself, it would suggest there is no need to use the reactive
%component, it's so transient that our model cannot capture it and we should 
% proceed with univariate model). Otherwise
%use the window where reactive is still present. 

%% Step1.1 Method 1, identify when the fit between full vs x1 or x2 only model was not significantly different anymore (focus on unbiased parameters)
strideToExclude = 0; %exclude from 1:strideToExclude (the min has to be > strideToExclude)

%minimum stride index (after first 5) that showed no difference between full and single reg model
%when full is not different from contextual anymore (p(full,x2) >= alpha), it would indicate that
%the reactive pattern has completely disappeared already.
%We only care about reg2(full vs contextual), extract both for completeness
% last dim = reg1, reg2. 
minStrideNoDiff = nan(numel(grpLabels), numel(visitLabels), numel(OAIds), numel(paramByMsBase), 2); 
%min stride index there is no difference for between full and simple model
%for 5 continuous stride, incase the no diff was just a fluke.
%Expectation: the two arrays should give similar results. If the min stride
%is consistently ~6/7 or < 10, means we have no time to get reactive response
%reliably, should proceed with 1 regrssor model. Otherwise choose the min
%stride across all people where we can still reliably see reactive (full
%fits better than any single regressor model).
minStrideNoDiff5Stride = nan(numel(grpLabels), numel(visitLabels), numel(OAIds), numel(paramByMsBase), 2);
for g = 1 : numel(grpLabels)
    for v= 1 : numel(visitLabels)
        curgrp = eval(['data' grpLabels{g} '.' visitLabels{v}]);
        for sub = 1:numel(curgrp.ID)
            for m = 1:numel(paramByMsBase)
                %parameter format: NormsBF_s_pval_full_vs_x2contextonly_unbiasedByTMBase
                data = curgrp.adaptData{sub}.getParamInCond(...
                    strcat(paramByMsBase{m},'_s_',{'pval_full_vs_x1reactonly',...
                    'pval_full_vs_x2contextonly','VIF'},'_unbiasedBy',biasRmCond),'Adaptation');
                 
                %focus on low VIF only
                if data(1,3) > vif_threshold
                    continue; %high VIF, skip
                else
                     data(:,3) = []; %remove column3 = VIF
                end
                % --- Part 1: find first index where value >= alpha, per column ---
                % make sure the index >5, first 5 strides excluded becuase they are part of the regressor 
                mask = data >= alpha;
                if strideToExclude > 0
                    mask(1:strideToExclude, :) = false;                 % disqualify indices 1..5
                end
                [hit, idx1] = max(mask, [], 1);       % max returns first occurrence of the mask (which is 0 or 1)
                idx1(~hit) = NaN;                     % hit is 0 or 1 per column = find or not find.
                % if not found, set the idx for that column as nan .
                minStrideNoDiff(g,v,sub,m,:) = idx1;

                % --- Part 2: find first start index of 5 consecutive values >= alpha ---
                idx2 = nan(1, size(data,2));
                for c = 1:size(data,2)
                    mask   = data(:,c) >= alpha;
                    %convolve to calculate the # of trues in every 5
                    %consecutive numbers (using [1,1,1,1,1] to multiple a
                    %sliding window of 5 in the mask. 
                    run = conv(double(mask), ones(5,1), 'valid');   % length N-4; value=5 means 5-in-a-row starting here
                    %get the first occurance of 5 and also the index > 5
                    %(excluding the first 5 strides)
                    s   = find(run == 5 & (1:numel(run))' > strideToExclude, 1, 'first');
                    if ~isempty(s)
                        idx2(c) = s;
                    end
                end
                minStrideNoDiff5Stride(g,v,sub,m,:) = idx2;
            end
        end
    end
end

%fix the data for AUC05V01, 1-4 has data, 5should have no data, 6-end
%should have data, the way it was inserted end will have no data, so swap
%end to position 5.
minStrideNoDiff(1,1,:,:,:) = minStrideNoDiff(1,1,[1:4, end, 5:end-1],:,:);
minStrideNoDiff5Stride(1,1,:,:,:) = minStrideNoDiff5Stride(1,1,[1:4, end, 5:end-1],:,:);

%% Step 1.1.2 Summarize the finding but focus on YA V01 (baseline status only) + should focus on the continuous 5 stride to avoid only 1 stride no difference bc of noise
close all; clear f distributionF %rset variable
distributionF = figure('units','normalized','outerposition',[0 0 0.9 0.9]);
simpleMdlNames = {'x1reactonly','x2contextonly'};
msDataDim = 4; %curdata will be grp x visit x sub x muscles
subDataDim = 3;
for sm = 1:numel(simpleMdlNames)
    %at this stage only low VIF data was retained, higher VIF would have
    %nan.
    curdata = minStrideNoDiff5Stride(1,1,:,:,sm); %focus on grp1, visit1
    suffix = 'minNoDiffStride5Cont';
    figure(distributionF); %bring to focus so that the subplot will be created on the right canvas.
    [f(sm), ~] = emgAnalysis.emgRegressionHelper.plotHistAndValByMs(curdata, ...
        grpLabels(1), visitLabels(1), YAIds', msNames, ...
        ['Full vs ' simpleMdlNames{sm} ' ' suffix], subDataDim, msDataDim, subplot(1,2,sm));
end

if saveResAndFigure
    figures = [distributionF;f(:)];
    saveSuffx = ['histogram',strcat('byMs_', simpleMdlNames)];
    for fidx = 1:numel(figures)
        figure(figures(fidx));
        set(gcf,'renderer','painters')
        saveas(figures(fidx),[resDirRmdBiasTimeCons filesep 'lowvif_min5ContStridNoDiff_fullVs1regMdl_' saveSuffx{fidx}]);
        saveas(figures(fidx),[resDirRmdBiasTimeCons filesep 'lowvif_min5ContStridNoDiff_fullVs1regMdl_' saveSuffx{fidx}],'png');
    end
end

%Result: focus on contextual vs full model, the min is 1 which means there
%are some participants that had contextual showing no difference with the
%full model starting at stride 1-5 where the y = reactive, in those cases
%it also suggests the reactive vs contextual must be very similar.

% %% Step1.1.2. Summarize the finding - per group (not needed, should
% decide based on group1 visit1, i.e., YAPre)
% close all; clc
% %get the min overall, then min per group, per visit, per muscle
% overallMin = min(minStrideNoDiff,[],'all')
% overallMin5cont = min(minStrideNoDiff5Stride,[],'all')
% MinByGrpVsMs = nan(numel(grpLabels),numel(visitLabels),size(minStrideNoDiff5Stride,4));
% MinByGrpVsMs5cont = MinByGrpVsMs;
% 
% %plot it using plotMusclePerLegSummary
% simpleMdlNames = {'x1reactonly','x2contextonly'};
% for sm = 1:numel(simpleMdlNames)
%     %first convert data into table format, wide format, 1column per muscle,
%     %rows should include all groupxvisit combo with 1 column for group and
%     %1 column for visit, 1 column for subjects.
%     for dataType = 1:2 %min vs min5 cont
%         if dataType == 1
%             curdata = minStrideNoDiff(:,:,:,:,sm);
%             suffix = 'minNoDiffStride';
%         else
%             curdata = minStrideNoDiff5Stride(:,:,:,:,sm);
%             suffix = 'minNoDiffStride5Cont';
%         end
%         subids = reshape(repmat([YAIds;OAIds],2,1),[],1);
%         dataTable = emgAnalysis.emgRegressionHelper.reformatDataIntoWide(curdata, grpLabels, ...
%            visitLabels, subids, msNames);
%         linkYs = true;
%         f(dataType,sm) = emgAnalysis.aiUtils.plotMusclePerLegSummary(['Full vs ' simpleMdlNames{sm} ' ' suffix],...
%             size(minStrideNoDiff5Stride,4)/2, dataTable, ...
%             [],[],[],[],[],[],[],[],[],msNames,[],[],[],grpLabels,false,[],linkYs); 
%     end
% 
% 
%     for m = 1:size(minStrideNoDiff5Stride,4)
%         for g = 1 : numel(grpLabels)
%             for v= 1 : numel(visitLabels)
%                 MinByGrpVsMs(g,v,m,sm) = min(minStrideNoDiff(g,v,:,m, sm),[],'all');
%                 MinByGrpVsMs5cont(g,v,m,sm) = min(minStrideNoDiff5Stride(g,v,:,m, sm),[],'all');
%             end
%         end
%     end
% end
% 
% figure('units','normalized','outerposition',[0 0 0.9 0.9]);
% subplot(2,2,1); histogram(minStrideNoDiff(:,:,:,:,1)); xlabel('Min no diff full vs x1 react'); ylabel('Count (out of 1680 = 21sub x 2grp x 2 visits x 20 muscles)');
% subplot(2,2,2); histogram(minStrideNoDiff(:,:,:,:,1),'binwidth',1); xlabel('Min5Cont no diff full vs x1 react')
% subplot(2,2,3); histogram(minStrideNoDiff(:,:,:,:,2)); xlabel('Min no diff full vs x2 context'); ylabel('Count (out of 1680 = 21sub x 2grp x 2 visits x 20 muscles)');
% subplot(2,2,4); histogram(minStrideNoDiff(:,:,:,:,2),'binwidth',1); xlabel('Min5Cont no diff full vs x2 context')
% linkaxes

%% Step1.2. Method2 & 3: Tyrell 2014 and Reisman 2022, get the adaptation rate of betax1 and beta x2 in the full model in YAPRE + fitting exp models
%Define Plateau = first 5 stride bin in which 4/5 fell within the IQR of
%the last 30 strides of adaptation. Rate = number of strides needed to
%reach plateau. 
% Tyler et al., Plateau = last 30 strides avg.
% use a 5 stride bin when 4/5 strides in the bin fell within +-1
%SD of the last 30 strides + When criterion was met for 4 consecutive bins,
%plateau has been achieved, and the 1st stride for this 4 consecutive bins = rate of adaptation
%Rate = 0 if first 30 and last 30 showed no difference.
%Ref: Learning the spatial features of a locomotor task is slowed after stroke
% 1) Christine M. Tyrell, Erin Helm, and Darcy S. Reisman
% Journal of Neurophysiology 2014 112:2, 480-489 10.1152/jn.00486.2013
% 2) which cited 1: Thompson ED, Reisman DS. Split-Belt Adaptation and Savings in People With Parkinson Disease. J Neurol Phys Ther. 2022 Oct 1;46(4):293-301. doi: 10.1097/NPT.0000000000000411. Epub 2022 Aug 17. PMID: 35980730; PMCID: PMC9529810.
%Modify to define plateau = SS window (last 40 preceding the last 5)

%extract data per muscle, per person in YAPre, of their adaptation rate
%Then plot the results like above (histogram overall) and per muscle to see
%what's the adaptation rate of each beta (fast/slow adapting or how many strides we can still see these 2 components changing).
%if rate <=5 means we have no change of capturing that component. 
close all; clc
plotFit = true; %plot the single and double exp fit.
g = 1; v = 1;
curgrp = eval(['data' grpLabels{g} '.' visitLabels{v}]);

%use YAID for consistency throughout will have nan for auc05
stirdes2SS1SD = nan(numel(YAIds),numel(msNames),2); %2 for 2 parameters x1, then x2 betas
strides2SSIQR = stirdes2SS1SD;
strides2SS2ExpMdlFast = stirdes2SS1SD;
strides2SS2ExpMdlSlow = stirdes2SS1SD;
r2s = stirdes2SS1SD;
strides2SS1ExpMdl = stirdes2SS1SD;
r2s_single = stirdes2SS1SD;

for sub = 1:numel(YAIds)
    if strcmpi(YAIds{sub},'AUC05')
        continue;
    end
    if sub <=5
        curadapt = curgrp.adaptData{sub};
        curadapt = curadapt.removeBadStrides();
    else %after 05, index before 1.
        curadapt = curgrp.adaptData{sub-1};
        curadapt = curadapt.removeBadStrides();
    end
   
    for m = 1:numel(msNames)
        %get coef for x1 and x2 and focus on lowvif only
        params = strcat(paramByMsBase{m},'_s_',{'coef_lowvif_x1react',...
                'coef_lowvif_x2context'},'_unbiasedBy',biasRmCond);
        paramDispName = strcat(msNames{m},{'x1react(lowvif coef)','x2context(lowvif coef)'});
        data = curadapt.getParamInCond(params,'Adaptation');

        if all(all(isnan(data(:,1:2)))) %everything is nan (this was a high VIF case) skip
            continue;
        end
        if m == 20 %plot only sTA to reduce number of total plot
            plotFit = true;
        else
            plotFit = false;
        end
        [stirdes2SS1SD(sub,m,:),strides2SSIQR(sub,m,:),strides2SS2ExpMdlFast(sub,m,:),strides2SS2ExpMdlSlow(sub,m,:), ...
            r2s(sub,m,:), strides2SS1ExpMdl(sub,m,:), r2s_single(sub,m,:)] = ...
            utils.CalcStrides2SS_AltMtd(data, [], paramDispName, numel(params), plotFit);
        if plotFit
            sgtitle([curadapt.subData.ID ' ' msNames{m}]);
            if saveResAndFigure
                set(gcf,'renderer','painters')
                saveas(gcf,[resDirRmdBiasTimeCons filesep 'example_exp_fit' curadapt.subData.ID ' ' msNames{m}]);
                saveas(gcf,[resDirRmdBiasTimeCons filesep 'example_exp_fit' curadapt.subData.ID ' ' msNames{m}],'png');
            end
        end
    end
end

%% 1.2.2. Get R2 (a sense of fitting quality)
%focus on x1react only
utils.plotViolinAndBox([reshape(r2s(:,:,1),[],1),reshape(r2s_single(:,:,1),[],1)],...
    {['doubleExp R2 ' regressors{1}],['singleExp R2 ' regressors{1}]},...
    1,2,{1,2},'R2 from curve fitting',saveResAndFigure, resDirRmdBiasTimeCons, ...
    ['curvefit_R2_' regressors{1}],[],[]);
      
%Result: fitting is ok/not very impressive, 75% percentile is below ~0.35
%of R2. Double exp fits slightly better but not dramatically different 
% (if we do paired analysis, it might show more clearly double might fit
% better than single), but overall none was fitting the data super well.
% So the tau from exp fitting should be interpretated with caution.

%% 1.3 Summarize the findings and from here choose # of strides
clc; close all; clear f distributionF %rset variable
distributionF = figure('units','normalized','outerposition',[0 0 0.9 0.9]);
regressors = {'x1react','x2context'};
fitType = {'stirdes2SS1SD','strides2SSIQR','strides2SS1ExpMdl','strides2SS2ExpMdlFast','strides2SS2ExpMdlSlow'};
fitTypeDispName = {'1SDofSS','IQRofSS','singleExp','doubleExpFast','doubleExpSlow'};
msDataDim = 2; %curdata will be sub x muscles,
subDataDim = 1;
for ft = 1:numel(fitType)
    for r = 1%:numel(regressors)
        %at this stage only low VIF data was retained, higher VIF would have
        %nan.
        curdata = eval([fitType{ft} '(:,:,r)']); %focus on grp1, visit1
        figure(distributionF); %bring to focus so that the subplot will be created on the right canvas.
        [f(ft,r), ~] = emgAnalysis.emgRegressionHelper.plotHistAndValByMs(curdata, ...
            grpLabels(1), visitLabels(1), YAIds', msNames, ...
            [fitTypeDispName{ft} ' ' regressors{r}], ...
            subDataDim, msDataDim, distributionF,numel(fitTypeDispName), 2, r + 2 * (ft - 1));
        
        % % subDataDim, msDataDim, subplot(numel(fitTypeDispName),2,r + 2 * (ft - 1)));
        if saveResAndFigure
            figure(f(ft,r));
            set(gcf,'renderer','painters')
            saveas(f(ft,r),[resDirRmdBiasTimeCons filesep 'lowvif_' regressors{r} '_'  fitTypeDispName{ft} ' _timeConstant']);
            saveas(f(ft,r),[resDirRmdBiasTimeCons filesep 'lowvif_' regressors{r} '_'  fitTypeDispName{ft} ' _timeConstant'],'png');
        end
    end
end

figure(distributionF);
sgtitle('Time Constant Distributions')
if saveResAndFigure
    set(gcf,'renderer','painters')
    saveas(distributionF,[resDirRmdBiasTimeCons filesep 'distri_lowvif_' regressors{r} '_alltypes']);
    saveas(distributionF,[resDirRmdBiasTimeCons filesep 'distri_lowvif_' regressors{r} '_alltypes'],'png');
end

%Result: inconclusive, the invalid is low across all muscle x all subjects,
%but if we focus on per muscle minimum, the minimum is often 0 or < 5 in
%the upper leg muscles. The estimation/evolution of curve changing from
%start/final value seems more robustly observed in lower leg muscles
%With a good amount of mscles having min in the 6-30 window. Therefore
%decide to move on in the next section to know exactly how much data will
%be lost depending on window size choice. 

%% 1.4. Determine how many will be plateaused already in windows 6-10 or 6-30
for ft = 1:numel(fitType) + 1
    for r = 1%:numel(regressors)
    %at this stage only low VIF data was retained, higher VIF would have
    %nan.
        if ft > numel(fitType)
            %get the min stride where full vs x2 contextualOnlyMdl showed no
            %difference (starting from that stride, x1 react does not
            %matter anymore)
            curdata = minStrideNoDiff5Stride(1,1,:,:,2); %gr1, visit1, datatype2 = x2 context
            curdata = curdata(:);
            dispname = 'Min5ContStride with full vs x2context had no difference.';
        else
            curdata = eval([fitType{ft} '(:,:,r)']); %focus on grp1, visit1
            curdata = curdata(:);
            dispname = fitTypeDispName{ft};
        end
        fprintf(['\nReg %s Fit type: %s, out of total non-nan = %d. \n' ...
            '       proportion invalid (under 5) = %.2f (invalid within react regressors)\n ' ...
            '       data within (5-10]  (included 5.1, 5.2, etc. data here even using 6-10 may or may not capture full x1react dynamic) = %.2f\n'...
            '       proportion valid if choose (6-10, or tau >10) = %.2f\n' ...
            '       proportion valid if choosen (6-30 or tau > 30)  = %.2f, '],...
            regressors{r},dispname, sum(~isnan(curdata)),...
            sum(curdata<=5)./sum(~isnan(curdata)),...
            sum(curdata>5 & curdata<=10)./sum(~isnan(curdata)),...
            sum(curdata>10)./sum(~isnan(curdata)),...
            sum(curdata>30)./sum(~isnan(curdata)));
        %valid if hoocse 6-10 means the data is not fully adapted yet
        %within 10 strides, can still capture some x1 react dynamic.
    end
end

%Result: 
% Method Jsticiation: a data point is considered valid if the curve is still changing
%within the window (plateau was not reached by the end of the window),
%e.g., choosing 6-10 can confidently capture all time seires that has tau >10, if the
%tau is withint [6,10] we may or may not be able to cpature the full
%dynamics (e.g., tau = 9 we are capturing a good amount, tau = 6.1, we are
%getting flat values in majority of the bin). 
% Results: min window size is 6-10 (we chose to do 5 stride bins a prior
% because this is a common choie, any less we may not have reasonable
% averages), in the min window, best case we can preserve 96% of the data (using 1SD of SS)
% The 1sd or IQR method tend to over estimate bc it's not the time constant
% rather it's the stride to plateau, whereas time constant is defined as
% reaching 66% of plateau.
% Worse case (double exp fast), only 60% of the data, following F-test we
% can preserve about 76% of the data. ---> Not perfect, considering data
% loss/unable to capture x1react dynamic in as high as 40% of the data, 
% even with the F test we could be fitting unncessary regrssor who likely
% won't capture anything in 24% of the data. 
% If we stick to 6-30, we could be loosing more than half of the data
% (F-test will only have 40% remains, whereas double exp fast we would only
% have 26% remains. 
% Decision: decide to go with 6-10 and 2 regressors because the time
% constant of x1reactive is likely > 10 and we have some benefits of
% including the additional regrssor in majority (76%) of the data points, for
% consistency will keep it but shorten the window to preserve the chance to
% see reactive dynamics as much as we can (e.g., if using 6-30, <1/2 of the
% data points are benefiting from this additional regressors)