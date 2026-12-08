%% Step 0. Set up path to load and save data
close all; clear all; clc

saveResAndFigure = emgAnalysis.io.runConfig().saveFigures; %was hard-coded true; set in main_reproducePaper or emgAnalysis.io.runConfig
outlierMethod = emgAnalysis.rmOutlierMtd.threeSD;%emgAnalysis.rmOutlierMtd.threeMAD;%emgAnalysis.rmOutlierMtd.threeSD;
%for now remove bad muscle based on norm range
rmType = 'Norm'; %full option, just give a full string:NormRangeMeanSD

% Define commonly used variables
removeByMean = contains(rmType,'Mean');
removeByRange = contains(rmType,'Range');
removeBySD = contains(rmType,'SD');
removeByNorm = contains(rmType,'Norm');
removeManual = contains(rmType,'Manual');

%constructg the parm names in the order from proximal to distal
normalizedNormParams = emgAnalysis.emgConsts.yaMuscleOrder(end:-1:1);
normalizedNormParams = [strcat('Normf',normalizedNormParams,'_s_L2normPercentUnit'),strcat('Norms',normalizedNormParams,'_s_L2normPercentUnit')]';
msName = regexprep(regexprep(normalizedNormParams,'_s_L2normPercentUnit',''),'Norm','');
normalizedEMGPrefix=([strcat('Normf',emgAnalysis.emgConsts.yaMuscleOrder) strcat('Norms',emgAnalysis.emgConsts.yaMuscleOrder)]);
    
%% Main comparison loop
for normMtds = {emgAnalysis.emgNormMethod.TMFast}%{emgAnalysis.emgNormMethod.OGBase}
    close all; clc
    normMtd = normMtds{1};

    % Load data + set up log
    [OAIds, YAIds,studies,groupNameFormatted,visitNameFormatted,groupResDirByVist, ...
        resDir,dataPath, dataOAOrig, dataYAOrig]=emgAnalysis.loadGroupData(normMtd);
    resRootDir = resDir; %root folder to save the bad-muscle-removed data (used at the end)
    resDir = [resDir filesep 'compareBadMsRmvMtd' filesep char(outlierMethod) filesep];
    
    if saveResAndFigure && (~isfolder(resDir))
        mkdir(resDir)
    end
    
    %diary will be saved in the corresponding resdir folder
    if saveResAndFigure
        dateStamp     = char(datetime);
        dateStamp     = regexprep(dateStamp,{' ',':'},{'-','-'});
        diaryFileName = [resDir filesep 'log-find-badmuscles-normby_' char(normMtd) '-rm_' rmType ...
            dateStamp '.log'];
        diary(diaryFileName)
    end
    
    %% Recompute common norms
    fprintf('Recompuing norms for common muscles for OA\n');
    %the overall norm needs to be recomputed for both groups so that the
    %norms for all muscles in 1 leg or in both legs only uses common muscles.
    dataOAOrig = emgAnalysis.recalculateCommonMuscleNorms(dataOAOrig, strcat(emgAnalysis.emgConsts.commonMuscles,'_s'));
    
    %% Get outlier distirbution from the Norm and from the data
    % first Put all data into a cell array because that's the expected format
    % of the function
    adaptData=cellfun(@(x) x.adaptData,{dataOAOrig.Pre, dataOAOrig.Practice,dataOAOrig.Post,...
        dataYAOrig.Pre, dataYAOrig.Practice,dataYAOrig.Post},'UniformOutput',false); 
    %get the 3SD or 3MAD or quantile range that MATLAB's isoutlier uses to
    %define outliers, polling all the data available across all subjects all strides and all muscles.
    %From there define what's the "non-outlier" range of data, and any data
    %point (could be a single time point within a stride) that's outside of
    %the range, will be marked as nan in the next step.
    [f,normThresholds, normThresholdsAll] = ...
        emgAnalysis.aiFindBadMuscleHelper.getOutlierThreFromNorm(adaptData,...
        normalizedNormParams,outlierMethod,'beforeAnyRemoval');
    if saveResAndFigure
        set(gcf,'renderer','painters')
        saveas(f,[resDir 'emgPercentUnit_norm_beforeRemoval'])
        saveas(f,[resDir 'emgPercentUnit_norm_beforeRemoval'],'png')
    end
    
    % Another way to be outlier is if the stride has low variability, 
    % could also get distribution of var per stride across all people
    %then flag people outside of certain range.
    %Improvements: this is not fully working well for data rejection
    [f,sdThresholdAllL,sdThresholdAllU,sdThresholdLByMs,sdThresholdUByMs,rangeThresholdAllL,rangeThresholdAllU,...
        rangeThresholdLByMs,rangeThresholdUByMs,meanThresholdAllL,meanThresholdAllU, ...
        meanThresholdLByMs,meanThresholdUByMs]=emgAnalysis.aiFindBadMuscleHelper.getOutlierThreFromDataDistribution(adaptData, ...
                normalizedEMGPrefix,outlierMethod, msName,'beforeAnyRemoval');
    
    if saveResAndFigure
        set(gcf,'renderer','painters')
        saveas(f,[resDir 'emgPercentUnit_SD_Range_Mean_beforeRemoval'])
        saveas(f,[resDir 'emgPercentUnit_SD_Range_Mean_beforeRemoval'],'png')
    end
    
    %% Remove data with EMGNorm, get removal stats + figures
    tic
    dataOA = dataOAOrig;
    dataYA = dataYAOrig;
    
    if removeByNorm
        %if a given stride's norm is too high or too low from a range, set
        %that data point (could be a point within a stride) data to nan.
        fprintf('Removing bad muscles using EMGNorm outlier detection via %s\n',char(outlierMethod));
        [dataYA, dataOA,rmStatsTable,rmStatsBySub,rmStatsBySubInAdaptBase]=...
            emgAnalysis.aiFindBadMuscleHelper.removeBadMsFromNorm(dataYA, ...
            dataOA,normalizedNormParams,groupNameFormatted,visitNameFormatted,...
            OAIds, YAIds, normThresholds.allL,normThresholds.allU, msName);
    end
    
    if removeByRange || removeBySD || removeByMean
        %Improvements: this is not fully working well for data rejection
        fprintf('Removing bad muscles using SD(true/false=%d), Range(true/false=%d), or Mean (true/false=%d) outlier detection via %s\n',...
            num2str(removeBySD),num2str(removeByRange),num2str(removeByMean),char(outlierMethod));
        [dataYA, dataOA, rmStatsTable,rmStatsBySub,rmStatsBySubInAdaptBase,excessiveRemoval,excessiveRemovalAdaptBase] =...
                emgAnalysis.aiFindBadMuscleHelper.removeBadMsData(dataYA, dataOA, ...
                        normalizedNormParams, normalizedEMGPrefix,removeBySD,removeByRange,removeByMean,groupNameFormatted,...
                        visitNameFormatted,msName,OAIds, YAIds,rangeThresholdLByMs,rangeThresholdUByMs,sdThresholdLByMs,sdThresholdUByMs,...
                        meanThresholdAllL,meanThresholdAllU,meanThresholdLByMs,meanThresholdUByMs);
    end
    
    if removeManual
        %TODO: set hard cut off at 5
    end
    
    %% Plot removal stats
    f = emgAnalysis.aiFindBadMuscleHelper.plotRemovalRatio(rmStatsBySub, rmStatsBySubInAdaptBase, rmStatsTable, ...
                              msName, groupNameFormatted, visitNameFormatted, outlierMethod);
    if saveResAndFigure
        figure(f(1,1));
        set(gcf,'renderer','painters')
        saveas(f(1,1),[resDir 'emgPercent_removalRatio_all_byms_afterRmv' rmType])
        saveas(f(1,1),[resDir 'emgPercent_removalRatio_all_byms_afterRmv' rmType],'png')
        figure(f(1,2));
        set(gcf,'renderer','painters')
        saveas(f(1,2),[resDir 'emgPercent_removalRatio_all_allms_afterRmv' rmType])
        saveas(f(1,2),[resDir 'emgPercent_removalRatio_all_allms_afterRmv' rmType],'png')

        figure(f(2,1));
        set(gcf,'renderer','painters')
        saveas(f(2,1),[resDir 'emgPercent_removalRatio_adaptBaseOnly_byms_afterRmv' rmType])
        saveas(f(2,1),[resDir 'emgPercent_removalRatio_adaptBaseOnly_byms_afterRmv' rmType],'png')

        figure(f(2,2));
        set(gcf,'renderer','painters')
        saveas(f(2,2),[resDir 'emgPercent_removalRatio_adaptBaseOnly_allms_afterRmv' rmType])
        saveas(f(2,2),[resDir 'emgPercent_removalRatio_adaptBaseOnly_allms_afterRmv' rmType],'png')
    
        save([resDir 'rmStats_rmv' rmType],'rmStatsTable','rmStatsBySub','rmStatsBySubInAdaptBase')
    end

    %% Show distribution post removal
    [f] = emgAnalysis.aiFindBadMuscleHelper.getOutlierThreFromNorm(...
        cellfun(@(x) x.adaptData,...
        {dataOA.Pre, dataOA.Practice,dataOA.Post,...
        dataYA.Pre, dataYA.Practice,dataYA.Post},'UniformOutput',false),...
        normalizedNormParams,outlierMethod,['rmd ' rmType]);
    
    if saveResAndFigure
        set(gcf,'renderer','painters')
        saveas(f,[resDir 'emgPercentUnit_norm_afterRmv' rmType])
        saveas(f,[resDir 'emgPercentUnit_norm_afterRmv' rmType],'png')
    end
    
    [f]=emgAnalysis.aiFindBadMuscleHelper.getOutlierThreFromDataDistribution(cellfun(@(x) x.adaptData,...
        {dataOA.Pre, dataOA.Practice,dataOA.Post,...
        dataYA.Pre, dataYA.Practice,dataYA.Post},'UniformOutput',false), ...
        normalizedEMGPrefix,outlierMethod, msName,['rmd ' rmType]);
    
    if saveResAndFigure
        set(gcf,'renderer','painters')
        saveas(f,[resDir 'emgPercentUnit_SD_Range_Mean_afterRmv' rmType])
        saveas(f,[resDir 'emgPercentUnit_SD_Range_Mean_afterRmv' rmType],'png')
    end
    
    %% Recompute EMG norms after removal
    tic
    fprintf('Recomputing norms after removing data.\n')
    for gIdx = 1:numel(groupNameFormatted)
        for vIdx = 1:numel(visitNameFormatted)
            fprintf('Computing %s %s.......',groupNameFormatted{gIdx}, visitNameFormatted{vIdx});
            curdata = eval(['data' groupNameFormatted{gIdx} '.' visitNameFormatted{vIdx}]);
            for i = 1:numel(curdata.ID)
                adaptData = appendEMGNormParameters(curdata.adaptData{i}, ...
                    eval(['emgAnalysis.emgConsts.' lower(groupNameFormatted{gIdx}) 'MuscleOrder']),...
                    char(normMtd));
                eval(['data' groupNameFormatted{gIdx} '.' visitNameFormatted{vIdx} '.adaptData{i} = adaptData;']);
            end
        end
    end
    toc
    
    fprintf('Recompuing norms for common muscles aftering remoing bad muscles\n');
    %the overall norm (norms that involves more than 1 muscle) needs to be recomputed for both groups
    dataOA = emgAnalysis.recalculateCommonMuscleNorms(dataOA, strcat(emgAnalysis.emgConsts.commonMuscles,'_s'));
    dataYA = emgAnalysis.recalculateCommonMuscleNorms(dataYA, strcat(emgAnalysis.emgConsts.commonMuscles,'_s'));
    
    %% Plot EMG norm before and after removal
    close all;
    timecourseResDir = [resDir filesep 'timecourse' filesep];
    if saveResAndFigure && ~isfolder(timecourseResDir)
         mkdir(timecourseResDir);
    end
    %see norm in raw unit
    emgAnalysis.aiFindBadMuscleHelper.plotParamsAllMsAndByMs(dataOAOrig, dataYAOrig, ...
         regexprep(regexprep(normalizedNormParams,'Norm',''),'Percent','Raw'),...
         'BothLegEMGL2normRawUnitAvg', 'emgnorm', saveResAndFigure,timecourseResDir,['rawunit_rmd_none']);

    close all
    emgAnalysis.aiFindBadMuscleHelper.plotParamsAllMsAndByMs(dataOAOrig, dataYAOrig, ...
        normalizedNormParams,'BothLegEMGL2normPercentUnitAvg', 'emgnorm',...
        saveResAndFigure,timecourseResDir,['rmd_none']);
    
    close all
    emgAnalysis.aiFindBadMuscleHelper.plotParamsAllMsAndByMs(dataOA, dataYA, ...
        normalizedNormParams,'BothLegEMGL2normPercentUnitAvg', 'emgnorm',...
        saveResAndFigure,timecourseResDir, ['rmdNormOutlier_' char(outlierMethod)]);
    
    %% Show examples
    % AUC07V01	sVM	all	all	norm	y	datasheet mentioned no activity during OGBase. bad in all adaptation as the data range is just too big because of bad normalization as there is no activation during OGBase. This was flagged in EMGDataQuality Overview	n	y
    % AUC07V01	sVL	all	all	norm	y	datasheet mentioned no activity during OGBase. bad in all adaptation as the data range is just too big because of bad normalization as there is no activation during OGBase. This was flagged in EMGDataQuality Overview	n	y
    % AUC16V03	sVM	all	all	norm	y	Datasheet mentioned low activity in the left VM/VL throughout. Bad data throughout, the traces look bad too. Should have been marked elsewhere.	n	y
    % AUC13V03	sBF		[13,14,17,18,19,20]	raw	y	datasheet mentioned the sensor is loose during 1st OGPost, repaired and retaped after 1st OGPost, signal slighly better. Then in PosShort mentioend again lBF has weak connection. After data collection is complete, had notes that the sensor is loose. From the data (EMG norm) looks like it's loose since end of adaptation, all OGPost, then also since TMMid 2 (right after TMPost)		
    % AUC13V03	sSEMT		[13,14,15,16,19,20]	raw	y	datasheet mentioned the signal is bad because the wrapper came off and might be loose during 1st OGPost, retaped after 1st OGPost and commented that the signal was better. In last OGPost mentioned the sensor might be loose again and in the end of the experiment, noted the sensor is loose. In the data seems like 13,14,18,19 are clearly bad, 15,16 are bad in a few strides only either towards the middle or in the end. For now just take them all out since that sensor is getting loose and doesn't provide reliable contact		
    close all;
    msExamples = {'sVM','sVL','sVM','sBF','sSEMT'};
    grpExamples = [1,1,1,1,1];
    visitExamples = [1,1,3,3,3];
    subs = [7,7,16,13,13];
    threName = {'handpick3','3sdmean'};
    normIdx = 1;
    for normThre = [3.0, normThresholds.allU] %what i would say manually chosen vs what the mean would have chosen
        for ex = 1:numel(grpExamples)
            mIdx = ismember(msName,msExamples{ex});
            i = subs(ex);
            [fh,~,subID] = emgAnalysis.aiFindBadMuscleHelper.plotExample(dataYAOrig, dataOAOrig, rmStatsBySubInAdaptBase,...
                msExamples{ex}, grpExamples(ex),visitExamples(ex), mIdx, i ,groupNameFormatted,visitNameFormatted,OAIds,YAIds,normThre);
            if saveResAndFigure
                set(gcf,'renderer','painters')
                saveas(fh,[resDir sprintf('badms_example_normthre_%s_%s_%s',threName{normIdx},subID,msExamples{ex})])
                saveas(fh,[resDir sprintf('badms_example_normthre_%s_%s_%s',threName{normIdx},subID,msExamples{ex})],'png')
            end
        end
        normIdx = normIdx +1;
    end

    %% Save the new data with the bad muscle removed.
    if saveResAndFigure
        %save to the result root folder
        resDir = resRootDir; %(previously recovered by splitting the path on 'compareBadMsRmvMtd')
        save([resDir 'groupAdaptData_RmdBadMs_' char(outlierMethod) '_basedOn' rmType],'dataOA','dataYA','-v7.3')
    end
    diary off
end