function [assumpCheckDir, sensitivityDir, dataResDir, data, subs, dataTblAll, commonMuscles, byLegOrAsym, vis2dOutlier, beforeRmBadMsStats, afterRmBadMsStats,afterQuartileStats] = Step2_2_setupData_rmBadMs(saveResAndFigure, rmBadMuscleMethod,rmquartileOutlierMtd,byLegOrAsym, resDir, data_bothleg,data_asym)
    % this function wraps around emgAnalysis.loadEMGDataForReg to do more
    % set up on the data (e.g., remove bad muscles, remove irrelevant
    % sessions and muscles), extracted to function to share common
    % preprocessing for any future iterations of running the model (e.g.,
    % hierarchical or single GLM or group model). 
    % 
    % [OUTPUTARGS] 
    %   - resDir: string of where to save the figures later. (a directory)
    %   - assumpCheckDir: string of directory to save assumption check
    %       results later. 
    %   - sensitivityDir: string of directory to save sensitivity analysis
    %       results later.
    %   - dataResDir: string of a directory to save data generated from
    %       analysis later. (this is result data that will be generated, in contrast to the input data which is what we
    %       will load here)
    %   - data: a table with all the data, this is the full table with
    %   muscle removed, but kept all sessions including practice and all
    %   muscles including the ones in OA only
    %   - subs: cell array of subject IDs
    %   - dataTblAll: data table with practice session and uncommon muscle
    %       removed, this is a reduced version of the data object. 
    %   - commonMuscles: categorical array of the common muscle names
    %   - byLegOrAsym: emgAnalysis.legDatType represent what kind of data
    %       we got (asym or byleg, by default we will get by leg). This is
    %       used as a saving tag for me to know what data was analyzed in
    %       the future when revisigin figures or results saved.
    %   - vis2dOutlier: a table of outliers identified by visualizing the y
    %       vs x scatter plot in 2D space
    %   - beforeRmBadMsStats, afterRmBadMsStats, afterQuartileStats: before and after removing
    %       bad muscles, afte afterming removing quantile outliers, the nan
    %       distirbution stats
    % 
    % [InputArgs]: 
    %   - localData: boolean, whether or not to laod data locally from the
    %           server
    %   - getGroup: boolean, whether or not to load group data.
    %   - getIndiv: boolean, whether or not to use load indiv data. both
    %       group and indiv can be true which will try to look for a file
    %       called Group1_indiv1 if it exists when we extracted the data. For
    %       now most likely we will use indiv = true, group = false.
    %   - saveResAndFigure: a boolean flag to indicate if the results should be
    %       saved, true to create folders to save results.
    %   - rmBadMuscleMethod: Enum of class emgAnalysis.obsolete_rmBadMscMtd. 3 options, 
    %           the last 2 correspond to columns in the bad
	%           muscle excel sheet:aggressive = "RemoveAnyWithSuspecion_ShouldConsiderExcludingByLeg_decisionMad"]
    %           or conservative "Conservative_ShouldConsiderExcludingByLeg_decisionMadeBySLOn3_9"], ["badMuscles"]);
    %   - resDir: directory to save figures generated form load data step2
    %   - data_bothlegs: big data table for data from both legs
    %   - data_asym: data table for data that representing asymmetry
    %       between legs.
    %   - byLegOrAsym: class emgAnalysis.legDatType: determining which data
    %       type to set up (set categorical, remove irrelevant values, etc.)
    %   
    % See also: emgAnalysis.loadEMGDataForReg.m
    %
    % $Author: Shuqi Liu $	$Date: 2026/03/11 11:01:20 $
    
    %% Step1. Load data
    assumpCheckDir = [resDir filesep 'AssumptionCheck' filesep];
    sensitivityDir = [resDir filesep 'sensitivityAnalysis' filesep];
    dataResDir = [resDir filesep 'ResultData' filesep];

    if saveResAndFigure
        if ~isfolder(resDir)
            mkdir(resDir);
        end
        if ~isfolder(assumpCheckDir)
            mkdir(assumpCheckDir);
        end
        if ~isfolder(sensitivityDir)
            mkdir(sensitivityDir);
        end
        if ~isfolder(dataResDir)
            mkdir(dataResDir);
        end
    end

    byLegOrAsym %display it
    if byLegOrAsym == emgAnalysis.legDatType.bothLegs
        data = data_bothleg;
    elseif byLegOrAsym == emgAnalysis.legDatType.asym
        data = data_asym;
    end

    %% Step 1.2. Check data length
    % Step1.3. just to make sure: Printout unique visits and subIDs 
    fprintf('\n\n-------- Checking data, print out unique subjects (should have 21 YA, 21 OA) and visits (should have 1-3) ------- \n\n')
    subs = unique(data.SubID) %should have 21 YA, and 21 oA
    unique(data.VisitIdx)

    if byLegOrAsym == emgAnalysis.legDatType.bothLegs
        refYA = 240; refOA = 336;
    elseif byLegOrAsym == emgAnalysis.legDatType.asym
        refYA = 120; refOA = 336/2;
    end
    for s = 1:numel(subs)
        %check length
        for vIdx = 1:3
            if contains(subs{s},'AUC') && sum(data.VisitIdx == vIdx & ismember(data.SubID,subs{s})) ~= refYA %for AUC
                warning('Diff than expected num of muscles found for visitIdx %d %s.',vIdx,subs{s})
            elseif contains(subs{s},'AUF') && sum(data.VisitIdx == 3 & ismember(data.SubID,subs{s})) ~= refOA %for AUF
                warning('Diff than expected num of muscles found for visitIdx %d %s.',vIdx, subs{s})
            end
        end
    end
    %expected to see AUC05V01 (missing data for V01).

    %% Step 1.3 check for missing data 
    % 1.AUC05V01 doesn't have usable EMG. No V01 data even included, data for
    %       V02 and V03 would have nan as regressors because using V01 regressors
    % 2.AUC14V02 missing 5 muscles
    % 3.AUC16V02 doesn't have positive shorts in V02. -- no impact on analysis
    % In older adults: 
    % 1. AUF05V01 missing 2 muscles (sMG, sLG);
    % 2. AUF07V01 missing the whole slow leg for TMBase and 1st split
    % (early Ada)
    
    % ---> Totalnan in reactive = 5 (AUC14) + 20 (AUC16) +
    % 2 (AUF05) + 14 (AUF07)  =  41, no need to count AUF05V01 as missing
    % because those data are not present to begin with.
    fprintf('\n\n-------- Checking for missing data and give a summary ------- \n\n')
    missingReact = data(isnan(data.ReactiveTMBaseRmd),:);
    if height(missingReact)./12 ~= 41 %expect this to be true
        error('Different than expected number of muscles showing nan in ReactiveTMBaseRmd')
    end
    unique(missingReact.SubID) %expec this to be AUC05, AUF05 and 07

    % --> total nan in contextual = 5 (AUC14V02) + 2 (AUF05) + 14 (AUF07)
    missingCont = data(isnan(data.ContextualTMBaseRmd),:);
    if height(missingCont)./12 ~= 21 %expect this to be true
        error('Different than expected number of muscles showing nan in contextual')
    end
    unique(missingCont.SubID) %expec this to be AUC05, AUF05 and 07

    % --> total missing anywhere in reac/conte/or earlyada = 41 (same as
    % react)
    missingAny = data(isnan(data.ContextualTMBaseRmd) | isnan(data.ReactiveTMBaseRmd) | isnan(data.EarlyAdaTMBaseRmd) ,:);
    if height(missingAny)./12 ~= 41 %expect this to be true
        error('Different than expected number of muscles showing nan in any locations of contextual, reactive, and early ada')
    end
    unique(missingAny.SubID) %expec this to be AUC05, AUF05 and 07, AUC14,15,20
    
    %tAUC07 is only missing because there is no TMBase, so reactive is only
    %actually missing in 5(AUC14) + 2 (AUF05) + 20 (AUC16)
    missingReact = data(isnan(data.Reactive),:);
    if height(missingReact)./12 ~= 27 %expect this to be true
        error('Different than expected number of muscles showing nan in Reactive')
    end
    unique(missingReact.SubID) %expec this to be AUC05, AUF05 and 07
    
    %Contextual is only missing in 5(AUC14) + 2 (AUF05)
    missingCont = data(isnan(data.Contextual),:);
    if height(missingCont)./12 ~= 7 %expect this to be true
        error('Different than expected number of muscles showing nan in Reactive')
    end
    unique(missingCont.SubID) %expec this to be AUC05, AUF05 and 07

    %earlyada is also missing in AUF07 because TMBase and 1st ada is gone
    %from that person
    missingAny = data(isnan(data.Contextual) | isnan(data.Reactive) | isnan(data.EarlyAda) ,:);
    if height(missingAny)./12 ~= 41 %expect this to be true
        error('Different than expected number of muscles showing nan in any locations of contextual, reactive, and early ada')
    else
        fprintf('\nTotal missing data for all relevant regressors: contextual, reactive, and earlyada %d unique muscle/sub/visit combinations',height(missingAny)./12)
        
    end
    missingany = unique(missingAny(:,{'SubID','VisitName','muscleNameOnly'})) 
    
    clear missing*

    %% Step 3. Remove bad muscles
    %list out continuous variables that will be set to nan later with bad
    %muscles
    
    %hard codde the common muscle list because i want to preserve the oder
    commonMuscles = {'GLU','VL','VM','SEMT','BF','MG','LG','SOL','PER','TA'};
    commonMuscles = [strcat('f',commonMuscles,'s'),strcat('s',commonMuscles,'s')]';
    %     commonMuscles = (unique(data.muscleNameOnly(ismember(data.group,'YA')))); %let's run it with the common set of muscles between OA and YA only.
    
    % Visualize the data after removal
    f= figure(); 
    subplot(1,2,1);
    scatter(data.Reactive,data.EarlyAda,'.')
    xlabel('Reactive');ylabel('EarlyAda')

    subplot(1,2,2);
    scatter(data.Contextual,data.EarlyAda,'.')
    xlabel('Contextual');ylabel('EarlyAda')
    sgtitle(sprintf('Before removing bad muscles'));
        
    if rmBadMuscleMethod ~= emgAnalysis.obsolete_rmBadMscMtd.none
        %display the table
        beforeRmBadMsStats = emgAnalysis.obsolete_getNanStats(commonMuscles,data)
             
        contVarCols = (~ismember(data.Properties.VariableNames,...
            {'group','SubID','visitFormatted','muscleLabels','muscleNameOnly','intervalNum','VisitName','VisitIdx','SubIdx'}));

        badmFDir = setupDataPath('AUC','','','');
        badmFDir = split(badmFDir,'AUC');
        badmusclesFullFile = readtable([badmFDir{1} filesep 'AUCAUFMAUEMGQualityOverview.xlsx']); 
        fprintf('\n\n-------- Removing bad muscles identified manually recorded in excel (file path: %s ------- \n\n',[badmFDir{1} filesep 'AUCAUFMAUEMGQualityOverview.xlsx'])
        if rmBadMuscleMethod == emgAnalysis.obsolete_rmBadMscMtd.aggressive
            badmuscles = badmusclesFullFile(~cellfun(@isempty, badmusclesFullFile.RemoveAnyWithSuspecion_MusclesWeShouldConsiderExcludingIfRunnin),:);
            badmuscles = renamevars(badmuscles, ["RemoveAnyWithSuspecion_MusclesWeShouldConsiderExcludingIfRunnin"], ["badMuscles"]);
        elseif rmBadMuscleMethod == emgAnalysis.obsolete_rmBadMscMtd.conservative
            badmuscles = badmusclesFullFile(~cellfun(@isempty, badmusclesFullFile.Conservative_ShouldConsiderExcludingIfRunningAnalysisByLeg_deci),:);
            badmuscles = renamevars(badmuscles, ["Conservative_ShouldConsiderExcludingIfRunningAnalysisByLeg_deci"], ["badMuscles"]);
        end
        badmuscles = renamevars(badmuscles, ["SubjectID_e_g__AUC01V01_AUCHas3SessionsV01_V02_V03_AndAUFHasV02"], ["subIDs"]);

        % for each row remove the data
        for i = 1:height(badmuscles)
            subj = badmuscles.subIDs{i};
            badms = badmuscles.badMuscles{i};
            %clean up the name to be a proper string array with no extra space
            badms = split(strip(badms),',');
            badms(cellfun(@isempty, badms)) = []; %remove empty
            badms = strip(badms);
            badms = strcat(badms,'s');
            %first 5 digit is subID, last 3 is visits
            %remove it all together is easier for now, since setting nan need to
            %loop through the list of continuous variables.
            fprintf('\nRemoving bad muscles in %s %s',subj,strjoin(badms,','))
            data{ismember(data.SubID, subj(1:5)) & ismember(data.VisitName,subj(6:end)) & ...
                ismember(data.muscleNameOnly,(badms)),find(contVarCols)} = nan; %for now remove it
        end
        
        %display the table
        afterRmBadMsStats = emgAnalysis.obsolete_getNanStats(commonMuscles,data)
        
        % Visualize the data after removal
        f2= figure(); 
        subplot(1,2,1);
        scatter(data.Reactive,data.EarlyAda,'.')
        xlabel('Reactive');ylabel('EarlyAda')

        subplot(1,2,2);
        scatter(data.Contextual,data.EarlyAda,'.')
        xlabel('Contextual');ylabel('EarlyAda')
        sgtitle(sprintf('After removing bad muscles',char(rmBadMuscleMethod)));
        
    else %set up emptys for return.
        beforeRmBadMsStats = table();
        afterRmBadMsStats = table();
    end
    
%     %% Try to detect the muscles that are flat. 
%     %1. just go with var < some value, detect flat, per person per muscle, per
%     %visit.
%     windowSize = 4;
%     varsOfInterest = {'EarlyAda', 'Reactive', 'Contextual'};%,'EarlyAdaTMBaseRmd', 'ReactiveTMBaseRmd', 'ContextualTMBaseRmd',...
%     %     'VoltEarlyAda', 'VoltReactive', 'VoltContextual','EarlyAdaTMBaseRmd', 'ReactiveTMBaseRmd', 'ContextualTMBaseRmd'};
%     %should look at volt valud if it's flat make the volt, tmbaseremoved all
%     %for that regressor nan.
%     flatms = cell(1,4); %sub, visit, m, variable
%     visits = unique(dataTblAll.visitFormatted);
%     for s = 1:numel(subs)
%         for m = 1:numel(commonMuscles)
%             for v = 1:numel(visits)
%                 curdata = dataTblAll(dataTblAll.SubID == subs{s} & dataTblAll.muscleNameOnly == commonMuscles(m) & ...
%                     dataTblAll.visitFormatted == visits(v),:);
%                 %if flat, mark the entire muscle nan.
%                 for var = 1:numel(varsOfInterest)
%                     temp = curdata.(varsOfInterest{var});
%                     bad = find(movvar(temp,windowSize) < 1e-9);
%                     if ~isempty(bad)
%                         fprintf('\n flat found %s %s %s %s',subs{s},visits(v),char(commonMuscles(m)),varsOfInterest{var});
%                         flatms(end+1,:) = {subs{s},visits(v),commonMuscles(m),varsOfInterest{var}};
%                     end
%                 end
%             end
%         end
%     end
%     %Results: doesn't work very well, only detect flat with window size 3 but some
%     %muscles have a quite period for window 3 that are "flat"
% 
%     %2. go with some example variance of good muscles, then anything below mark
%     %as bad? 
% 
%     %2. detect noisy?

    %% Step 4.1. Get remaining outliers by quartiles for all 3 variables of interests and save the results
    quartOutliers = data(isoutlier(data.EarlyAda,'quartiles'),:);
    temp = data(ismember(data.visitFormatted,'Pre'),:);
    quartOutliers = [quartOutliers; temp(isoutlier(temp.Reactive,'quartiles'),:)];
    temp = data(ismember(data.visitFormatted, 'Post'),:);
    quartOutliers = [quartOutliers; temp(isoutlier(temp.Contextual,'quartiles'),:)];
    quartOutliers = quartOutliers(:,{'SubID','VisitName','muscleNameOnly','visitFormatted','Reactive','Contextual','EarlyAda'});
    quartOutliersUnq = unique(quartOutliers(:,{'SubID','VisitName','muscleNameOnly'}),'rows');
    if saveResAndFigure
        %for now won't regenerate them, will just use the one SL annovated
        %on 3/12/2026
%         writetable(quartOutliersUnq,[dataResDir 'outlierMsByQuantile_rmBadM_' char(rmBadMuscleMethod) '.xlsx']);
    end

    %% Step 4.2 Remove the quartile outliers
    %outlierDir: the directory to load the excel file with bad muscle annotations that we will remove from data
    outlierDir = setupDataPath('AUC','','','');
    outlierDir = split(outlierDir,'AUC');        
    [data,f3] = emgAnalysis.removeQuartileOutlier(data, rmquartileOutlierMtd, outlierDir{1});
    afterQuartileStats = emgAnalysis.obsolete_getNanStats(commonMuscles,data)

    %Decision: for now decided to only do removal for quartile outliers
    %identified as yes in the excel, the aggressive (maybe) vs yes version
    %made little difference in the 2D plot.
    %Even with maybe, the extreme points are not fully removed because one of the extreme points look very valid in the traces.
    
    %% Step 5. Set up the table to always use session1 regressors for all ys (i.e., repeat the regressor in rows for v02 and v03)
    %Note this should be  done after all muscle rmeoval is done bc
    %otherwise needs to track repeat this again since the muscle removal
    %was done per session, the removal needs to carry over to data points
    %using that session's regressors.
    fprintf('\n\n-------- Setting up regressors to always use Session1 Reactive and Session 3 contextual \n\n');
    
    %first for reactive, set visit2 and 3 to be viist1.
    regressors  = {'Reactive','ReactiveTMBaseRmd','VoltReactiveTMBaseRmd','VoltReactive'};         
    for rIdx = 1:numel(regressors)
        data.([regressors{rIdx} 'ByVisit']) = data.(regressors{rIdx}); %save the original var into a new name so it's not lost.
        for s = 1:numel(subs)
            if strcmp(subs{s},'AUC05') %for AUC05, no data for auc05v01, so make the regressors nan for all following visits
                data.(regressors{rIdx})(data.VisitIdx == 2 & ismember(data.SubID,subs{s})) = nan;
                data.(regressors{rIdx})(data.VisitIdx == 3 & ismember(data.SubID,subs{s})) = nan;
            else %replace visit 2 and 3 by visit1
                for visit = 2:3
                    %only replace if there is data to begin with
                    if ~isempty(data.(regressors{rIdx})(data.VisitIdx == visit & ismember(data.SubID,subs{s})))
                        
                        %first let's check the muscle labels are in the same order,
                        %likely yes, but i'm paranoid and want to make sure the
                        %data order is preserved
                        if isequal(data.muscleLabels(data.VisitIdx == visit & ismember(data.SubID,subs{s})),...
                            data.muscleLabels(data.VisitIdx == 1 & ismember(data.SubID,subs{s})))
                        
                                %now replace the data in visit2 and 3 with
                                %visit1's reactie data
                                data.(regressors{rIdx})(data.VisitIdx == visit & ismember(data.SubID,subs{s})) = data.(regressors{rIdx})(data.VisitIdx == 1 & ismember(data.SubID,subs{s}));
                        
                        else
                            error('Mismatching muscle labels, check your data order for %s.',subs{s})
                        end
                    end
                end
            end
        end
    end
    
    %next for contextual, set visit1 and 2 to have contextual from V3
    regressors  = {'Contextual','ContextualTMBaseRmd','VoltContextualTMBaseRmd', 'VoltContextual'};         
    for rIdx = 1:numel(regressors)
        data.([regressors{rIdx} 'ByVisit']) = data.(regressors{rIdx}); %save the original var into a new name so it's not lost.
        for s = 1:numel(subs)
            for visit = 1:2
                %only replace if there is data to begin with (this will
                %safely handle AUC05V01 since it's empty will skip)
                if ~isempty(data.(regressors{rIdx})(data.VisitIdx == visit & ismember(data.SubID,subs{s})))
                    
                    %first let's check the muscle labels are in the same order,
                    %likely yes, but i'm paranoid and want to make sure the
                    %data order is preserved
                    if isequal(data.muscleLabels(data.VisitIdx == visit & ismember(data.SubID,subs{s})),...
                        data.muscleLabels(data.VisitIdx == 3 & ismember(data.SubID,subs{s})))
                    
                        %matched, now replace visit1and2 with visit3's
                        %contextual data
                        data.(regressors{rIdx})(data.VisitIdx == visit & ismember(data.SubID,subs{s})) = data.(regressors{rIdx})(data.VisitIdx == 3 & ismember(data.SubID,subs{s}));
                    else
                        error('Mismatching muscle labels, check your data order for %s.',subs{s})
                    end
                end
            end
        end
    end
    
    %% Step 5.2. Spot check if the replacement was successful
    %reactive all should equal visit1.
    checkres(1) = isequaln(data.Reactive(data.SubIdx == 1 & data.VisitIdx == 2), ...
        data.Reactive(data.SubIdx == 1 & data.VisitIdx == 1));
    
    checkres(2) = isequaln(data.Reactive(data.SubIdx == 15 & data.VisitIdx == 3), ...
        data.Reactive(data.SubIdx == 15 & data.VisitIdx == 1));

    %contextual all should equal to visit 3
    checkres(3) = isequaln(data.Contextual(data.SubIdx == 9 & data.VisitIdx == 1), ...
        data.Contextual(data.SubIdx == 9 & data.VisitIdx == 3));

    checkres(4) = isequaln(data.Contextual(data.SubIdx == 19 & data.VisitIdx == 2), ...
        data.Contextual(data.SubIdx == 19 & data.VisitIdx == 3));
    
    checkres(5) = isequaln(data.VoltContextualTMBaseRmd(data.SubIdx == 21 & data.VisitIdx == 2), ...
        data.VoltContextualTMBaseRmd(data.SubIdx == 21 & data.VisitIdx == 3));

    checkres(6) = isequaln(data.VoltReactive(data.SubIdx == 6 & data.VisitIdx == 3), ...
        data.VoltReactive(data.SubIdx == 6 & data.VisitIdx == 1));

    checkres(7) = isequaln(data.VoltReactive(data.SubIdx == 5 & data.VisitIdx == 3), ...
        data.VoltReactive(data.SubIdx == 5 & data.VisitIdx == 2));
    
    if any(~checkres)
        error('Data replacement for regressors failed, see check results (should be all true): %s', mat2str(checkres))
    end
    
%     %% Step3. Upon running the model, realize there are a lot of outliers in the data, investigate to see if they are true outliers or inflated outliers due to bad normalization condition.
%     %Do this without any data removal first, bc dat removal say 3SD is assuming
%     %normal distribution.
%     close all; clc
% %     vars = {'EarlyAda','Reactive','Contextual'};
%     dataTbl = data(:,{'EarlyAda','Reactive','Contextual','group','visitFormatted','muscleNameOnly','SubID','muscleLabels'});
%     %remove practice day to fit the primary model
%     dataTbl(ismember(dataTbl.visitFormatted,{'Practice'}),:) = [];
%     %If you look at the muscles that have values > 10 which mean 1000% higher
%     %than baseline activation in pre/post sessions only, they are all concentrated in VM/VL and all comes
%     %from YA, this means the quads data (in YA only collected VM/VL, no RF) is
%     %not usable in the model if we want to include all the data from all
%     %muscles (93 entries with early ada>1). If we use > 5, muscles that contribute to that is RF (quads in
%     %odler adults) and RF (only 2 entries), 37 entries for RF.
%     temp = dataTbl(dataTbl.EarlyAda>5,:);
%     unique(temp.muscleNameOnly)
%     %Result: inspected max earlyada, max contextual those are not real
%     %outliers, max reactive is an outlier because the traces is flat (sensors
%     %likely fell off or got loose). This means regardless of what outlier
%     %rejection method we choose, we are taking out majority of the data that
%     %are perfecly valid. A true outlier is when the data is flat lining, which
%     %unfortuantely I don't have that information at this level (needs to find
%     %in the data extraction step). e.g., AUF03V02
%     %ToDecide/Considerations: Fitting with all muscles won't work because the high
%     %values will be influential points in the model yet they are valid data
%     %points that shouldn't be removed.
%     %ToDecide/Considerations: determine if fitting per muscle will solve this problem, if a given
%     %muscle has high values in some participants but not all, and mismatched x
%     %and y suspect the same issue will persists. We may have to 1) run without
%     %quad muscles and report this as limitations, or 2) normalize by OGBaseline
%     %and again report this as a limitation that the normalization is by
%     %different speed range (not ideal). 
%     % -- no running by muscle doesn't always solve this. Still had high
%     % influential points in VM/VL and some other muscles.

    %% Step2. set up data table with proper categorical variables + remove the non common muscles and remove practice session
    fprintf('\n\n-------- Set categorical variables, remove uncommon muscles and practice session data from dataTblAll \n\n');
    %set up dataTblAll which will not have practice session or uncommon
    %muscles.
    dataTblAll = data;
    %remove uncommon muscle
    dataTblAll(~ismember(dataTblAll.muscleNameOnly,commonMuscles),:) = [];
    %remove practice session
    dataTblAll(ismember(dataTblAll.visitFormatted,'Practice'),:) = [];
    
    %set categorical after, other wise will remain the practice category
    %but with no data.
    dataTblAll = emgAnalysis.setCategoricalInTable(dataTblAll,{'group','SubID','visitFormatted','muscleLabels','muscleNameOnly','VisitName'},commonMuscles);
    
    %Get new common muscles in order and in categorical
    commonMuscles = unique(dataTblAll.muscleNameOnly);
    
    %check it's done correctly
    if ~all(ismember(unique(dataTblAll.muscleNameOnly), commonMuscles))
        error('Removing uncommon muscle failed. Check code.')
    end
    if any(ismember(unique(dataTblAll.visitFormatted), 'Practice'))
        error('Removing practice session failed. Check code.')
    end
    
    %% Step 6. Visualize the data
    f4=figure(); 
    subplot(1,2,1);
    scatter(dataTblAll.Reactive,dataTblAll.EarlyAda,'.')
    xlabel('Reactive');ylabel('EarlyAda')

    subplot(1,2,2);
    scatter(dataTblAll.Contextual,dataTblAll.EarlyAda,'.')
    xlabel('Contextual');ylabel('EarlyAda')
    sgtitle('Returned Data After All Setup')
    
    %from here reactive > 20, contextual > 5 are weird points.
    vis2dOutlier = dataTblAll(dataTblAll.Contextual>=5 | dataTblAll.Reactive >= 5 ,:)
    if saveResAndFigure
        writetable(vis2dOutlier,[dataResDir 'xgreaterthan5_2dVisual_rmBadM_' char(rmBadMuscleMethod) '.xlsx']);
        %f4 is even more cleaned because it removed the practice session,
        %the uncommon muscles, and replaced regressors to use session1
        %reactive and session3 contextual only.
        saveas(f4,[resDir 'rawdata_scatter_4_fullycleaned_rmbadms' char(rmBadMuscleMethod) '_rmquar_' char(rmquartileOutlierMtd)])
        saveas(f4,[resDir 'rawdata_scatter_4_fullycleaned_rmbadms' char(rmBadMuscleMethod) '_rmquar_' char(rmquartileOutlierMtd) '.png'])
        
        saveas(f,[assumpCheckDir 'rawdata_scatter_1_beforermBadMs'])
        saveas(f,[assumpCheckDir 'rawdata_scatter_1_beforermBadMs.png'])
        
        saveas(f3,[resDir 'rawdata_scatter_3_rmbadms' char(rmBadMuscleMethod) '_rmquar_' char(rmquartileOutlierMtd)])
        saveas(f3,[resDir 'rawdata_scatter_3_rmbadms' char(rmBadMuscleMethod) '_rmquar_' char(rmquartileOutlierMtd) '.png'])
        
        if exist('f2','var')
            saveas(f2,[assumpCheckDir 'rawdata_scatter_2_afterRmBadMs_' char(rmBadMuscleMethod)])
            saveas(f2,[assumpCheckDir 'rawdata_scatter_2_afterRmBadMs_' char(rmBadMuscleMethod) '.png'])
        end
    end
    
        %% outlier detection by muscles
    % dataTbl = dataTblAll(dataTblAll.muscleNameOnly == commonMuscles(1),:);
    % quaroutlierByM = dataTbl(isoutlier(dataTbl.EarlyAda,'quartiles'));
    %     isoutlier(dataTbl.Reactive,'quartiles') |...
    %     isoutlier(dataTbl.Contextual,'quartiles'),:);
    % quaroutlierNameByM = unique(quaroutlierByM(:,{'SubID','VisitName','muscleNameOnly'}),'rows');
    %this may find even more outliers, i want a less aggressive methods.
        

end