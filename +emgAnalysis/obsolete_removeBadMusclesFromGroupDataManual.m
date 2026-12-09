function [dataYA, dataOA, muscleToRemove, rmStats]=obsolete_removeBadMusclesFromGroupDataManual(dataYA, dataOA, groupNameFormatted, visitNameFormatted, rmBadMuscleMethod, rmquartileOutlierMtd, justifiedOnly, dataPath)
    % Remove bad muscles from the groupAdaptationData objects that are in
    % the struct of dataYA and dataOA. Remove bad muscles by marking the
    % muscle data itself, the normalized version, and all relevant norms as
    % nan. Will first look for BadMusclesInSomeStridesOnly_AUCAUF to remove
    % specific stride and trials only (to preserve as much data as
    % possible), then look for AUCAUFMAUEMGQualityOverview which will have
    % all strides for that muscle removed, finally look for
    % AnnotatedBySL03122026-RmMore-outlierMsByQuantile which will also have
    % all strides for a given muscle removed.
    % 
    % [Prerequisite]: need access to these files on the server: 
    %   X:\Shuqi\YANirsAutomaticityStudy\Data\\BadMusclesInSomeStridesOnly_AUCAUF.xlsx'
    %   X:\Shuqi\YANirsAutomaticityStudy\Data\\AUCAUFMAUEMGQualityOverview.xlsx'
    %   X:\Shuqi\YANirsAutomaticityStudy\Data\\AnnotatedBySL03122026-RmMore-outlierMsByQuantile .xlsx'
    %
    % [OUTPUTARGS]
    %   - dataYA: dataYA struct with the same format as the input but with bad muscles marked as nan
    %   - dataOA: dataOA struct with the same format as the input but with bad muscles marked as nan
    %   - muscleToRemove: a  table with the list of muscles removed with 4
    %       columns: subID( e.g., AUC01V01), bad muscle names, strides, and
    %       trials. If strides or trials are all, means all strides are marked
    %       nan
    %   - rmStats: report of muscle removal stats (number and % per muscle
    %       per group)
    %
    % [INPUTARGS]
    %   - dataYA: struct of YA data, containing fields Pre, Practice, Post,
    %       each field is a groupAdaptationData object
    %   - dataOA: struct of OA data, containing fields Pre, Practice, Post,
    %       each field is a groupAdaptationData object
    %   - groupNameFormatted: ell array of group names in a more readable
    %       manner. See output from NIRS_Automaticity\+emgAnalysis\loadGroupData.m
    %   - visitNameFormatted: cell array ofr visit names (e.g., pre,
    %       practice, post). See output from NIRS_Automaticity\+emgAnalysis\loadGroupData.m
    %   - rmBadMuscleMethod: Enum of class emgAnalysis.obsolete_rmBadMscMtd. 3 options, 
    %           the last 2 correspond to columns in the bad
	%           muscle excel sheet:aggressive = "RemoveAnyWithSuspecion_ShouldConsiderExcludingByLeg_decisionMad"]
    %           or conservative "Conservative_ShouldConsiderExcludingByLeg_decisionMadeBySLOn3_9"], ["badMuscles"]);
    %   - rmquartileOutlierMtd: Enum of class emgAnalysis.rmQuartOutlierMtd
    %       with 3 options: y, maybe, and none, which will remove muscles
    %       marked in the excel sheet AnnotatedBySL03122026-RmMore-outlierMsByQuantile as yes, yes and maybe, or no removal, respectively.
    %   - justifiedOnly: boolean whether or not remove the bad muscle in
    %       strides that are marked as justified by datasheet( true to remove
    %       the one that has datasheet justification only, false to remove all
    %       in the excel)
    %   - dataPath: cell array of datapath to load the adapt data from, of
    %       size 2x3x21 for studies x visits x subjects, used to locate
    %       where is the adaptData with muscles to remove
    %    
    % See also \NIRS_Automaticity\+emgAnalysis\getBadMusclesManual.m
    % See examples in: \NIRS_Automaticity\+emgAnalysis\Step1_checkNormQuality.m
    % and \NIRS_Automaticity\+emgAnalysis\Step2_normAnalysis.m 
    %
    % $Author: Shuqi Liu $	$Date: 2026/04/07 17:14:01 $	$Revision: 0.1 $
    % Copyright: Sensorimotor Learning Laboratory 2026
   
    [muscleToRemove]=emgAnalysis.getBadMusclesManual(rmBadMuscleMethod, rmquartileOutlierMtd, justifiedOnly);
    
    tic
    % for each row remove the data
    for i = 1:height(muscleToRemove)
        subj = muscleToRemove.subIDs{i};
        badms = muscleToRemove.badMuscles{i};
        stride = muscleToRemove.Strides{i};
        trial = muscleToRemove.Trials{i};
        [x,y,~] = ind2sub(size(dataPath),find(contains(dataPath,subj)));
        %the z here is incorrect because AUC05V01 is missing
        subIdx = ismember(eval(['data' groupNameFormatted{x} '.' visitNameFormatted{y} '.ID']),subj);
        colLabels = eval(['data' groupNameFormatted{x} '.' visitNameFormatted{y} '.adaptData{subIdx}.data.labels']);
        %find all columns that contains the bad muscle names, then set the
        %corresponding data to nan.
        badmsCols = contains(colLabels,badms);
        fprintf('\nRemoving bad muscles in %s %s',subj,badms);
        %check if strides is provided, if so remove specific strides
        
        if contains(stride,'all') || contains(trial,'all') %remove all strides
            eval(['data' groupNameFormatted{x} '.' visitNameFormatted{y} '.adaptData{subIdx}.data.Data(:,badmsCols) = nan;']);
        else
            if ~isempty(stride)
               stride = eval(stride);
               %set specific strides to nan only
               eval(['data' groupNameFormatted{x} '.' visitNameFormatted{y} '.adaptData{subIdx}.data.Data(stride,badmsCols) = nan;']);
            end
            if ~isempty(trial)
                trial = eval(trial);
                trialCol = contains(colLabels,'trial');
                %set specific trials to nan only
                eval(['data' groupNameFormatted{x} '.' visitNameFormatted{y} '.adaptData{subIdx}.data.Data(ismember(data' ...
                    groupNameFormatted{x} '.' visitNameFormatted{y} '.adaptData{subIdx}.data.Data(:,trialCol),' ...
                    'trial),badmsCols) = nan;']);
            end
        end
    end
    toc

    %% After removal, needs to trigger recalculation of the norms for parameters that involve multiple muscles 
    %e.g., bothLegs, or slow or fast or asym, the easiest way is to call
    %the append parameters again on each adaptData that had removal.
    subsWtMsRemoved = unique(muscleToRemove.subIDs);
    for i = 1:numel(subsWtMsRemoved)
        subj = subsWtMsRemoved{i};
        fprintf('%d/ %d, Regenerating norm parameters for %s\n',i,numel(subsWtMsRemoved),subj);
        [x,y,~] = ind2sub(size(dataPath),find(contains(dataPath,subj)));
        %the z here is incorrect because AUC05V01 is missing
        subIdx = ismember(eval(['data' groupNameFormatted{x} '.' visitNameFormatted{y} '.ID']),subj);
        adaptData = eval(['data' groupNameFormatted{x} '.' visitNameFormatted{y} '.adaptData{subIdx}']);
        adaptData = appendEMGNormParameters(adaptData, adaptData.data.DataInfo.UserData.muscleLabels,...
            adaptData.data.DataInfo.UserData.normalizationRefCond, adaptData.data.DataInfo.UserData.biasRemovalCond);
        eval(['data' groupNameFormatted{x} '.' visitNameFormatted{y} '.adaptData{subIdx} = adaptData;']);
    end
    toc

    %% Report how much data is excluded, per muscle, total, %, and per group
    %TODO: for now focus on pre/post only, need to eventually give stats
    %for all sessions.
    cmMuscles = emgAnalysis.emgConsts.commonMuscles;
    rmStats = nan(numel(cmMuscles)+2,21);
    yaTotal = numel(dataYA.Pre.ID) + numel(dataYA.Post.ID);
    oaTotal = numel(dataOA.Pre.ID) + numel(dataOA.Post.ID);
    totalSub = yaTotal + oaTotal;
    for i = 1:numel(cmMuscles)
        yaAny = sum(ismember(muscleToRemove.badMuscles,cmMuscles{i}) & ...
            startsWith(muscleToRemove.subIDs,emgAnalysis.emgConsts.studyIDYA));
        yaFull = sum(ismember(muscleToRemove.badMuscles,cmMuscles{i}) & ...
            startsWith(muscleToRemove.subIDs,emgAnalysis.emgConsts.studyIDYA) & ...
            (ismember(muscleToRemove.Strides,'all') | ismember(muscleToRemove.Trials,'all')));
        yaPartial = yaAny - yaFull;
        oaAny = sum(ismember(muscleToRemove.badMuscles,cmMuscles{i}) & ...
            startsWith(muscleToRemove.subIDs,emgAnalysis.emgConsts.studyIDOA));
        oaFull = sum(ismember(muscleToRemove.badMuscles,cmMuscles{i}) & ...
            startsWith(muscleToRemove.subIDs,emgAnalysis.emgConsts.studyIDOA) & ...
            (ismember(muscleToRemove.Strides,'all') | ismember(muscleToRemove.Trials,'all')));
        oaPartial = oaAny - oaFull;
        rmStats(i,:) = [totalSub,yaAny+oaAny,(yaAny+oaAny)/totalSub, ...
            yaPartial+oaPartial, (yaPartial+oaPartial)/totalSub, yaFull + oaFull,(yaFull + oaFull)/totalSub,...
            yaTotal, yaAny, (yaAny)/yaTotal, ...
            yaPartial, (yaPartial)/yaTotal, yaFull,(yaFull)/yaTotal,...
            oaTotal, oaAny, (oaAny)/oaTotal, ...
            oaPartial, (oaPartial)/oaTotal, oaFull,(oaFull)/oaTotal];
    end
    %get sum and mean
    rmStats(i+1:i+2,:) = [sum(rmStats,'omitnan'); mean(rmStats,'omitnan')];
    %recompute % for sum and mean bc the ratio cannot be simply added
    rmStats(i+1:i+2,[3,5,7]) = rmStats(i+1:i+2,[2,4,6]) ./ rmStats(i+1:i+2,1);
    rmStats(i+1:i+2,[10,12,14]) = rmStats(i+1:i+2,[9,11,13]) ./ rmStats(i+1:i+2,8);
    rmStats(i+1:i+2,[17,19,21]) = rmStats(i+1:i+2,[16,18,20]) ./ rmStats(i+1:i+2,15);
    % ,10,12,14,17,19,21
    rmStats = array2table(rmStats,'RowNames',[cmMuscles,'Sum','Mean'],...
        'VariableNames',{'TotalSub','TotalRmdAny','PropRmvAny','TotalRmdPartial','PropRmvPartial','TotalRmdFull','PropRmvFull',...
        'YASub','YARmdAny','YAPropRmvAny','YARmdPartial','YAPropRmvPartial','YARmdFull','YAPropRmvFull',...
        'OASub','OARmdAny','OAPropRmvAny','OARmdPartial','OAPropRmvPartial','OARmdFull','OAPropRmvFull'});
    rmStats = [sortrows(rmStats(1:end-2,:),'PropRmvAny','desc'); rmStats(end-1:end,:)] %display a sorted table

end