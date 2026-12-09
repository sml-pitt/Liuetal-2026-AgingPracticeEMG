function [muscleToRemove]=getBadMusclesManual(rmBadMuscleMethod, rmquartileOutlierMtd, justifiedOnly)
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
    %   - muscleToRemove: a  table with the list of muscles removed with 4
    %       columns: subID( e.g., AUC01V01), bad muscle names, strides, and
    %       trials. If strides or trials are all, means all strides are marked
    %       nan
    %
    % [INPUTARGS]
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
    %  
    % See also: \NIRS_Automaticity\+emgAnalysis\removeBadMusclesFromGroupDataManual.m
    % See examples in: \NIRS_Automaticity\+emgAnalysis\Step1_checkNormQuality.m
    % and \NIRS_Automaticity\+emgAnalysis\Step2_normAnalysis.m 
    %
    % $Author: Shuqi Liu $	$Date: 2026/04/07 17:14:01 $	$Revision: 0.1 $
    % Copyright: Sensorimotor Learning Laboratory 2026

    badmFDir = setupDataPath('AUC','','','');
    badmFDir = split(badmFDir,'AUC');
    badmFDir = badmFDir{1};
    
    %1. first remove the individual strides or trials that we identified from
    %plotting the norms and examine unusual values
    muscleToRemove = readtable([badmFDir filesep 'BadMusclesInSomeStridesOnly_AUCAUF.xlsx']); 
    fprintf('\n\n-------- Removing bad muscles in certain trials or strides only that were examined manually after looking at the norms (file path: %s ------- ',...
        [badmFDir filesep 'BadMusclesInSomeStridesOnly_AUCAUF.xlsx'])
    muscleToRemove = renamevars(muscleToRemove,{'SubjectID_e_g__AUC01V01_','MuscleLabel_e_g__FSEMT_',...
        'StrideNumber_integer_OrIntegerArraysCommaSeparated_IfTrialNumbe',...
        'TrialNumber_integer_OrIntegerArraysCommaSeparated_IfTrialNumber',...
        'IssueInNormOrRaw_raw_IdentifiedIssueByInspectingRawData_Norm_Id',...
        'JustifiedInDatasheet_y_NotedSomethingIsUpWithTheSensorInDatashe'},...
        {'subIDs','badMuscles','Strides','Trials','NormOrRaw','Justified'});
    %potentially filter out the ones that are not justified by the datasheet
    if justifiedOnly
        muscleToRemove = muscleToRemove(cellfun(@(x) isequal(x,'y'), muscleToRemove.Justified),:);
    end
    muscleToRemove = removevars(muscleToRemove, 5:9);
    
    %hornos this entry first, then look at bad muscles from visual inspection,
    %these will have the whole sessions's data removed, only add them if the
    %muscle and subject combination is not in the table yet.
    %2. next remove bad muscles from visual inspection
    if rmBadMuscleMethod == emgAnalysis.obsolete_rmBadMscMtd.none
        warning('No bad muscle was removed.')
    else
        badmusclesFullFile = readtable([badmFDir filesep 'AUCAUFMAUEMGQualityOverview.xlsx']); 
        fprintf('\n\n-------- Removing bad muscles identified manually recorded in excel (file path: %s ------- ',...
            [badmFDir filesep 'AUCAUFMAUEMGQualityOverview.xlsx'])
        if rmBadMuscleMethod == emgAnalysis.obsolete_rmBadMscMtd.aggressive
            badmuscles = badmusclesFullFile(~cellfun(@isempty, badmusclesFullFile.RemoveAnyWithSuspecion_MusclesWeShouldConsiderExcludingIfRunnin),:);
            badmuscles = renamevars(badmuscles, ["RemoveAnyWithSuspecion_MusclesWeShouldConsiderExcludingIfRunnin"], ["badMuscles"]);
        elseif rmBadMuscleMethod == emgAnalysis.obsolete_rmBadMscMtd.conservative
            badmuscles = badmusclesFullFile(~cellfun(@isempty, badmusclesFullFile.Conservative_ShouldConsiderExcludingIfRunningAnalysisByLeg_deci),:);
            badmuscles = renamevars(badmuscles, ["Conservative_ShouldConsiderExcludingIfRunningAnalysisByLeg_deci"], ["badMuscles"]);
        end
        badmuscles = renamevars(badmuscles, ["SubjectID_e_g__AUC01V01_AUCHas3SessionsV01_V02_V03_AndAUFHasV02"], ["subIDs"]);
        badmusclesOrig = badmuscles;
        badmuscles = badmuscles(:,{'subIDs','badMuscles'});
        %separate the comma separated list into different rows.
        newdata = cell(1,2);
        counter = 1;
        for i = 1:height(badmuscles)
            subj = badmuscles.subIDs{i};
            badms = badmuscles.badMuscles{i};
            %clean up the name to be a proper string array with no extra space
            badms = split(strip(badms),',');
            badms(cellfun(@isempty, badms)) = []; %remove empty
            badms = strip(badms);
            for j = 2:numel(badms)
                newdata(counter,:) = {subj,badms{j}};
                counter = counter+1;
            end
            badmuscles{i,'badMuscles'} = badms(1);
        end
        badmuscles = [badmuscles;newdata];
    
        %for rows that already contained in the list to remove, append the
        %strides and trials
        repeat = find(ismember(muscleToRemove.subIDs,badmuscles.subIDs) & ismember(muscleToRemove.badMuscles,badmuscles.badMuscles));
        for i = repeat %for the repeat append all there.
            muscleToRemove{i,'Strides'}= strcat(muscleToRemove{i,'Strides'},',all');
            muscleToRemove{i,'Trials'}= strcat(muscleToRemove{i,'Trials'},',all');
        end
        %remove the duplicates
        badmuscles(ismember(badmuscles.subIDs, muscleToRemove.subIDs) & ismember(badmuscles.badMuscles, muscleToRemove.badMuscles),:) = [];
        % use all to represent remove all strides and all trials
        muscleToRemove=[muscleToRemove;...
            [badmuscles.subIDs,badmuscles.badMuscles,repmat({'all'},height(badmuscles),2)]];
    end
    
    %3. next remove the outlier identified from 2D space
    outlierFile = readtable([badmFDir filesep 'AnnotatedBySL03122026-RmMore-outlierMsByQuantile.xlsx']); 
    fprintf('\n\n-------- Removing bad muscles from quartile outliers, that was verified manually in excel (file path: %s ------- ',...
        [badmFDir filesep 'Annotated-RmMore-outlierMsByQuantile.xlsx'])
    if rmquartileOutlierMtd == emgAnalysis.rmQuartOutlierMtd.y
        badmuscles = outlierFile(cellfun(@(x) isequal(x,char(rmquartileOutlierMtd)), ...
            outlierFile.traceCheckResult_n_NotOutlier_Y_CouldBeOutlier_N_a_NoTraceAvail),:);
        badmuscles = renamevars(badmuscles, 'traceCheckResult_n_NotOutlier_Y_CouldBeOutlier_N_a_NoTraceAvail','badMusclesWiths');
    elseif rmquartileOutlierMtd == emgAnalysis.rmQuartOutlierMtd.maybe %remove both y and maybe
        badmuscles = outlierFile(cellfun(@(x) ismember(x,{'y','maybe'}), ...
            outlierFile.traceCheckResult_n_NotOutlier_Y_CouldBeOutlier_N_a_NoTraceAvail),:);
        badmuscles = renamevars(badmuscles, 'traceCheckResult_n_NotOutlier_Y_CouldBeOutlier_N_a_NoTraceAvail','badMusclesWiths');
    end
    if ~isempty(badmuscles)
        badmuscles = renamevars(badmuscles,'SubID','SubIDNoVisits');
        badmuscles.subIDs = strcat(badmuscles.SubIDNoVisits,badmuscles.VisitName);
        badmuscles.badMuscles = cellfun(@(s) s(1:end-1), badmuscles.muscleNameOnly, 'UniformOutput', false);
        repeat = find(ismember(muscleToRemove.subIDs,badmuscles.subIDs) & ismember(muscleToRemove.badMuscles,badmuscles.badMuscles));
        for i = repeat %for the repeat append all there.
            muscleToRemove{i,'Strides'}= strcat(muscleToRemove{i,'Strides'},',all');
            muscleToRemove{i,'Trials'}= strcat(muscleToRemove{i,'Trials'},',all');
        end
        %remove rows that already contained in the list to remove
        badmuscles(ismember(badmuscles.subIDs, muscleToRemove.subIDs) & ismember(badmuscles.badMuscles, muscleToRemove.badMuscles),:) = [];
        % use all to represent remove all strides and all trials
        muscleToRemove=[muscleToRemove;...
                [badmuscles.subIDs,badmuscles.badMuscles,repmat({'all'},height(badmuscles),2)]];
    end
    muscleToRemove = sortrows(muscleToRemove,"subIDs","ascend");
end