function [n_subjects,visitName,resDir,yaData,oaData, data, data_asym] = Step2_1_loadEMGDataForReg(localData,getGroup,getIndiv)
    % Load EMG data that is extracted and saved from the previous step: emgAnalysis.Step1_getData_plotCheckerBoard 
    % 
    % [OUTPUTARGS] 
    %   - n_subjects: integer, hard coded n_subjects per group
    %   - visitName: cell array, hard coded visit names in nice format (pre
    %       post, instead of v01, v03)
    %   - resDir: string of where to save the figures later. (a directory)
    %   - yaData: struct of the yaData that was generated from step1, will
    %       include data by leg, asym data, aif etc.
    %   - oaData: struct of the oaData that was generated from step1
    %   - data: a table with all the data, this is the full table with al
    %       muscles per leg
    %   - data_asym: a table with the asymmetry data, this will include 14
    %   or 10 muscles per person per session that represent difference between legs.
    % 
    % [InputArgs]: 
    %   - localData: boolean, whether or not to laod data locally from the
    %           server
    %   - getGroup: boolean, whether or not to load group data.
    %   - getIndiv: boolean, whether or not to use load indiv data. both
    %       group and indiv can be true which will try to look for a file
    %       called Group1_indiv1 if it exists when we extracted the data. For
    %       now most likely we will use indiv = true, group = false.
    %
    % See also: emgAnalysis.Step3_loadAndCheckData.m,
    % emgAnalysis.Step1_getData_plotCheckerBoard.m
    %
    % $Author: Shuqi Liu $	$Date: 2026/03/11 11:01:20 $    
    n_subjects = 21;

    visitName = {'Pre','Practice','Post'};
    normMethod = ['NormBy' char(emgAnalysis.emgNormMethod.OGBase)]; %default bc TMBase had too much flat.

    if localData
        groupAllSessionResDir = ['/Users/mac/Library/CloudStorage/OneDrive-UniversityofPittsburgh/SML/Projects/fNIR_Project/DataLocal/EMG/AUCGroup21Sub/' normMethod];
    else
        [~, ~,resDir, ~] = setupDataPath('AUC', 'V01', '', 'EMG');        
        groupAllSessionResDir = split(resDir,'AUC');
        groupAllSessionResDir = [groupAllSessionResDir{1} 'AUC' 'GroupResults' filesep 'Group' num2str(n_subjects) 'Sub' filesep 'EMG' filesep normMethod filesep 'AllSessions' filesep];   
    end
    %get the group data only without individual data
    yaData = load([groupAllSessionResDir filesep 'DataForReg_Group' num2str(getGroup) '_Ind' num2str(getIndiv) '-Latest']);

    if localData
        groupAllSessionResDir = ['/Users/mac/Library/CloudStorage/OneDrive-UniversityofPittsburgh/SML/Projects/fNIR_Project/DataLocal/EMG/AUFGroup21Sub/' normMethod];
    else
        [~, ~,resDir, ~] = setupDataPath('AUF', 'V01', '', 'EMG');        
        groupAllSessionResDir = split(resDir,'AUF');
        groupAllSessionResDir = [groupAllSessionResDir{1} 'AUF' 'GroupResults' filesep 'Group' num2str(n_subjects) 'Sub' filesep 'EMG' filesep normMethod filesep 'AllSessions' filesep];   
    end
    %get the group data only without individual data
    oaData = load([groupAllSessionResDir filesep 'DataForReg_Group' num2str(getGroup) '_Ind' num2str(getIndiv) '-Latest']);

    if localData
        resDir = '/Users/mac/Library/CloudStorage/OneDrive-UniversityofPittsburgh/SML/Projects/fNIR_Project/DataLocal/EMG/ResultsLocal';
    else
        [~, ~,resDir, ~] = setupDataPath('AUC', 'V01', '', '');   
        resDir = split(resDir,'Data');
        resDir = [resDir{1} filesep 'OAvsYAResults' filesep 'Group_21YA_21OA' filesep 'EMG' filesep 'PrimaryAnalysis_EMGV3_byMuscle_' normMethod filesep 'Group' num2str(getGroup) '_Ind' num2str(getIndiv) filesep];
    end

    
    data = [oaData.allData;yaData.allData];
    data_asym = [oaData.allData_asym;yaData.allData_asym];
    
    %Set up the big data table with group name and visit name formatted for easier display later
    for i = 1:2
        if i == 1
            curdata = data;
        else
            curdata = data_asym;
        end
        if isempty(curdata)
            continue %skip if there is no data, could happen if data_asym was not generated.
        end
        groupID = repmat({'OA'},size(curdata,1),1);
        groupID(contains(curdata{:,'SubID'},'AUC')) = {'YA'};
        curdata.group  = groupID;
        clear groupID
        %create a new nice display name column visit as pre,prac,post
        curdata.visitFormatted = visitName(curdata.VisitIdx)';
        curdata = movevars(curdata, 'group', 'Before', 'SubID');
        curdata = movevars(curdata, 'visitFormatted', 'Before', 'VisitName');

        % create a new column for muscle label without 01-12 for per muscle diagnosis later.
        curdata.muscleNameOnly = cellfun(@(S) S(1:end-2), curdata.muscleLabels, 'UniformOutput', false);
        curdata = movevars(curdata, 'muscleNameOnly', 'After', 'muscleLabels');
        
        curdata.intervalNum = cell2mat(cellfun(@(S) str2double(S(end-1:end)), data.muscleLabels, 'UniformOutput', false));
        curdata = movevars(curdata, 'intervalNum', 'After', 'muscleNameOnly');
        
        if i == 1
            data = curdata;
        else
            data_asym = curdata;
        end
    end
end
