% Step2_1_MakeGroupData
% This script make the groupAdaptationData objects from the individual
% param files per session. Make a lightweighted objects that don't contain
% the datlog files and only necessary parameters we will use later to
% decrease the storage and i/o time.
%  
% [Prerequisite]: 
%   each individual participant and sessions' data are processed with the
%   params per session per age group copied under /Volumes/Research/Shuqi/NirsAutomaticityStudy/Data//ParamsForGroupPlot/V02/
%   If the param file exists, but not copied yet, can uncomment the 1st
%   section of the code to do the data copying.
% 
% [Output]:
%   the groupAdapation objects per session per age group should be created 
%   and stored in the folder per session and per age group (e.g., '/Volumes/Research/Shuqi/NirsAutomaticityStudy/Data//ParamsForGroupPlot/V02/GroupV02_Reduced_kinOnly.mat). 
%
% $Author: Shuqi Liu $	$Date: 2026/04/08 15:47:00 $	$Revision: 0.1 $
% Copyright: Sensorimotor Learning Laboratory 2026

%[Lab-internal] This upstream step reads per-participant files that exist only on
%the lab server; readers start from the group files it produces (see README.md).
if ~strcmp(emgAnalysis.io.getPaths().layout, 'legacy')
    error('This upstream step needs the lab server (layout "legacy" in config/paths.json).');
end

%% copy params to the group folder (only need to do it once)
% studyID ='AUC';
% if strcmpi(studyID,'AUF')
%     studyFolder = 'NirsAutomaticityStudy';
% elseif strcmpi(studyID,'AUC')
%     studyFolder = 'YANirsAutomaticityStudy';
% end
% 
% subjects = [19:22];
% visits = 'V01'
% for s = subjects
%     eval(['copyfile X:\Shuqi\' studyFolder '\Data\AUC' sprintf('%02d',s) '\' visits '\AUC' sprintf('%02d',s) visits 'params.mat X:\Shuqi\' studyFolder '\Data\ParamsForGroupPlot\' visits])
% end
% fprintf('Done Copying.\n')

%% Make group data
close all; clear all; clc
normMtd = emgAnalysis.emgNormMethod.TMFast; %DEFAULT
studies = {'AUC','AUF'};
for studyIdx = 1:numel(studies)
    studyID = studies{studyIdx};
    if strcmpi(studyID,'AUF')
        visitNums = {'V02','V03','V04'};
    else
        visitNums = {'V01','V02','V03'};
    end
    for visitNum = visitNums
        visitNum = visitNum{1};
        currDir = pwd;
        if strcmpi(studyID,'AUF')
            subjectIDNums= [1:7 9:13 15:17 19:23 25];
            [datapath, ~, ~, ~, ~] = setupDataPath(['AUFParamsForGroupPlot'], visitNum, '', ''); 
            datapath = strrep(datapath,'AUFParamsForGroupPlot','ParamsForGroupPlot');
            muscleLabels={'TA', 'PER', 'SOL', 'LG', 'MG', 'BF', 'SEMB', 'SEMT', 'VM', 'VL', 'RF', 'TFL', 'GLU', 'HIP'};
        elseif strcmpi(studyID,'AUC')
            if strcmpi(visitNum,'V01')
                subjectIDNums= [1:4 6:17 19:22]; %no AUC05V01 for EMG data
            else
                subjectIDNums= [1:17 19:22];
            end
            [datapath, ~, ~, ~, ~] = setupDataPath(['AUCParamsForGroupPlot'], visitNum, '', '');
            datapath = strrep(datapath,'AUCParamsForGroupPlot','ParamsForGroupPlot');
            muscleLabels={'TA', 'PER', 'SOL', 'LG', 'MG', 'BF', 'SEMT', 'VM', 'VL', 'GLU'};
        else
            error('Invalid studyID ID')
        end
        if normMtd == emgAnalysis.emgNormMethod.OGBase
            datapath = [datapath filesep 'normWtOG' filesep];
        else
            datapath = [datapath filesep];
        end
        cd(datapath);

        paramsList = {};
        for i = subjectIDNums
            paramsList{end+1} = sprintf('%s%02d%sparams',studyID,i,visitNum);
        end

        %% The file is too big, try to save a more light-weighted version with only parameters that we care about and with no datalog.
        %first load the last file in the params list as an example to get the parameter names that we care
        %about in this group
        adaptData = load([datapath filesep sprintf('%s%02d%s',studyID,i,visitNum) 'params.mat']);
        adaptData = adaptData.adaptData;
        %keep the first 6 (good/bad strides, trial info, etc.)
        paramsToKeep = adaptData.data.labels([1:6,end]); %last one is a fake param, keep it in case it's useful. Get rid of all ankle, force, and some medEMG parameters
        %Append the needed kinematic parameters to the list to keep.
        paramsToKeep = [paramsToKeep', {'velocityContributionNorm2',...
            'spatialContributionNorm2','stepTimeContributionNorm2','netContributionNorm2',...
            'Xasym','alphaAsym','singleStanceSpeedFast','singleStanceSpeedSlow'}]; %fixed missing comma (alphaAsym and singleStanceSpeedFast were concatenated into one name); neither is used by the EMG analysis

        %now also append the EMG parameters
        %build the label prefix for the EMG parameters.
        rawDataLabelPrefix = adaptData.data.labels(startsWith(adaptData.data.labels,strcat('f',muscleLabels,'_s')) | ...
            startsWith(adaptData.data.labels,strcat('s',muscleLabels,'_s')));
        rawDataLabelPrefix = unique(cellfun(@(x) x(1:end-2), rawDataLabelPrefix,'UniformOutput',false));
        %at this point, the raw data is in format sTA_s 1, the normalized data
        %is in NormsTA_s 1. A total of length(rawDataLabelPrefix) x 12 new labels will be created. 
        normalizedDataLabelPrefix = strcat('Norm',rawDataLabelPrefix);
        paramsToKeep = [paramsToKeep'; adaptData.data.labels(contains(adaptData.data.labels, [rawDataLabelPrefix; normalizedDataLabelPrefix;'L2norm']))];
        
        %% Create group param and save it
        tic
        fprintf('Making params file %s\n', paramsList{1})

        %the reduce will keep only this.Data(strides, idx), this.labels(idx), ...
        % this.hiddenTime(strides), this.description(idx), this.trialTypes
        gpData = adaptationData.createGroupAdaptData(paramsList, paramsToKeep);
        %also remove datlog, this helps a lot with storage (300MB TO 3Mb)
        %The adaptData array and subjectData array are exactly the same... but they
        %might just be mirrors (automatically updating subjectData when editing
        %adaptData), might be ok with storage? 
        for i = 1:numel(gpData.adaptData)
            gpData.adaptData{i}.metaData.datlog = {};
        end
        toc
        
        %I want the DataInfo back.
        for i = 1:numel(paramsList)
            adaptData= load(paramsList{i});
            adaptData = adaptData.adaptData;
            %let's be extra  cautious to make sure it's the same person
            if strcmpi(adaptData.subData.ID,gpData.adaptData{i}.subData.ID)
                gpData.adaptData{i}.data.DataInfo.UserData = adaptData.data.DataInfo.UserData;
            else
                error('SubID didnot match, check your data, for index = %d, %s', i, paramsList{i})
            end
        end
        toc
        
        group = struct();
        if (strcmpi(studyID,'AUF') && strcmp('V02',visitNum)) || (strcmpi(studyID,'AUC') && strcmp('V01',visitNum))
            group.Pre =gpData;
        elseif (strcmpi(studyID,'AUF') && strcmp('V04',visitNum)) || (strcmpi(studyID,'AUC') && strcmp('V03',visitNum))
            group.Post = gpData;
        elseif (strcmpi(studyID,'AUF') && strcmp('V03',visitNum)) || (strcmpi(studyID,'AUC') && strcmp('V02',visitNum))
            group.Training = gpData;
        end
        toc

        save(['Group' visitNum '_Reduced_emg_kin_noDatlog.mat'],'group') %try to save without -v7.3, compressing and decompressing takes time to read and write.

        cd(currDir)

        fprintf('Done Making Grp Obj for %s%s',studyID,visitNum)
        toc
    end
end