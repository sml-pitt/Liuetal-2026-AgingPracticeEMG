%[Lab-internal] This upstream step reads per-participant files that exist only on
%the lab server; readers start from the group files it produces (see README.md).
if ~strcmp(emgAnalysis.io.getPaths().layout, 'legacy')
    error('This upstream step needs the lab server (layout "legacy" in config/paths.json).');
end
%% For all my existing params in ParamsForGroupPlot add a suffix nonorm, only need to run this once.
close all; clc; clear all
renameFile = false; %leave it at false, i already renamed, this is rename the params files with no norm into ParamsForGroupPlot/V01/WtoNorm/AUC01V01params_wtoNorm.mat
normMtd = emgAnalysis.emgNormMethod.TMFast; %DEFAULT

if renameFile
    studyID = 'AUF';
    [OAIds, YAIds] = utils.setupSubIDs();
    if strcmpi(studyID,'AUF')
        subjectIDNoVisit = OAIds; %try with 2 people
        visitNum = {'V02','V03','V04'};
    else
        subjectIDNoVisit = YAIds;
        visitNum = {'V01','V02','V03'};
    end
    
    for vIdx = 1:numel(visitNum)
        [allParamsPath, ~,~, ~] = setupDataPath(subjectIDNoVisit{1}, visitNum{vIdx}, '', 'EMG');
        allParamsPath = split(allParamsPath,studyID);
        allParamsPath = [allParamsPath{1} 'ParamsForGroupPlot' filesep visitNum{vIdx} filesep];
        fprintf('Renaming visit:%s\n',visitNum{vIdx});
        for i = 1:numel(subjectIDNoVisit)
            %if want to rename the original local's param files we can do:
            [datapath ~,~, subjectID, ~] = setupDataPath(subjectIDNoVisit{i}, visitNum{vIdx}, '', '');
            % movefile([datapath filesep subjectID 'params.mat'],[datapath filesep subjectID 'params_wtoNorm.mat']);
            %for now only rename the ones in the ParamsForGroup folder
            movefile([allParamsPath 'WtoNorm' filesep subjectID 'params.mat'],[allParamsPath 'WtoNorm' filesep subjectID 'params_wtoNorm.mat'])
        end
    end
end
%% Get file path
close all; clear all; clc
[OAIds, YAIds] = utils.setupSubIDs();
for studyIDs = {'AUC','AUF'}
    studyID = studyIDs{1};
    if strcmpi(studyID,'AUF')
        subjectIDNoVisit = OAIds; %try with 2 people
        visitNum = {'V02','V03','V04'};
    else
        subjectIDNoVisit = YAIds;
        visitNum = {'V01','V02','V03'};
    end
    
    if strcmpi(studyID ,'AUF')
        muscleLabels={'TA', 'PER', 'SOL', 'LG', 'MG', 'BF', 'SEMB', 'SEMT', 'VM', 'VL', 'RF', 'TFL', 'GLU', 'HIP'};
    else %fewer muscles for AUC
        muscleLabels={'TA', 'PER', 'SOL', 'LG', 'MG', 'BF', 'SEMT', 'VM', 'VL', 'GLU'};
    end

    for vIdx = 1:numel(visitNum)
        [allParamsPath, ~,~, ~] = setupDataPath(subjectIDNoVisit{1}, visitNum{vIdx}, '', 'EMG');
        allParamsPath = split(allParamsPath,studyID);
        allParamsPath = [allParamsPath{1} 'ParamsForGroupPlot' filesep visitNum{vIdx} filesep];
        if ~isfolder([allParamsPath 'normWtOG' filesep])
            mkdir([allParamsPath 'normWtOG' filesep]);
        end
        for i = 1:numel(subjectIDNoVisit)
            [datapath, ~,~, subjectID, ~] = setupDataPath(subjectIDNoVisit{i}, visitNum{vIdx}, '', '');
            if strcmpi(subjectID,'AUC05V01') %no EMG skip
                continue;
            end
            fprintf('Adding norms for %s .........\n',subjectID);
            adaptData = load([allParamsPath 'WtoNorm' filesep subjectID 'params_wtoNorm.mat']);
            adaptData = adaptData.adaptData;
            adaptData = appendEMGNormParameters(adaptData, muscleLabels, char(normMtd)); %use default bias removal.
            %TODO: save it, deicde what to norm and removebias
            if normMtd == emgAnalysis.emgNormMethod.TMFast %TMFast save directly to the res folder
                save([allParamsPath filesep subjectID 'params.mat'], 'adaptData', '-v7.3')
            elseif normMtd == emgAnalysis.emgNormMethod.OGBase
                save([allParamsPath 'normWtOG' filesep subjectID 'params.mat'], 'adaptData', '-v7.3')
            end
        end
        fprintf('Done: %s %s\n',studyID,visitNum{vIdx});
    end
end   

