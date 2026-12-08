function [OAIds, YAIds,studies,groupNameFormatted,visitNameFormatted,groupResDirByVist,...
    resDir,dataPath, dataOA, dataYA]=loadGroupData(normMtd, ...
    loadBadMsRemovedData, badMsRemoveMethod, loadDataWithReg,...
    biasRmCond, rmvBadStrides)
    % Load the groupAdaptationData object for EMG norm and cosine analysis.
    % Will load data for pre,practice,post in 2 struct for dataOA and data
    % YA. This is slow, could take about 6-10 mins.
    %TODO: optimize by saving a struct with lighter weight parameters
    %(e.g., no datalog and key EMG parameters only)
    %
    % [OUTPUTARGS]
    %   - OAIds, YAIds: cell array of older and younger adults IDs that are
    %       valid participants to use.
    %   - studies: cell array of study names (constants defined in this
    %       function)
    %   - groupNameFormatted: cell array of group names in a more readable
    %       manner (e.g., YA vs OA instead of AUC vs AUF), constant defined in
    %       this function
    %   - visitNameFormatted: cell array ofr visit names (e.g., pre,
    %       practice, post), constant defined in this functioni
    %   - groupResDirByVist: cell array of directories to save the group
    %       results by visits, expect a cell array of size 2x3 for study x
    %       visit.
    %   - resDir: a string of the directory to save the results for all
    %       visits and all groups together. This is likely what we will use by
    %       default in the caller.
    %   - dataPath: cell array of datapath to load the adapt data from, of
    %       size 2x3x21 for studies x visits x subjects
    %   - dataOA: struct of OA data, containing fields Pre, Practice, Post,
    %       each field is a groupAdaptationData object
    %   - dataYA: struct of YA data, containing fields Pre, Practice, Post,
    %       each field is a groupAdaptationData object
    %
    % [INPUTARGS]
    %   - normMtd: normalization method to append in the dataPath or resultPath to load and save data
    %       should be an enum from class emgAnalysis.emgNormMethod.
    %       OPTIONAL, default empty (will not add any normByXX name in the
    %       load and save folders)
    %   - loadBadMsRemovedData: boolean, true to load bad muscle removed
    %       data, false to load raw full data available. OPTIONAL, Default false.
    %   - badMsRemoveMethod: load bad muscle removed data afte removing
    %       what type of outliers. Should be of type enum from class emgAnalysis.rmOutlierMtd
    %       OPTIONAL, default emgAnalysis.rmOutlierMtd.threeMAD (do not
    %       assume normality, 3SD is more associated with a normal
    %       distribution?)
    %   - loadDataWithReg: boolean, true to load data with with regression 
    %       betas added in params. They are created sequentially
    %       add loading will follow a priority latter: 
    %       if loadDataWithReg = true, will load with reg, cosine, and bad
    %           ms removed and ignore the other two inputs.
    %       else, will load depending on loadBadMsRemovedData
    %       OPTIONAL, Default false.  
    %   -biasRmCond: string representing the directory to create with
    %       rmBiasXX. Should take predefined values in emgAnalysis.emgConsts.rmBias
    %       OPTIONAL. default empty
    %
    % Examples:[studies,groupNameFormatted,visitNameFormatted,groupResDirByVist, resDir,dataPath, dataOA, dataYA]=emgAnalysis.loadGroupData();
    % See usage in \NIRS_Automaticity\+emgAnalysis\Step1_checkNormQuality.m
    % and \NIRS_Automaticity\+emgAnalysis\Step2_normAnalysis.m
    %
    % $Author: Shuqi Liu $	$Date: 2026/04/07 17:14:01 $	$Revision: 0.1 $
    % Copyright: Sensorimotor Learning Laboratory 2026

    if nargin < 1 || isempty(normMtd)
        nmMtdFolder = '';
        normMtd = ''; %make sure it returns empty later such that won't create results folder as normByXX
    else
        if normMtd == emgAnalysis.emgNormMethod.TMFast
            nmMtdFolder = '';
        else normMtd == emgAnalysis.emgNormMethod.OGBase
            nmMtdFolder = 'normWtOG';
        end
    end

    if nargin < 2 || isempty(loadBadMsRemovedData)
        loadBadMsRemovedData = false;
    end

    if nargin < 3 || isempty(badMsRemoveMethod)
        badMsRemoveMethod = emgAnalysis.rmOutlierMtd.threeMAD;
    end

    if nargin < 4 || isempty(loadDataWithReg)
        loadDataWithReg = false; %default false
    end
    
    if nargin < 5 || isempty(biasRmCond)
        biasRmCond = ''; %default empty, no biase removal
    end

    if strcmpi(biasRmCond, emgAnalysis.emgConsts.rmBiasNone) %if it's none, set to don't remove bias.
        biasRmCond = '';
    end

    if nargin < 6 || isempty(rmvBadStrides)
        rmvBadStrides = false; %do not remove, so when we say get stride 
        % 6-30 we area lways getting 6-30 instead of 6-30 good strides, this ensures consistent time window.
    end
    
    
    [OAIds, YAIds] = utils.setupSubIDs();
    studies = emgAnalysis.emgConsts.studies;
    groupNameFormatted = emgAnalysis.emgConsts.groupNameFormatted;
    visitNameFormatted = emgAnalysis.emgConsts.visitNameFormatted;
    dataPath = cell(numel(studies),3,numel(OAIds)); %sutyd x visit x subject
    groupResDirByVist = cell(numel(studies),3);
    % dataPath (per-subject params files) and groupResDirByVist (per-visit
    % group result folders) only exist on the lab server; they are used by
    % the exploratory Step3/Step4 only. In the portable layout they are
    % returned empty.
    isLegacy = strcmp(emgAnalysis.io.getPaths().layout, 'legacy');
    for studyIdx = 1:numel(studies)
        studyID = studies{studyIdx};
        if strcmpi(studyID,'AUF')
            subjectIDNoVisit = OAIds; %try with 2 people
            visitNum = {'V02','V03','V04'};
        else
            subjectIDNoVisit = YAIds;
            visitNum = {'V01','V02','V03'};
        end

        for vIdx = 1:numel(visitNum)
            if ~isLegacy, continue; end
            [allParamsPath, ~, resDir, ~] = setupDataPath(subjectIDNoVisit{1}, visitNum{vIdx}, '', 'EMG');
            allParamsPath = split(allParamsPath,studyID);
            allParamsPath = [allParamsPath{1} 'ParamsForGroupPlot' filesep visitNum{vIdx} filesep nmMtdFolder filesep];
            for i = 1:numel(subjectIDNoVisit)
                [~, ~,~, subjectID, ~] = setupDataPath(subjectIDNoVisit{i}, visitNum{vIdx}, '', '');
                if strcmpi(subjectID,'AUC05V01') %no EMG skip
                    dataPath{studyIdx, vIdx,i} = '';
                else
                    dataPath{studyIdx, vIdx,i} = [allParamsPath subjectID 'params.mat'];
                end
            end
            groupResDir = split(resDir,studyID);
            if ~isempty(normMtd)
                groupResDirByVist{studyIdx, vIdx} = [groupResDir{1} studyID 'GroupResults' filesep 'Group' num2str(numel(subjectIDNoVisit)) 'Sub' filesep ...
                    'EMG' filesep 'NormBy' char(normMtd) filesep 'EMGVisit' visitNum{vIdx}(2:end) filesep];
            else
                groupResDirByVist{studyIdx, vIdx} = [groupResDir{1} studyID 'GroupResults' filesep 'Group' num2str(numel(subjectIDNoVisit)) 'Sub' filesep ...
                    'EMG' filesep 'EMGVisit' visitNum{vIdx}(2:end) filesep];
            end
        end
    end   
    
    resDir = emgAnalysis.emgRegressionHelper.setupResDir(normMtd, biasRmCond);
    
    %% Step 1. Load data and create group adapt data object. 
    tic
    %prioritize laoding cosine, if false, try badms, if false try original
    if loadDataWithReg
        if ~isempty(biasRmCond)
            if rmvBadStrides
                %This was created by taking [resDir 'groupAdaptData_normedBy_' char(normMtd) '_RmdBadMsBy_' char(badMsRemoveMethod) '_BiasedAndUnbiased_' biasRmCond '_regbeta']
                %from createRegBetaAndPlotTimecourse, and then in command
                %line, call removebias on all adaptData, then save the data
                %structure so that we don't have to manually remove bad
                %strides again at every call. 
                load(emgAnalysis.io.resolveRead([resDir 'groupAdaptData_normedBy_' char(normMtd) '_RmdBadMsBy_' char(badMsRemoveMethod) '_BiasedAndUnbiased_' biasRmCond 'rmvBadStrides_regbeta']));
            else
                %this was created from createRegBetaAndPlotTimecourse so
                %that the 2 regressions were run: y ~react+context in biased data
                %then first do EMGy = EMGy - EMGbase (waveform - waveform), then
                %run the same regression on unbiased data. Saving parameters
                %to R2, coef_lowvif_x1react for biased, then R2_unbiasedByTMBase or
                %coef_lowvif_x1react_unbiasedByTMBase for unbiased data.
                %Note that the groupAdaptationData object saved still
                %contains the raw data just with addition unbiased fitting
                %parameters. So to get unbiased SLA, ||EMG|| or sLA_1 to
                %12, we will still call adaptData.removeBias first; to get
                %unbiased fitting parameters though, want to call on the
                %original data, adaptData.getParamInCond(R2_unbiased),
                %don't do adaptData.removeBias.getParamInCond(R2_unbiased)
                %which will remove a fixed value (TMBase fitted R2_unbiased) from
                %R2_unbiased again.
                load(emgAnalysis.io.resolveRead([resDir 'groupAdaptData_normedBy_' char(normMtd) '_RmdBadMsBy_' char(badMsRemoveMethod) '_BiasedAndUnbiased_' biasRmCond '_regbeta']));
            end
        else
            %This is currently not used, used to load
            %Research/Shuqi/YANirsAutomaticityStudy/OAvsYAResults/Group_21YA_21OA/EMG/EMGV4_norm_cos/NormByTMFast/history/6-30/anovaAndTimeCourse_biasedData_6-30/groupAdaptDataWithregbeta_normedBy_TMFast_RmdBadMsBy_threeSD.mat
            %which was created from createRegBetaAndPlotTimecourse.m at commit ffe1c05 (https://github.com/Shuqi-Liu/NIRS_Automaticity/commit/ffe1c057498f322e3bc2a03f3a1b042346ab3f6f)
            %Copied the old file over so that the code would run without
            %complain.
            %Later commits changed the file saving structure to: [curResDir 'groupAdaptData_normedBy_' char(normMtd) '_RmdBadMsBy_' char(badMsRemoveMethod) '_Biased' fileNameTag '_' genericDataName]
            %TODO/TOImprove: make a new file compactable with new file
            %saving format.
            load(emgAnalysis.io.resolveRead([resDir 'groupAdaptDataWithregbeta_normedBy_' char(normMtd) '_RmdBadMsBy_' char(badMsRemoveMethod)]));
        end
    elseif loadBadMsRemovedData 
        if ~isempty(biasRmCond)
            fprintf('\n'); %new line for warning
            warning('biasRmCond provided but not loading data with reg, will ignore that input and load norm data only.');
        end
        %This is data from Step5_1_createBadMsRemovedDataAndPlotNorms.m
        load(emgAnalysis.io.resolveRead([resDir 'groupAdaptData_RmdBadMs_' char(badMsRemoveMethod) '_basedOnNorm.mat']))
    else
        dataOA = struct(); dataYA = struct();
        for studyIdx = 1:numel(studies)
            studyID = studies{studyIdx};
            if strcmpi(studyID,'AUF')
                visitNum = {'V02','V03','V04'};
            else
                visitNum = {'V01','V02','V03'};
            end
            for vIdx = 1:numel(visitNum)
    %             fprintf('Creating group data for %s %s...........\n', studies{studyIdx},visitNameFormatted{vIdx});
    %             curpaths = dataPath(studyIdx,vIdx,:);
    %             curpaths = curpaths(~cellfun(@isempty, curpaths));
    %             groupdata=adaptationData.createGroupAdaptData(curpaths);
                %option2. load it. it's faster
                % location from emgAnalysis.io (legacy server or portable dataRoot)
                groupdata = load(emgAnalysis.io.groupParamsFile(groupNameFormatted{studyIdx}, ...
                    visitNum{vIdx}, nmMtdFolder));
                groupdata = groupdata.group;
                fdname = fieldnames(groupdata);
                groupdata = groupdata.(fdname{1});
                toc
                eval(['data' groupNameFormatted{studyIdx} '.' visitNameFormatted{vIdx} '=groupdata;']);
                clear groupdata %save sapce
            end
        end
    end  
    toc
end