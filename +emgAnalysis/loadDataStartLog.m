function [OAIds, YAIds,dataPath, dataOA, dataYA, resDirRmdBiasRoot, resDirBiasedRoot,...
    biasRmCond, normMtd] = ...
    loadDataStartLog(reloadData, logName, saveResAndFigure, ...
    condToGet, startStride, endStride, loadRegData, normMtd, ...
    badMsRemoveMethod, biasRmCond, loadBadMsRemovedData, rmvBadStrides)
    %Wrapper around emgAnalysis.loadGroupData to load data and start a log
    %(common starter line for all steps)

    if nargin < 4 || isempty(condToGet)
        condToGet = [];
    end
    if nargin < 5 || isempty(startStride)
        startStride = [];
    end
    if nargin < 6 || isempty(endStride)
        endStride = [];
    end

    %set up default parameters, if empty keep it empty and let default
    %happen only in the next function call loadGroupData, otherwise there
    %could be mismatching default
    if nargin < 7 || isempty(loadRegData)
        loadRegData = [];
    end
    if nargin < 8 || isempty(normMtd)
        normMtd  = [];
    end
    if nargin < 9 || isempty(badMsRemoveMethod)
        badMsRemoveMethod    = [];
    end
    if nargin < 10 || isempty(biasRmCond)
        biasRmCond            = [];
    end
    if nargin < 11 || isempty(loadBadMsRemovedData)
        loadBadMsRemovedData = [];
    end
    if nargin < 11 || isempty(rmvBadStrides)
        rmvBadStrides = [];
    end
    
    if reloadData 
        %load bad ms removed data without bias removal
        [OAIds, YAIds,~,~,~,~, ~,dataPath, dataOA, dataYA] = emgAnalysis.loadGroupData(...
            normMtd, loadBadMsRemovedData, badMsRemoveMethod, loadRegData, ...
            biasRmCond,rmvBadStrides); 
    else
        OAIds = []; YAIds = []; dataPath = []; dataOA = [];
        dataYA = [];
    end
    
    resDirRmdBiasRoot = emgAnalysis.emgRegressionHelper.setupResDir(normMtd,biasRmCond, condToGet, startStride, endStride);
    resDirBiasedRoot = emgAnalysis.emgRegressionHelper.setupResDir(normMtd,[],condToGet, startStride, endStride);

    if saveResAndFigure
        if ~isfolder(resDirRmdBiasRoot), mkdir(resDirRmdBiasRoot); end
        if ~isfolder(resDirBiasedRoot), mkdir(resDirBiasedRoot); end

        %logs go to the NormByXX/ root (previously found by splitting the
        %path on char(normMtd))
        logDir = emgAnalysis.emgRegressionHelper.setupResDir(normMtd);
        logDir = regexprep(logDir, '[\\/]+$', '');
        if ~isempty(normMtd), logDir = fileparts(logDir); end %drop biasedData/
        if ~isfolder(logDir), mkdir(logDir); end
        dateStamp     = char(datetime);
        dateStamp     = regexprep(dateStamp,{' ',':'},{'-','-'});
        diaryFileName = [logDir filesep 'log-' logName ...
            '-inData_Normedby_' char(normMtd)  ...
            '_rmdBad_' char(badMsRemoveMethod) ...
            '_biasRmdBy_' biasRmCond ...
            '_rmvBias' num2str(rmvBadStrides) '_' dateStamp '.log'];
        diary(diaryFileName)
    end
end