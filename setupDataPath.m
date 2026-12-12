function [datapath, datapathspliter, resultPath, subjectID, visitNum] = setupDataPath(subjectID, visitNumStr, loadPathSuffix, savePathSuffix)
    %
    % Set up the path to load the data based on subject ID and visit num,
    % use appropriate root directory and slashes for windows (\, and Y drive)
    % and mac (/, and Volumes/users or research)
    % environment. 
    % 
    % Arguments:
    %    - intervention: string of the subject ID, e.g., 'AUF01'
    %    - visitNumStr: string representation of the visit number, in format:
    %                   'V01'. If single visit, give empty string ''.
    %    - loadPathSuffix: string keywords for the specific directory to load data
    %                    if not provided or empty, will have load data
    %                    path as:
    %                    X:\Shuqi\NirsAutomaticityStudy\Data\AUF01\V01
    %    - savePathSuffix: string keywords for the specific directory to
    %                    save data, if not provided or empty, will save to:
    %                    X:\Shuqi\NirsAutomaticityStudy\Data\SubjectID\visitNum\Results\
    % Returns:
    %    - datapath: the proper path where the params file, DTdata and raw files are stored
    %                depends on the environoment
    %    - datapathspliter: a single character, \ for windows and / for mac
    %    - resultPath: result saving directory
    %    - subjectID: full subject ID string including the visit number,
    %    i.e., AUF01V01
    %    - visitNum: integer representing the visit number, 1 through 4
    
    % Server mount (X:, Z:, /Volumes/Research, ...) comes from
    % emgAnalysis.io.getPaths, so it is set in one place only.
    server = emgAnalysis.io.getPaths().serverRoot;
    if contains(subjectID, 'SAS') || contains(subjectID,'SAH') %spinal adapt study
        datapath = [server '\SpinalAdaptStudy\Data\' subjectID '\'];
    elseif contains(subjectID,'MAU')
        datapath = [server '\Shuqi\MAuto3VisitsStudy\Data\' subjectID '\' visitNumStr '\'];
%         if contains(subjectID,{'AUF','ParamsForGroupPlot'})
    elseif contains(subjectID,'AUC')
        datapath = [server '\Shuqi\YANirsAutomaticityStudy\Data\' subjectID '\' visitNumStr '\'];
    elseif contains(subjectID,'AUF')
        datapath = [server '\Shuqi\NirsAutomaticityStudy\Data\' subjectID '\' visitNumStr '\'];
    elseif contains(subjectID,'BW')
        datapath = [server '\BrainWalk\Data\' subjectID '\' visitNumStr '\'];
    end
    resultPath = [datapath 'Results\'];

    if nargin>=3 && ~isempty(loadPathSuffix)
        datapath = [datapath loadPathSuffix '\'];
    end

    if nargin==4 && ~isempty(savePathSuffix)
        resultPath = [resultPath savePathSuffix '\'];
    end

    % use the separator of this OS (\ on Windows, / on mac/linux)
    datapath   = replace(datapath,   ["\","/"], filesep);
    resultPath = replace(resultPath, ["\","/"], filesep);
    datapathspliter = filesep;
    subjectID = [subjectID visitNumStr];
    if ~isempty(visitNumStr)
        visitNum = str2double(visitNumStr(3));
    else
        visitNum = nan;
    end
end