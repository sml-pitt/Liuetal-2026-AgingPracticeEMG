function f = groupParamsFile(groupName, visitNum, normSubFolder)
% GROUPPARAMSFILE  Path of a minimally pre-processed group file
% (GroupV0x_Reduced_emg_kin_noDatlog.mat), the starting point of the
% regression-beta pipeline.
%
%   f = emgAnalysis.io.groupParamsFile('YA','V01')
%   f = emgAnalysis.io.groupParamsFile('OA','V02')
%   f = emgAnalysis.io.groupParamsFile('OA','V02','normWtOG')  % OGBase-normalized variant
%
% legacy  : <server>/Shuqi/<YA|OA study>/Data/ParamsForGroupPlot/<visit>/[<normSubFolder>/]GroupV0x_...
% portable: <dataRoot>/ParamsForGroupPlot/<YA|OA>/<visit>/[<normSubFolder>/]GroupV0x_...
%   (YA and OA need separate folders because both have GroupV02/GroupV03 files)

    if nargin < 3, normSubFolder = ''; end
    p = emgAnalysis.io.getPaths();
    fname = ['Group' visitNum '_Reduced_emg_kin_noDatlog.mat'];
    switch p.layout
        case 'legacy'
            if strcmpi(groupName, 'YA')
                study = p.yaStudyRoot;
            else
                study = p.oaStudyRoot;
            end
            f = fullfile(study, 'Data', 'ParamsForGroupPlot', visitNum, normSubFolder, fname);
        case 'portable'
            f = fullfile(p.dataRoot, 'ParamsForGroupPlot', upper(groupName), visitNum, normSubFolder, fname);
    end
end
