function f = rawExpFile(subjectID, visitNum)
% RAWEXPFILE  Path of a single participant's full experimentData file
% (used only for the example traces in Figure 1b).
%
%   f = emgAnalysis.io.rawExpFile('AUC06','V01')
%
% legacy  : <server>/Shuqi/YANirsAutomaticityStudy/Data/AUC06/V01/AUC06V01.mat
% portable: <dataRoot>/AUC06/V01/AUC06V01.mat

    p = emgAnalysis.io.getPaths();
    fname = [subjectID visitNum '.mat'];
    switch p.layout
        case 'legacy'
            if startsWith(subjectID, 'AUC')
                study = p.yaStudyRoot;
            else
                study = p.oaStudyRoot;
            end
            f = fullfile(study, 'Data', subjectID, visitNum, fname);
        case 'portable'
            f = fullfile(p.dataRoot, subjectID, visitNum, fname);
    end
end
