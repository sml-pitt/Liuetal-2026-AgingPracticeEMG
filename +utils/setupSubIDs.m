function [OAIds, YAIds] = setupSubIDs()
    %% Set up OA IDs (for plotting)
    subjectIDNums= [1:7 9:13 15:17 19:23 25];
    OAIds = cell(1,length(subjectIDNums));
    for idIdx = 1:numel(subjectIDNums)
        OAIds{idIdx} = ['AUF' num2str(subjectIDNums(idIdx),'%02d')];
    end
    % missingOASubjectIdx = 21; %auf24 missing v03, v04 (index 21); 

    % Set up YA IDs (for plotting)
    subjectIDNums=  [1:17 19:22];
    YAIds = cell(1,length(subjectIDNums));
    for idIdx = 1:numel(subjectIDNums)
        YAIds{idIdx} = ['AUC' num2str(subjectIDNums(idIdx),'%02d')];
    end
end
