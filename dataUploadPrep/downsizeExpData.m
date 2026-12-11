function [expData, info] = downsizeExpData(expData, condToKeep, fieldsToRemove)
% DOWNSIZEEXPDATA  Make a lightweight copy of an experimentData object for
% the public data repository.
%
%   [expData, info] = downsizeExpData(expData, condToKeep, fieldsToRemove)
%
% 1) Conditions: keeps only the conditions named in condToKeep. The other
%    conditions are removed from metaData (conditionName,
%    conditionDescription, trialsInCondition) and their trials are emptied
%    in expData.data. The data cell keeps its original length, so trial
%    numbers (= index into expData.data) are unchanged.
% 2) Fields: in every trial that is kept, the fields in fieldsToRemove are
%    emptied. adaptParams cannot be emptied (the labTools setter requires a
%    parameterSeries), so it is reduced to its fixed parameters only
%    (bad/good, trial, initTime, finalTime).
%
% Never remove gaitEvents or procEMGData: plotEMGtraces (labTools) aligns
% procEMGData to gaitEvents through experimentData.getAlignedField.
%
% [INPUTARGS]
%   - expData: experimentData object (labTools)
%   - condToKeep: cellstr of condition names (case-insensitive match)
%   - fieldsToRemove: cellstr of processedLabData/labData property names
%
% [OUTPUTARGS]
%   - expData: the reduced object
%   - info: struct with the kept/removed conditions and trials
%
% See also: prepareUpload_AUC06ExpData, plotEMGtraces, getDataEMGtraces

    protectedFields = {'gaitEvents', 'procEMGData'};
    assert(~any(ismember(protectedFields, fieldsToRemove)), ...
        'gaitEvents and procEMGData are needed by plotEMGtraces and cannot be removed.');

    meta = expData.metaData;
    condNames = meta.conditionName;
    keepCond = ismember(lower(strtrim(condNames)), lower(strtrim(condToKeep)));
    missing = condToKeep(~ismember(lower(strtrim(condToKeep)), lower(strtrim(condNames))));
    if ~isempty(missing)
        error('downsizeExpData:missingCondition', ...
            'Condition(s) not found in %s: %s', meta.ID, strjoin(missing, ', '));
    end

    keptTrials    = cell2mat(meta.trialsInCondition(keepCond));
    removedTrials = setdiff(1:numel(expData.data), keptTrials);

    % ---- 1) remove other conditions ----------------------------------------
    data = expData.data;
    for t = removedTrials
        data{t} = [];
    end
    for t = keptTrials
        tr = data{t};
        for f = 1:numel(fieldsToRemove)
            fn = fieldsToRemove{f};
            if ~isprop(tr, fn) || isempty(tr.(fn))
                continue
            end
            if strcmp(fn, 'adaptParams')
                ap = tr.adaptParams;
                tr.adaptParams = ap.getDataAsPS(ap.labels(1:ap.fixedParams), [], false);
            else
                tr.(fn) = [];
            end
        end
        data{t} = tr;
    end
    expData.data = data;

    % ---- metaData: keep only the retained conditions -------------------------
    meta.conditionName = condNames(keepCond);
    if numel(meta.conditionDescription) == numel(keepCond)
        meta.conditionDescription = meta.conditionDescription(keepCond);
    end
    meta.trialsInCondition = meta.trialsInCondition(keepCond);
    expData.metaData = meta;

    info.keptConditions    = condNames(keepCond);
    info.removedConditions = condNames(~keepCond);
    info.keptTrials        = keptTrials;
    info.removedTrials     = removedTrials;
    info.fieldsRemoved     = fieldsToRemove;
end
