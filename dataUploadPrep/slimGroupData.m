function [grp, report] = slimGroupData(grp, condsToKeep, labelsToDrop, who)
% SLIMGROUPDATA  Keep only the strides of the listed conditions and drop
% the listed parameter labels, for every subject of a groupAdaptationData.
%
%   [grp, report] = emgAnalysis.dataUpload.slimGroupData(grp, condsToKeep, labelsToDrop, who)
%
% [INPUT]
%   - grp: groupAdaptationData (e.g. dataOA.Pre)
%   - condsToKeep: cellstr of condition names to keep (e.g. {'OGBase',
%       'TMSlow','TMFast','TMBase','Adaptation'}). Matching ignores case,
%       spaces, '_' and '-' but is otherwise exact. A listed condition a
%       subject does not have is reported (missingKeptConditions) and skipped.
%   - labelsToDrop: function handle, labels -> logical (true = drop). The
%       fixed labTools parameters (bad, trial, initTime, ...) are never
%       dropped.
%   - who: char, used in messages only (e.g. 'OA Pre')
%
% [OUTPUT]
%   - grp: same object, each adaptData{i}.data reduced in place.
%       metaData (conditionName / trialsInCondition) is left unchanged so
%       condition look-ups behave exactly as on the full data; the dropped
%       conditions simply have no strides.
%   - report: table, one row per subject, with strides/labels before/after.
%
% See also: emgAnalysis.dataUpload.makeLevel2, parameterSeries/getDataAsPS

    norm = @(c) lower(regexprep(cellstr(c), '[\s_\-]', ''));
    keepN = norm(condsToKeep);
    nSub = numel(grp.adaptData);
    ID = strings(nSub,1); stridesIn = zeros(nSub,1); stridesOut = stridesIn;
    labelsIn = stridesIn; labelsOut = stridesIn; droppedConds = strings(nSub,1); missingConds = droppedConds;
    for i = 1:nSub
        ad = grp.adaptData{i};
        ID(i) = string(ad.subData.ID);
        condN = norm(ad.metaData.conditionName);
        [hit, where] = ismember(keepN, condN);
        missingConds(i) = strjoin(condsToKeep(~hit), ', ');
        if ~all(hit) % e.g. a subject without TMSlow: nothing to keep for it
            warning('slimGroupData:missingCond', '%s %s: condition(s) %s not in this subject (conditions: %s)', ...
                who, ID(i), missingConds(i), strjoin(ad.metaData.conditionName, ', '));
        end
        keepTrials = [ad.metaData.trialsInCondition{where(hit)}];
        droppedConds(i) = strjoin(ad.metaData.conditionName(~ismember(condN, keepN)), ', ');

        ps = ad.data;
        strides = find(ismember(ps.stridesTrial, keepTrials));
        lab = ps.labels(:);
        fixed = false(size(lab)); fixed(1:ps.fixedParams) = true;
        keepLab = lab(~labelsToDrop(lab) | fixed);

        stridesIn(i) = size(ps.Data,1); labelsIn(i) = numel(lab);
        ad.data = ps.getDataAsPS(keepLab, strides);
        stridesOut(i) = size(ad.data.Data,1); labelsOut(i) = numel(ad.data.labels);
        grp.adaptData{i} = ad;
    end
    report = table(repmat(string(who),nSub,1), ID, stridesIn, stridesOut, labelsIn, labelsOut, droppedConds, missingConds, ...
        'VariableNames', {'set','ID','stridesIn','stridesOut','labelsIn','labelsOut','droppedConditions','missingKeptConditions'});
end
