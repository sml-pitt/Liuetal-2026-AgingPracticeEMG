function dataTable = obsolete_prepDataForR(t, Ids, saveData, resDir, savePrefix)
% Prepare a datatable
% 
% [OUTPUTARGS]:
%   - dataTable: a table in format that R will underestand, col1 = group
%       label, col2 = subjectID, col3 = task or within subject level label,
%       col4 = data. Only one column contains numerical data, the other columns
%       are ways to identify what subject, btwsub factor (e.g., age group) and
%       within sub factor (e.g., session or task) the data belongs to
%   
% [INPUTARGS]:
%   - t: Table of data used in 2-way mixed anova, 1st column is group label,
%       2nd-nth column is data for each level of the within subject factor
%   - Ids: row cell array of the subject IDs (1xsubjects), length(Ids) = height(t)
%   - saveData: boolean, whether or not to save the table automatically
%   - resDir: string of the directory to save the data
%   - savePrefix: the string prefix of the file save name, will be saved
%       under [resDir savePrefix 'dataForR.csv']
%
% Examples: 
% dataTable = utils.obsolete_prepDataForR(t, [OAIds,YAIds], saveResAndFigure, resDir, 'gaitSpeedAll_')
% 
% See also: utils.twoWayMixedAnova or secondaryAnalysis/Step8_AnalysisSec_DTYAvsOA.m
%
% $Author: Shuqi Liu $	$Date: 2025/11/05 16:15:34 $	$Revision: 0.1 $
% Copyright: Sensorimotor Learning Laboratory 2025

    data = reshape(t{:,2:end},[],1);
    withinLabel = repmat(t.Properties.VariableNames(2:end),length(Ids),1); %skip col1 = gp labels
    withinLabel = reshape(withinLabel,[],1);
    numWithin = length(t.Properties.VariableNames)-1; %aoo columns excep col1 = group labels.
    btwLabel = repmat(t{:,1},numWithin,1);
    subjectId = repmat(Ids',numWithin,1);
    dataTable = table(btwLabel, subjectId, withinLabel, data);
    
    if saveData
        writetable(dataTable,[resDir savePrefix 'dataForR.csv'])
    end

end
