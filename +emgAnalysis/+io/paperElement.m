function element = paperElement(outcome, kind)
% PAPERELEMENT  Which display element an output of Step15 belongs to.
%
%   element = emgAnalysis.io.paperElement(outcome, kind)
%
% outcome : R outcome name, e.g. 'coef_lowvif_x1react', 'emgnorm', 'R2_lowvif'
%           (a trailing '_Unbiased'/'_Biased' tag is ignored)
% kind    : 'effectsize' | 'rawdata' | 'followup' | 'anovaTable' | 'specificityTable'
% element : folder name used by emgAnalysis.io.paperDir, or '' when that
%           output is not in the paper.
%
% See also: emgAnalysis.io.paperDir

    outcome = regexprep(char(outcome), '_(Unbiased|Biased)$', '');
    map = struct( ...
        'coef_lowvif_x1react',   struct('rawdata','Fig2b_FigS1', 'effectsize','Fig2c_Fig4a_Fig5a', ...
                                        'followup','FigS3', 'anovaTable','Table2', 'specificityTable','TableS1'), ...
        'coef_lowvif_x2context', struct('rawdata','Fig3b_FigS2', 'effectsize','Fig3c_Fig4b_Fig5b', ...
                                        'followup','FigS4', 'anovaTable','Table3', 'specificityTable','TableS1'), ...
        'emgnorm',               struct('rawdata','FigS6', 'effectsize','FigS5', ...
                                        'followup','', 'anovaTable','TableS2', 'specificityTable','TableS3'), ...
        'R2_lowvif',             struct('rawdata','FigS7', 'effectsize','FigS7', ...
                                        'followup','', 'anovaTable','', 'specificityTable',''));
    element = '';
    if isfield(map, outcome) && isfield(map.(outcome), kind)
        element = map.(outcome).(kind);
    end
end
