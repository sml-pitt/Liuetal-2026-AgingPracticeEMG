function d = refBaseDir(normMtd, biasRmCond, startStride, endStride)
% REFBASEDIR  Folder of the baseline (RefBase) comparator data used for the
% specificity follow-ups, e.g.
%   <resRoot>/NormByTMFast/RefBaseForSensisitivity/anova_RmBiasTMBase_RefBase-44_-5/
%
%   d = emgAnalysis.io.refBaseDir(normMtd, biasRmCond, -44, -5)
%   (biasRmCond = [] for the biased data)
%
% Replaces the old string-splitting on 'anova' / normMtd. The folder name
% (including the historical spelling "Sensisitivity") is kept so that the
% layout matches the existing data.

    leafDir = emgAnalysis.emgRegressionHelper.setupResDir(normMtd, biasRmCond, ...
        'RefBase', startStride, endStride);
    leafDir = regexprep(leafDir, '[\\/]+$', '');
    [parent, leaf] = fileparts(leafDir);
    d = [fullfile(parent, 'RefBaseForSensisitivity', leaf) filesep];
end
