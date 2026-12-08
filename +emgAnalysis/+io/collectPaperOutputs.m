function collectPaperOutputs(elements)
% COLLECTPAPEROUTPUTS  Copy the files behind each figure/table of the paper
% into <resRoot>/PaperFigures/<Element>/ and <resRoot>/PaperTables/<Element>/,
% so readers can find them without navigating the analysis folders.
%
%   emgAnalysis.io.collectPaperOutputs()                 all elements
%   emgAnalysis.io.collectPaperOutputs({'Fig2a','Table2'})
%
% The analysis folders themselves are left untouched. A missing source is
% reported as a warning (e.g. when that section was not run).

    p = emgAnalysis.io.getPaths();
    norm = fullfile(p.resRoot, ['NormBy' char(emgAnalysis.emgNormMethod.TMFast)]);
    rb   = fullfile(norm, 'RmBiasTMBase');
    ada  = fullfile(norm, 'anova_RmBiasTMBase_Adaptation6_30');
    tc   = 'early142vsLast40TimeCourse_Adapt_wtStatsStrides_6_30';
    x1 = fullfile(ada, 'regbeta', 'coef_lowvif_x1react');
    x2 = fullfile(ada, 'regbeta', 'coef_lowvif_x2context');
    en = fullfile(ada, 'emgnorm');
    r2 = fullfile(ada, 'regbeta', 'R2_lowvif');

    % element, kind, {source patterns}
    map = {
      'Table1',              'table',  {fullfile(p.resRoot, 'PaperTables', 'Table1', 'Table1*.csv')}
      'Fig1b',               'figure', {fullfile(rb, 'fitExample', 'fitExample_AUC06Pre*')}
      'Fig1c',               'figure', {fullfile(rb, 'traceOverTime', 'regressionTerms', 'regressorBtwGrpStats', 'Heatmap_OA_YA.*')} % Step16 Step 1.2 (no suffix); Steps 2-3 add suffixes
      'Fig2a_Fig3a',         'figure', {fullfile(rb, 'regbeta', 'react_context_lowvif', tc, '*')}
      'FigS8',               'figure', {fullfile(rb, 'emgnorm', 'timecourse_adaptOnly', tc, '*')}
      'Fig2b_FigS1',         'figure', {fullfile(x1, 'anova2wayMixed', 'rawdata_and_effSize_coef_lowvif_x1react.*')}
      'Fig2c_Fig4a_Fig5a',   'figure', {fullfile(x1, 'anova2wayMixed', 'effectsize_observed_and_boot_coef_lowvif_x1react.*')}
      'FigS2',               'figure', {fullfile(x1, 'anova2wayMixed', 'followup_rawdata_and_effSize_and_tost_coef_lowvif_x1react_*')}
      'Fig3b_FigS3',         'figure', {fullfile(x2, 'anova2wayMixed', 'rawdata_and_effSize_coef_lowvif_x2context.*')}
      'Fig3c_Fig4b_Fig5b',   'figure', {fullfile(x2, 'anova2wayMixed', 'effectsize_observed_and_boot_coef_lowvif_x2context.*')}
      'FigS4',               'figure', {fullfile(x2, 'anova2wayMixed', 'followup_rawdata_and_effSize_and_tost_coef_lowvif_x2context_*')}
      'FigS5',               'figure', {fullfile(en, 'anova2wayMixed', 'effectsize_observed_and_boot_emgnorm*')}
      'FigS6',               'figure', {fullfile(en, 'anova2wayMixed', 'rawdata_and_effSize_emgnorm*')}
      'FigS7',               'figure', {fullfile(r2, 'anova2wayMixed', 'rawdata_and_effSize_R2_lowvif*'), ...
                                        fullfile(r2, 'anova2wayMixed', 'effectsize_observed_and_boot_R2_lowvif*')}
      'Table2',              'table',  {fullfile(x1, 'ResultGeneratedData', 'anova2wayMixedResult_coef_lowvif_x1react_Unbiased*.csv')}
      'Table3',              'table',  {fullfile(x2, 'ResultGeneratedData', 'anova2wayMixedResult_coef_lowvif_x2context_Unbiased*.csv')}
      'TableS1',             'table',  {fullfile(x1, 'ResultGeneratedData', 'specificy_pvalue_coef_lowvif_x1react_Unbiased*.csv'), ...
                                        fullfile(x2, 'ResultGeneratedData', 'specificy_pvalue_coef_lowvif_x2context_Unbiased*.csv')}
      'TableS2',             'table',  {fullfile(en, 'ResultGeneratedData', 'anova2wayMixedResult_emgnorm_Unbiased*.csv')}
      'TableS3',             'table',  {fullfile(en, 'ResultGeneratedData', 'specificy_pvalue_emgnorm_Unbiased*.csv')}
      'TableS4',             'table',  {fullfile(ada, 'sampleSize', '*.csv')}
    };

    if nargin < 1 || isempty(elements)
        elements = map(:,1);
    end
    for i = 1:size(map,1)
        name = map{i,1};
        if ~any(strcmp(name, elements)) && ~any(startsWith(name, strcat(elements, '_'))) ...
                && ~any(contains(name, strcat('_', elements)))
            continue
        end
        if strcmp(map{i,2}, 'figure')
            dst = fullfile(p.resRoot, 'PaperFigures', name);
        else
            dst = fullfile(p.resRoot, 'PaperTables', name);
        end
        nFiles = 0;
        for s = 1:numel(map{i,3})
            hits = dir(map{i,3}{s});
            hits = hits(~[hits.isdir]);
            for h = 1:numel(hits)
                src = fullfile(hits(h).folder, hits(h).name);
                if startsWith(src, dst), continue; end
                if ~isfolder(dst), mkdir(dst); end
                copyfile(src, dst);
                nFiles = nFiles + 1;
            end
        end
        if nFiles == 0
            warning('emgAnalysis:io:missingOutput', '%s: no files found (%s).', ...
                name, strjoin(map{i,3}, ' | '));
        else
            fprintf('%-20s %3d file(s) -> %s\n', name, nFiles, dst);
        end
    end
end
