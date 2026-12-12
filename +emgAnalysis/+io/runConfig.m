function cfg = runConfig(newCfg)
% RUNCONFIG  Run-time switches shared by main_reproducePaper and the step scripts.
%
%   cfg = emgAnalysis.io.runConfig()          get current settings
%   emgAnalysis.io.runConfig(cfg)             set (fields not given keep defaults)
%   emgAnalysis.io.runConfig([])              reset to defaults
%
% Fields (defaults in brackets):
%   saveFigures          [true]  save figures/tables (replaces the hard-coded
%                                saveResAndFigure flag in each step script)
%   figureMode           ['all'] 'paper': make only the figures and tables
%                                that appear in the paper (faster);
%                                'all': also make every exploratory and
%                                sensitivity comparison (the legacy behavior).
%                                main_reproducePaper sets this. Query it
%                                with emgAnalysis.io.paperOnly().
%   step8_2_groupFitExamples [true] in Step8_2, also run the group-level fit
%                                examples (needs the 2.0 GB regbeta file).
%                                Only used when figureMode is 'all': Figure
%                                1b only needs the AUC06 files.
%   exploratoryRegParams [false] compute (Step6) and tabulate (Step11,
%                                Step12) the exploratory regression
%                                parameters, which are not in the paper.
%                                Read it with emgAnalysis.io.exploratoryRegParams(),
%                                which forces false with figureMode 'paper'
%                                or the 'portable' layout.
%
% Stored with setappdata so the settings survive "clear all" in the scripts.

    defaults = struct('saveFigures', true, 'figureMode', 'all', 'step8_2_groupFitExamples', true, ...
        'exploratoryRegParams', false);
    key = 'emgAnalysis_runConfig';
    if nargin == 1
        if isempty(newCfg)
            if isappdata(0, key), rmappdata(0, key); end
        else
            cfg = defaults;
            for fn = fieldnames(newCfg)'
                cfg.(fn{1}) = newCfg.(fn{1});
            end
            setappdata(0, key, cfg);
        end
    end
    if isappdata(0, key)
        cfg = getappdata(0, key);
    else
        cfg = defaults;
    end
end
