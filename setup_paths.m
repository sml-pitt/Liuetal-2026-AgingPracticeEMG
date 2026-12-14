function setup_paths()
% SETUP_PATHS  Add this repository (and labTools, if configured) to the
% MATLAB path and print the input/output locations in use.
% Run once per MATLAB session, from any folder:
%   run('<repo>/setup_paths.m')   or   cd <repo>; setup_paths
    restoredefaultpath
    repo = fileparts(mfilename('fullpath'));
    addpath(repo); % +emgAnalysis and +utils are packages: only the parent goes on the path
    if isappdata(0, 'emgAnalysis_paths'), rmappdata(0, 'emgAnalysis_paths'); end
    p = emgAnalysis.io.getPaths(true);
    if ~isempty(p.labToolsRoot)
        if ~isfolder(p.labToolsRoot)
            error('labToolsRoot in %s does not exist: %s', p.configFile, p.labToolsRoot);
        end
        addpath(genpath(p.labToolsRoot));
        rmpath(genpath(fullfile(p.labToolsRoot, '.git')));
    end
    if ~exist('groupAdaptationData', 'class')
        warning(['labTools is not on the MATLAB path. Set labToolsRoot in config/paths.json ' ...
            '(labTools commit d00eff3fa63f9c139e297ec85bbbe4c1c73e8cf9, see README.md).']);
    end
    if ~isfile(p.configFile)
        fprintf('No config/paths.json found: using the "legacy" (lab server) layout.\n');
    end
    fprintf('layout   : %s\nresults  : %s\ninputs   : %s\n', p.layout, p.resRoot, p.inRoot);
    if strcmp(p.layout, 'legacy')
        fprintf('R mirror : %s\n', p.rLocalMirror);
    end
end
