function runStep(scriptName)
% RUNSTEP  Run one +emgAnalysis step script in its own, clean workspace.
%
%   emgAnalysis.io.runStep('Step15_mainAnalysis_2wayMixedAnova')
%
% Why: the step scripts reuse dataOA/dataYA if they already exist in the
% workspace, and some of them (e.g. Step9, Step16) replace those variables
% with bias-removed copies. Running the scripts back-to-back in one shared
% workspace would therefore remove the bias twice. Running each script
% inside this function gives it a fresh workspace that is discarded
% afterwards. Running a script by itself (F5 / "Run") still works as before.

    scriptFile = fullfile(emgAnalysis.io.getPaths().repoRoot, '+emgAnalysis', [scriptName '.m']);
    if ~isfile(scriptFile)
        error('emgAnalysis:io:noScript', 'Step script not found: %s', scriptFile);
    end
    fprintf('\n#################### %s ####################\n', scriptName);
    t0 = tic;
    runInFreshWorkspace(scriptName);
    diary off  % make sure a step's log is closed even if the script did not
    fprintf('#################### %s done (%.1f min) ####################\n', ...
        scriptName, toc(t0)/60);
end

function runInFreshWorkspace(scriptName__)
    % Scripts in a package folder cannot be started with run(); calling them
    % by their package name from inside this function gives them this
    % function's (empty) workspace, which is discarded on return.
    eval(['emgAnalysis.' scriptName__ ';']);
end
