function tf = paperOnly()
% PAPERONLY  True when only the paper's display elements should be made.
%
%   tf = emgAnalysis.io.paperOnly()
%
% Reads the figureMode field of emgAnalysis.io.runConfig ('paper' or 'all').
% The step scripts use it to skip figures and comparisons that are not in
% the paper (exploratory and sensitivity plots), which saves run time.
%
% See also: emgAnalysis.io.runConfig

    mode = lower(char(emgAnalysis.io.runConfig().figureMode));
    if ~ismember(mode, {'paper', 'all'})
        error('emgAnalysis:io:badFigureMode', ...
            'figureMode must be ''paper'' or ''all'', not ''%s''.', mode);
    end
    tf = strcmp(mode, 'paper');
end
