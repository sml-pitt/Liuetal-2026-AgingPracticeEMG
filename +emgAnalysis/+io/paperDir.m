function d = paperDir(element)
% PAPERDIR  Folder for one display element of the paper: <outputRoot>/<element>/
%
%   d = emgAnalysis.io.paperDir('Fig2a_Fig3a')
%
% With figureMode 'paper' (see emgAnalysis.io.runConfig) the step scripts
% save each paper figure/table straight into this folder (same file names
% as before), so running any one section leaves its element in the right
% place; no separate collect step is needed. Element names are the ones
% listed in README.md ("Dictionary ..."), e.g. Fig1b, Fig2c_Fig4a_Fig5a,
% Table2, TableS4. The folder is created if needed. Returns a char path
% ending in filesep.
%
% See also: emgAnalysis.io.paperElement, emgAnalysis.io.collectPaperOutputs

    d = fullfile(emgAnalysis.io.getPaths().resRoot, element);
    if ~isfolder(d), mkdir(d); end
    d = [d filesep];
end
