function tf = exploratoryRegParams()
% EXPLORATORYREGPARAMS  Whether to compute/use the exploratory regression parameters.
%
%   tf = emgAnalysis.io.exploratoryRegParams()
%
% The exploratory parameters (x1-/x2-only fits, F-tests, cosines, partial
% correlations, log decomposition, ...) are not used in the paper. When
% false (default), Step6 (appendRegBetas) stores only coef/se/pval (all +
% lowvif), R2 and VIF, and Step11/Step12 build tables only for those.
% Step6, Step11 and Step12 must agree, so they all read this one setting.
%
% Set it once in main_reproducePaper (or with emgAnalysis.io.runConfig)
% through the runConfig field 'exploratoryRegParams'. It is forced to false
% with figureMode 'paper' or the 'portable' layout: the shipped regbeta file
% does not contain the exploratory parameters.

    tf = logical(emgAnalysis.io.runConfig().exploratoryRegParams);
    if tf && (emgAnalysis.io.paperOnly() || strcmp(emgAnalysis.io.getPaths().layout, 'portable'))
        warning('emgAnalysis:exploratoryRegParams', ...
            ['exploratoryRegParams = true is ignored with figureMode ''paper'' or the ' ...
             '''portable'' layout (the shipped regbeta file has only the main parameters). Using false.']);
        tf = false;
    end
end
