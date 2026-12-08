%% Step0. Set up parameters
close all; clc; clear all;
%variables that can be set by the user
saveResAndFigure     = true;
normMtd              = emgAnalysis.emgNormMethod.TMFast;
%go from proximal to distal
msNames = ([strcat('f',emgAnalysis.emgConsts.yaMuscleOrder(end:-1:1)) ,...
    strcat('s',emgAnalysis.emgConsts.yaMuscleOrder(end:-1:1))]);

resDirBase = emgAnalysis.emgRegressionHelper.setupResDir(normMtd);
adaptCondSuffix = '_anova_earlyAdapt6_30';

%% Sction1. EMGNorm
close all; clc; %the figure might be too heavy to keep all on screen
fprintf('\n==========================================================\n');
fprintf('  SECTION: R2 during adaptation anova\n');
fprintf('==========================================================\n');
% Step1. Set up EMG specific parameter names
dataName = 'regR2';
%R2 is in format: NormsRF_s_R2
bothLegNormParamDisplayName = [];
linkYais = true;
% Step1.2 get R's output data and plot it.
resDir = [resDirBase filesep 'regbeta' adaptCondSuffix filesep dataName filesep];
[dataTable, f, dataPerM, dataAllM] = emgAnalysis.plotRes2WayMixedAnovaFromR(...
    dataName, msNames,bothLegNormParamDisplayName,saveResAndFigure, resDir,[],linkYais);

diary off