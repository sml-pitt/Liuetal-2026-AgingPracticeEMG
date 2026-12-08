%% Step0. Set up parameters
close all; clc;% clear all;
%variables that can be set by the user
saveResAndFigure     = false;
normMtd              = emgAnalysis.emgNormMethod.TMFast;
biasRmCond           = emgAnalysis.emgConsts.rmBiasTMBase;
biased               = false; %use unbiased data as the main analyis.
connectSub           = true;

% Declare and initialize a global variable
crossCorrectedOutcome = {};
%Options: correct for all 3 outcomes: {'emgnorm','coef_lowvif_x1react','coef_lowvif_x2context'};
%Options2: correct for directions only (20 in norm, 40 in direction): {'coef_lowvif_x1react','coef_lowvif_x2context'};
%Options3: correct for within outcome only (20 each): {};

%Define unchanging parameters
resDirCorrection = emgAnalysis.emgRegressionHelper.getCorrectionDir(crossCorrectedOutcome);

%go from proximal to distal
msNames = ([strcat('f',emgAnalysis.emgConsts.yaMuscleOrder(end:-1:1)) ,...
    strcat('s',emgAnalysis.emgConsts.yaMuscleOrder(end:-1:1))]);

adaStartStride = emgAnalysis.emgConsts.startStride;
adaEndStride = emgAnalysis.emgConsts.endStride;
resDirBiasedBase = emgAnalysis.emgRegressionHelper.setupResDir(normMtd,[],'Adaptation',adaStartStride,adaEndStride);
resDirUnbiasedBase = emgAnalysis.emgRegressionHelper.setupResDir(normMtd, biasRmCond,'Adaptation', adaStartStride,adaEndStride);

logDir = [resDirUnbiasedBase filesep 'Log'];   
if saveResAndFigure
    if ~isfolder(logDir), mkdir(logDir); end
    dateStamp     = char(datetime);
    dateStamp     = regexprep(dateStamp,{' ',':'},{'-','-'});
    diaryFileName = [logDir filesep 'log-exploratoryVisual-plotReactVsContext'  ...
        '_normedBy_' char(normMtd) '_biased' num2str(biased) '_rmBias_' biasRmCond ...
        dateStamp '.log'];
    diary(diaryFileName)
end

%% Step1. load the data for reactive and context-specific betas 
x1react = load([resDirUnbiasedBase filesep 'regbeta' filesep 'coef_lowvif_x1react' filesep 'ResultGeneratedData' filesep 'coef_lowvif_x1react_DataTableStructInPlot.mat']);
x1react = x1react.dataTablePerM;
x2context = load([resDirUnbiasedBase filesep 'regbeta' filesep 'coef_lowvif_x2context' filesep 'ResultGeneratedData' filesep 'coef_lowvif_x2context_DataTableStructInPlot.mat']);
x2context = x2context.dataTablePerM;

%% Step2. Plot to visualize movements from pre to post among the reactive-context 2D dimension.
close all; clc
linkXY = false;
[figHandles] = emgAnalysis.aiUtils.plotReactContextMuscles(x1react, x2context, msNames,linkXY);

if saveResAndFigure
    for fIdx = 1:2
        figure(figHandles(fIdx))
        set(gcf,'renderer','painters')
        saveas(figHandles(fIdx),[resDirUnbiasedBase filesep 'regbeta' filesep 'coef_lowvif_x1react_vs_x2context_msSet' num2str(fIdx)])
        delete(findall(gcf, 'Type', 'Legend'));
        saveas(figHandles(fIdx),[resDirUnbiasedBase filesep 'regbeta' filesep 'coef_lowvif_x1react_vs_x2context_msSet' num2str(fIdx)],'png')
        saveas(figHandles(fIdx),[resDirUnbiasedBase filesep 'regbeta' filesep 'coef_lowvif_x1react_vs_x2context_msSet' num2str(fIdx)],'epsc')
    end
end

%%
diary off