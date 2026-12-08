% Function to 1. append parameters for cosine using badms removed data
% Can be separated into create scripts, do it together to save time on data
% loading so we only need to load data once, 
% the parameters are added incrementally (first rm bad, then add on there
% the cosine, then add on there the beta)
% has to be this way because rm bad may have removed strides of certain
% intervals that can impact cosine and regression beta's calculated
% results. 
%% Step0. set up variables and load data
close all; clear all; clc

%set up parameters
saveResAndFigure     = false;
normMtd              = emgAnalysis.emgNormMethod.TMFast;
badMsRemoveMethod    = emgAnalysis.rmOutlierMtd.threeSD;

%load bad ms removed data
[OAIds, YAIds,studies,grpLabels,~,groupResDirByVist, ...
    resDirSrc,dataPath, dataOA, dataYA] = emgAnalysis.loadGroupData(normMtd, ...
    true, badMsRemoveMethod); %2nd arg = always use bad muscle removed data

%% ----- Section1 COSINE ---- Step1.1 1st set up log and save directory
fprintf('\n==========================================================\n');
fprintf('  SECTION 1 COMPUTE COS(SS, EVERYSTRIDE)\n');
fprintf(['  Do so for each stride, append the data into the groupAdaptationData object.\n' ...
    'Write early change epoch data into a table for later, then plot timecourse\n'])
fprintf('==========================================================\n');
%plot timecourse here because we have the groupAdaptationData loaded, later
%the ANOVA can be run with just the data table which is more light weight.
dataName = 'cos2ss';
resDir = [resDirSrc filesep dataName '_anova_earlyAdapt6_30' filesep];
resDataDir = [resDir filesep 'ResultGeneratedData' filesep];
rDataDir = [resDataDir 'RInput' filesep];
if saveResAndFigure
    if ~isfolder(resDir), mkdir(resDir); end
    if ~isfolder(resDataDir), mkdir(resDataDir); end
    if ~isfolder(rDataDir), mkdir(rDataDir); end
    dateStamp     = char(datetime);
    dateStamp     = regexprep(dateStamp,{' ',':'},{'-','-'});
    diaryFileName = [resDir filesep 'log-create-' dataName '-inDatanormby_' char(normMtd)
        '_rmd_' char(badMsRemoveMethod) ...
        dateStamp '.log'];
    diary(diaryFileName)
end

%% Step1.2. append parameters for cosine using badms removed data
%call the append fcn
[ep, lateAdaEp, earlyAdaEp, refEp, OGBaseEp,~, ~] = ...
    emgAnalysis.emgRegressionHelper.getEpochs(emgAnalysis.emgConsts.studyIDYA,...
    emgAnalysis.emgConsts.visitNumYA);
tic
dataYA = emgAnalysis.appendEMGCosToSS(dataYA, emgAnalysis.emgConsts.commonMuscles, lateAdaEp{3});
toc
% compute for common muscles only in OA
dataOA = emgAnalysis.appendEMGCosToSS(dataOA, emgAnalysis.emgConsts.commonMuscles, lateAdaEp{3});
toc

%% Step 1.3. Call the function to set up the data table save it, and save the R data table
%proximal to distal
paramByMs = ([strcat('Normf',emgAnalysis.emgConsts.yaMuscleOrder(end:-1:1)) ,...
    strcat('Norms',emgAnalysis.emgConsts.yaMuscleOrder(end:-1:1))]);
msNames = strrep(paramByMs,'Norm',''); %include f and s, in the same order
paramByMs = strcat(paramByMs, '_s_cosPostSS_PercentUnit');

bothLegParam = 'BothLegEMG_cosPostSS_PercentUnit';
bothLegNormParamDisplayName = 'allMsCos';
dataTable = emgAnalysis.writeEarlyChangeDataTable(dataOA, dataYA, ...
    paramByMs, bothLegParam, ...
    msNames, bothLegNormParamDisplayName, dataName, resDataDir, rDataDir);

%% Step 1.4 Plot the timecourse for each muscle and for both leg combined, save them
close all;
timecourseDir = [resDataDir filesep 'timecourse' filesep];
if saveResAndFigure && ~isfolder(timecourseDir)
    mkdir(timecourseDir)
end
emgAnalysis.aiFindBadMuscleHelper.plotParamsAllMsAndByMs(dataOA, dataYA, ...
     paramByMs',bothLegParam, dataName, saveResAndFigure,timecourseDir,...
     ['normed_' char(normMtd) '_rmv_' char(badMsRemoveMethod)]);

%% Step1.4. Save data (save periodica progress)
if saveResAndFigure
    %save to the result root folder
    save([resDirSrc 'groupAdaptDataWith' dataName '_normedBy_' char(normMtd) '_RmdBadMsBy_' char(badMsRemoveMethod)],'dataOA','dataYA','-v7.3')
end
diary off