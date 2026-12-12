%% Step 0. Load data + set up logs
close all; clc; 
saveResAndFigure = emgAnalysis.io.runConfig().saveFigures; %was hard-coded true; set in main_reproducePaper or emgAnalysis.io.runConfig
condToGet = emgAnalysis.emgConsts.condition_adaptation;
startStride = emgAnalysis.emgConsts.startStride;
endStride = emgAnalysis.emgConsts.endStride;
%Need to load data before bad stride removal, because the regresson
%computation was done on data with all strides, then bad stride removal was
%performed after before extracting key epochs to feed into R
loadRegData = true;
normMtd  = emgAnalysis.emgNormMethod.TMFast;
badMsRemoveMethod    = emgAnalysis.rmOutlierMtd.threeSD;
biasRmCond            = emgAnalysis.emgConsts.rmBiasTMBase;
loadBadMsRemovedData = true;
rmvBadStrides = false;
%Figure 1b (right side) only needs the "raw trace" section at the bottom,
%which reads the AUC06 experiment files directly. The group-level fit
%examples (next 2 sections) need the 2.0 GB regbeta group file and are not
%in the paper: they run only when figureMode is 'all' (and
%step8_2_groupFitExamples is true), see emgAnalysis.io.runConfig.
runLegacyFitExamples = ~emgAnalysis.io.paperOnly() && ...
    emgAnalysis.io.runConfig().step8_2_groupFitExamples;

if runLegacyFitExamples
     
    if ~exist('dataOA','var')  %assume no variable defined, start from scartch define them
        clearvars -except runGroupFitExamples saveResAndFigure startStride endStride condToGet removeBadStrides loadRegData normMtd badMsRemoveMethod biasRmCond loadBadMsRemovedData rmvBadStrides
        [OAIds, YAIds,dataPath, dataOA, dataYA, resDirRmdBiasRoot, resDirBiasedRoot, biasRmCond, normMtd] = ...
            emgAnalysis.loadDataStartLog(true, 'create-regbeta-example', ...
            saveResAndFigure, condToGet, startStride, endStride,loadRegData, ...
            normMtd, badMsRemoveMethod, biasRmCond, loadBadMsRemovedData, rmvBadStrides);
    else
        clearvars -except runGroupFitExamples saveResAndFigure OAIds YAIds dataPath dataOA dataYA resDirRmdBiasRoot startStride endStride condToGet removeBadStrides loadRegData normMtd badMsRemoveMethod biasRmCond loadBadMsRemovedData rmvBadStrides
        %if dataOA exists, assume the correct data is loaded (run this right after createRegBeta)
        %don't load again for speed.
        %don't take any output variables since they were set, skip them and
        %only get the resDir, calling the function to just start the log.
        [~, ~,~, ~, ~, resDirRmdBiasRoot, resDirBiasedRoot, biasRmCond, normMtd] = ...
            emgAnalysis.loadDataStartLog(false, 'create-regbeta-example',...
            saveResAndFigure, condToGet, startStride, endStride,loadRegData, ...
            normMtd, badMsRemoveMethod, biasRmCond, loadBadMsRemovedData, rmvBadStrides);
    end
    
    %% Get example of the regression fitting.
    %TODO: these need to have the x-axis flipped for the fast leg so that both are
    %aligned to ipsilateral heel stride
    close all; clc;
    %plot both biased, unbiased and baseline removed
    biasCondCur = biasRmCond;
    grpLabels = emgAnalysis.emgConsts.groupNameFormatted;
    visitLabels = emgAnalysis.emgConsts.visitNameFormatted([1,3]);
    %proximal to distal
    paramByMsBase = ([strcat('Normf',emgAnalysis.emgConsts.yaMuscleOrder(end:-1:1)) ,...
        strcat('Norms',emgAnalysis.emgConsts.yaMuscleOrder(end:-1:1))]);
    msNames = strrep(paramByMsBase,'Norm',''); %include f and s, in the same order
    
    resDirRmdBias = emgAnalysis.emgRegressionHelper.setupResDir(normMtd, biasRmCond);
    resDir = [resDirRmdBias filesep 'fitExample' filesep];
    
    [ep, lateAdaEp, earlyAdaEp, refEp, OGBaseEp,~, ~] = ...
        emgAnalysis.emgRegressionHelper.getEpochs(emgAnalysis.emgConsts.studyIDYA,...
        emgAnalysis.emgConsts.visitNumYA);
    epReact = ep{1}(strcmp(ep{1}.Properties.ObsNames,'Adaptation_{2-5}'),:);
    epContext = lateAdaEp{3};
    
    % fast MG (6), fPER(9), , sMG = 16
    for plotheatmap = 0:1
        %this is a clear example of majority reactive
        m = 6; strideIdx = 9; %fast side is aligned to contralateral HS
        g = 1; v= 1; subID = 'AUC06'; condName = 'Adaptation';
        emgAnalysis.emgRegressionHelper.plotFitExample(dataOA, dataYA, grpLabels, ...
            visitLabels, msNames, g, v, subID, m, strideIdx, condName, epContext,...
            epReact, biasCondCur, saveResAndFigure, resDir, plotheatmap);
    
        %this is a clear example of majority context
        g = 2; v= 2; subID = 'AUF19'; strideIdx = 10;
        emgAnalysis.emgRegressionHelper.plotFitExample(dataOA, dataYA, grpLabels, ...
            visitLabels, msNames, g, v, subID, m, strideIdx, condName, epContext,...
            epReact, biasCondCur, saveResAndFigure, resDir, plotheatmap);
    
        %this is a clear example of majority reactive
        m = 16; strideIdx = 8; %the alignment is to ipsilateral HS
        g = 1; v= 1; subID = 'AUC01'; condName = 'Adaptation';
        emgAnalysis.emgRegressionHelper.plotFitExample(dataOA, dataYA, grpLabels, ...
            visitLabels, msNames, g, v, subID, m, strideIdx, condName, epContext,...
            epReact, biasCondCur, saveResAndFigure, resDir, plotheatmap);
        
        %this is a clear example of majority context
        g = 2; v= 2; subID = 'AUF16'; strideIdx = 9;
        emgAnalysis.emgRegressionHelper.plotFitExample(dataOA, dataYA, grpLabels, ...
            visitLabels, msNames, g, v, subID, m, strideIdx, condName, epContext,...
            epReact, biasCondCur, saveResAndFigure, resDir, plotheatmap);
    
        %example of sLG to match the muscles with sig results.
        m = 17; strideIdx = 8; %fast side is aligned to contralateral HS
        g = 1; v= 1; subID = 'AUC06'; condName = 'Adaptation';
        emgAnalysis.emgRegressionHelper.plotFitExample(dataOA, dataYA, grpLabels, ...
            visitLabels, msNames, g, v, subID, m, strideIdx, condName, epContext,...
            epReact, biasCondCur, saveResAndFigure, resDir, plotheatmap);
        v = 2;
         emgAnalysis.emgRegressionHelper.plotFitExample(dataOA, dataYA, grpLabels, ...
            visitLabels, msNames, g, v, subID, m, strideIdx, condName, epContext,...
            epReact, biasCondCur, saveResAndFigure, resDir, plotheatmap);
    end
    
    % g = 1; v= 2; subID = 'AUC20'; condName = 'Adaptation';
    % emgAnalysis.emgRegressionHelper.plotFitExample(dataOA, dataYA, grpLabels, ...
    %     visitLabels, msNames, g, v, subID, m, strideIdx, condName, epContext,...
    %     epReact, biasCondCur, saveResAndFigure, resDir, plotheatmap);
    % 
    % g = 2; v= 1; subID = 'AUF11';  condName = 'Adaptation';
    % emgAnalysis.emgRegressionHelper.plotFitExample(dataOA, dataYA, grpLabels, ...
    %     visitLabels, msNames, g, v, subID, m, strideIdx, condName, epContext,...
    %     epReact, biasCondCur, saveResAndFigure, resDir, plotheatmap);
    % 
    % g = 2; v= 2; subID = 'AUF11';  condName = 'Adaptation';
    % emgAnalysis.emgRegressionHelper.plotFitExample(dataOA, dataYA, grpLabels, ...
    %     visitLabels, msNames, g, v, subID, m, strideIdx, condName, epContext,...
    %     epReact, biasCondCur, saveResAndFigure, resDir, plotheatmap);
    
    % check an example of TMBase, with baseline removal there should be very
    %close to no data left and the fit should be poor (no data to fit),
    %pick 130 in TMBase which is within the data used for baseline removal
    %window.
    g = 1; v= 2; subID = 'AUC20'; m = 6; strideIdx = 130; condName = 'TMBase';
    emgAnalysis.emgRegressionHelper.plotFitExample(dataOA, dataYA, grpLabels, ...
        visitLabels, msNames, g, v, subID, m, strideIdx, condName, epContext,...
        epReact, biasCondCur, saveResAndFigure, resDir, plotheatmap);

    auc06visitsToPlot = 2; %pre and post
else
    auc06visitsToPlot = 1; %pre only, in publication
end %if runGroupFitExamples

%% Plot example with the raw (before downsampled/discretization) data (Figure 1b, right side)
%folder to save the example figures (also defined above when the group
%examples run)
resDir = [emgAnalysis.emgRegressionHelper.setupResDir(normMtd, biasRmCond) 'fitExample' filesep];
if emgAnalysis.io.paperOnly()
    resDir = emgAnalysis.io.paperDir('Fig1b'); %figureMode 'paper': save straight to <outputRoot>/Fig1b/
end
visitLabels = emgAnalysis.emgConsts.visitNameFormatted([1,3]); %Pre, Post (used in the file names)
if saveResAndFigure && ~isfolder(resDir), mkdir(resDir); end
%file locations come from emgAnalysis.io (lab server or downloaded data)
expPre = load(emgAnalysis.io.rawExpFile('AUC06', 'V01'));
expPre = expPre.expData;

expPost = load(emgAnalysis.io.rawExpFile('AUC06', 'V03'));
expPost = expPost.expData;

%% First do AUC06Pre fMG, Adaptation Stride 9 
% close all; clc
muslces = {'LG'};%{'TA','MG'};
fs = {};
maxYLim = [0 0];
checkerBoardData = nan(numel(muslces),2,3,12); %muscle x leg x 3 (y, react, cont; all bias removed) x 12 (bins)
map = emgAnalysis.emgRegressionHelper.setupColormap();
varLabels = {'y','React','Context'};
for m = 1:numel(muslces)
    ms = muslces(m);

    for v = 1:auc06visitsToPlot %y pre then y post
        %redefine all params since some may have changed
        %normalize by TMfast
        normalize = true;normCond = 'TMFast';
        normConStride = 40; normCondLate = true; normCondIgnoreEarly = 0; normCondIgnoreLate = 5;
        adaptCondLate = false; adaptCondIgnoreLate = 0;
        adaptCondOffsetStride = 150; %assuming matching protocol, stride 150 is TMMid, 151 and on is adaptation
        
        % first plot baseline
        fh=figure('Units','Normalized');
        rows = 4; cols = 6; %row: data, baseline, baseline removed data, baselined removed checkerboards; cols = Y (r,left), then react (r,l), context (r,l)
        %the data returned is of size samples (data points per stride) x sub x strides
        adaptCondStridesWindow = 1; 
        adaptStrideToIgnore = 7; %should try to get 159, which means ignore 150 offset + 8, then stride length = 1
        if v == 1
            [~,dataAda]=plotEMGtraces(expPre,{'TMMidThenAdapt'},ms,adaptCondLate,adaptCondStridesWindow,...
                normalize,normCond,adaptCondOffsetStride + adaptStrideToIgnore, adaptCondIgnoreLate,...
                normConStride, normCondLate, normCondIgnoreEarly, normCondIgnoreLate,...
                fh, [subplot(rows, cols,1),subplot(rows, cols,2)]);
            title('Data Pre Stride 159');
        elseif v == 2
            [~,dataAda]=plotEMGtraces(expPost,{'TMMidThenAdapt'},ms,adaptCondLate,adaptCondStridesWindow,...
                normalize,normCond,adaptCondOffsetStride + adaptStrideToIgnore, adaptCondIgnoreLate,...
                normConStride, normCondLate, normCondIgnoreEarly, normCondIgnoreLate,...
                fh, [subplot(rows, cols,1),subplot(rows, cols,2)]);
            title('Data Post Stride 159');
        end
                
        %row2 = baseline
        [~,~]=plotEMGtraces(expPre,{normCond},ms,normCondLate,normConStride,...
            normalize,normCond,normCondIgnoreEarly, normCondIgnoreLate,...
            normConStride, normCondLate, normCondIgnoreEarly, normCondIgnoreLate,...
            fh, [subplot(rows, cols,cols +1),subplot(rows, cols,cols +2)]);
        subplot(rows, cols,cols +1); 
        title('TMFast *visualizaton only of data used for Normalization, not used for bias removal ');
        
        %now plot reactive
        adaptCondStridesWindow = 4;
        adaptStrideToIgnore = 1; %should try to get 152:155, means ignore 151 (offset 150 + 1)
        [~,dataReact]=plotEMGtraces(expPre,{'TMMidThenAdapt'},ms,adaptCondLate,adaptCondStridesWindow,...
            normalize,normCond,adaptCondOffsetStride + adaptStrideToIgnore, adaptCondIgnoreLate,...
            normConStride, normCondLate, normCondIgnoreEarly, normCondIgnoreLate,...
            fh, [subplot(rows, cols, 3),subplot(rows, cols, 4)]);
        title('Reactive');subplot(rows, cols, 3);title('Reactive'); %do 2 titles for each subplot to be super clear
        
        %get TMBase, goal is 106:145, ignore 105
        [~,dataBasePre]=plotEMGtraces(expPre,{'TMMidThenAdapt'},ms,0,40,...
            normalize,normCond,105, 0,...
            normConStride, normCondLate, normCondIgnoreEarly, normCondIgnoreLate,...
            fh, [subplot(rows, cols, cols + 3),subplot(rows, cols, cols + 4)]);
        title('React (PreTMMid) Baseline');
        subplot(rows, cols, cols + 3);title('React (PreTMMid) Baseline'); %do 2 titles for each subplot to be super clear
        
        %now plot context
        %last 40 adapt excluding last 5
        adaptCondLate = true; adaptCondStridesWindow = 40; adaptCondIgnoreLate = 5;
        [~,dataContext]=plotEMGtraces(expPost,{'Adaptation'},ms,adaptCondLate,adaptCondStridesWindow,...
            normalize,normCond,[], adaptCondIgnoreLate,...
            normConStride, normCondLate, normCondIgnoreEarly, normCondIgnoreLate,...
            fh, [subplot(rows, cols, 5),subplot(rows, cols, 6)]);
        title('Context'); subplot(rows, cols, 5); title('Context');
        
        %get TMBase, goal is 106:145, ignore 105
        [~,dataBasePost]=plotEMGtraces(expPost,{'TMMidThenAdapt'},ms,0,40,...
            normalize,normCond,105, 0,...
            normConStride, normCondLate, normCondIgnoreEarly, normCondIgnoreLate,...
            fh, [subplot(rows, cols, cols + 5),subplot(rows, cols, cols + 6)]);
        title('Context (PostTMMid) Baseline'); subplot(rows, cols, cols + 5); title('Context (PostTMMid) Baseline');
        
        %row3, the difference
        leglabels = {'R','L'};
        for l = 1:2
            %unbiased y
            subplot(rows, cols, cols*2+l); 
            if v == 1
                curd = nanmean(squeeze(dataAda{l}),2) - nanmean(squeeze(dataBasePre{l}),2);
            elseif v == 2
                curd = nanmean(squeeze(dataAda{l}),2) - nanmean(squeeze(dataBasePost{l}),2);
            end
            plot(curd);
            ylabel([leglabels{l} ms{1}]);
            title('TMMidBaseRmd');
            %save the data that corresponds to the time courses for a
            %checkerboard (digitize to 12 sub intervals with 8 data points
            %each.
            checkerBoardData(m,l,1,:) = mean(reshape(curd,8,12),1,'omitnan');
    
            %unbiased react
            subplot(rows, cols, cols*2 + l + 2); 
            curd = nanmean(squeeze(dataReact{l}),2) - nanmean(squeeze(dataBasePre{l}),2);
            plot(curd);
            ylabel([leglabels{l} ms{1}]);
            title('Reactive TMMidBaseRmd');
            checkerBoardData(m,l,2,:) = mean(reshape(curd,8,12),1,'omitnan');
        
            %unbiased context
            subplot(rows, cols, cols*2 + l + 4); 
            curd = nanmean(squeeze(dataContext{l}),2) - nanmean(squeeze(dataBasePost{l}),2);
            plot(curd);
            ylabel([leglabels{l} ms{1}]);
            title('Context TMMidBaseRmd');
            checkerBoardData(m,l,3,:) = mean(reshape(curd,8,12),1,'omitnan');
        end
        linkaxes
        fs{m,v} = fh;
        curylim = ylim;
        if curylim(1) < maxYLim(1)
            maxYLim(1) = curylim(1);
        end
        if curylim(2) > maxYLim(2)
            maxYLim(2) = curylim(2);
        end
    
        for var = 1:3 %y, react, context
            for l = 1:2
                subplot(rows, cols, cols*3+l + 2*(var-1)); %row 4
                imagesc(reshape(checkerBoardData(m,l,var,:),1,[]));clim([-1 1]); %need to be row vector to work
                colormap(map);
                colorbar
                ylabel([leglabels{l} ms{1}]);
                title([varLabels{var} ' TMMidBaseRmd']);
            end
        end
    end
end

%% save the figure
if saveResAndFigure
    for m = 1:numel(ms)
        for v = 1:auc06visitsToPlot %pre (then post, figureMode 'all')
            figure(fs{m,v}); 
            ylim(maxYLim)
            set(fs{m,v},'renderer','painters')
            saveas(fs{m,v}, [resDir 'fitExample_AUC06' visitLabels{v} muslces{m}], 'fig')
            s = findobj('type','legend'); delete(s)
            saveas(fs{m,v}, [resDir 'fitExample_AUC06' visitLabels{v} muslces{m}], 'png')
            saveas(fs{m,v}, [resDir 'fitExample_AUC06' visitLabels{v} muslces{m}], 'epsc')
        end
    end
end

%% 
normalizedExp = dataAda{1} - nanmean(squeeze(dataBasePre{1}),2);
figure();subplot(2,1,1); 
plot(normalizedExp);
subplot(2,1,2);
normalizedExp = reshape(normalizedExp,8,[]);
normalizedExp = nanmean(normalizedExp,1);
plot(normalizedExp);

%%
diary off   