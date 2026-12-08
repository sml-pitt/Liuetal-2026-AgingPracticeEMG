% Plots waterfall figures for group x visit x muscle x epoch x subjects data.

%% Step 1. Set up path to load and save data Step1 + Load data + set up log
close all; clc
%TODO: plot also for unbiased data + bad MS removed data but with bad
%strides bc the regrsesors had bad strides, only the final 6-10 step
%extraction removed bad strides to extract only good strides (i.e., took
%maybe beyond 6-10 in some cases)

saveResAndFigure     = true;
%Need to load data before bad stride removal, because the regresson
%computation was done on data with all strides, then bad stride removal was
%performed after before extracting key epochs to feed into R
relevantPrePostYEp = 'EarlyChangeAdapt_{6-30}'; %prev V04 had'Adaptation_{6-10}';
removeBadStrides = false; 
removeBias = true;
loadRegData = true;
normMtd  = emgAnalysis.emgNormMethod.TMFast;
badMsRemoveMethod    = emgAnalysis.rmOutlierMtd.threeSD;
biasRmCond            = emgAnalysis.emgConsts.rmBiasTMBase;
loadBadMsRemovedData = true;
rmvBadStrides = false;

if ~exist('dataOAOrig','var')  %assume no variable defined, start from scartch define them
    clearvars -except saveResAndFigure startStride endStride condToGet removeBadStrides relevantPrePostYEp removeBias loadRegData normMtd badMsRemoveMethod biasRmCond loadBadMsRemovedData rmvBadStrides
    [OAIds, YAIds,~, dataOAOrig, dataYAOrig, resDirRmdBiasRoot, resDirBiasedRoot, biasRmCond, normMtd] = ...
        emgAnalysis.loadDataStartLog(true, 'plot-trace-overtime', ...
        saveResAndFigure, [], [], [],...
        loadRegData, normMtd, badMsRemoveMethod, biasRmCond, loadBadMsRemovedData, rmvBadStrides);
else
    clearvars -except saveResAndFigure OAIds YAIds dataOAOrig dataYAOrig startStride endStride condToGet removeBadStrides relevantPrePostYEp removeBias loadRegData normMtd badMsRemoveMethod biasRmCond loadBadMsRemovedData rmvBadStrides
    %if dataOA exists, assume the correct data is loaded (run this right after createRegBeta)
    %don't load again for speed.
    %don't take any output variables since they were set, skip them and
    %only get the resDir, calling the function to just start the log.
    [OAIds, YAIds,~, ~, ~, resDirRmdBiasRoot, resDirBiasedRoot, biasRmCond, normMtd] = ...
        emgAnalysis.loadDataStartLog(false, 'plot-trace-overtime',...
        saveResAndFigure, [], [], [],...
        loadRegData, normMtd, badMsRemoveMethod, biasRmCond, loadBadMsRemovedData, rmvBadStrides);
end

%the loaded data (raw EMG data doesn't have bias removed by default, we
%just have biased and unbiased betas and norms caclulated), so first remove
%bias.
if removeBias
    dataOABiased = dataOAOrig;
    dataYABiased = dataYAOrig;
    fds = fieldnames(dataOAOrig);
    for f=1:numel(fds)
        dataOAOrig.(fds{f}) = dataOABiased.(fds{f}).removeBias(biasRmCond);
        dataYAOrig.(fds{f}) = dataYABiased.(fds{f}).removeBias(biasRmCond);
    end
end

groupNameFormatted = emgAnalysis.emgConsts.groupNameFormatted;
visitNameFormatted = emgAnalysis.emgConsts.visitNameFormatted;

%Save the data to: X:\Shuqi\YANirsAutomaticityStudy\OAvsYAResults\Group_21YA_21OA\EMG\EMGV4_norm_cos_history\NormByTMFast\RmBiasTMBase\traceOverTime
% For now focus on bias moreved data plot because that's what the analysis is run on + that's the data that we are loading (by default load bias removed data) 
resDir = [resDirRmdBiasRoot filesep 'traceOverTime' filesep];
if saveResAndFigure && (~isfolder(resDir))
    mkdir(resDir)
end

%% Step 2. Extract Data
tic
fprintf('........Extracting data............\n');
%raw data is format muscle_s (e.g., fTA_s), normalized data in format
%NormsTA_s 1
normEMGPrefix=([strcat('Normf',emgAnalysis.emgConsts.yaMuscleOrder) strcat('Norms',emgAnalysis.emgConsts.yaMuscleOrder)]);

%all fast labels have alignment messed up. 
fastIdx = startsWith(normEMGPrefix,'Normf');
normEMGPrefix = strcat(normEMGPrefix,'_s');
[ep, lateAdaEp, earlyAdaEp,refEp,OGBaseEp,OGPostEarlyEp, TMPostEarlyEp] = ...
    emgAnalysis.emgRegressionHelper.getEpochs(emgAnalysis.emgConsts.studyIDYA, emgAnalysis.emgConsts.visitNumYA);
tmfastEp = ep{1}(strcmp(ep{1}.Properties.ObsNames,'TMFast_{Late}'),:);
epochNames = {};
%get TMFast as baseline, earlyAda, lateAda, posShort (could also add after
%reach break)
%then for practice, do TMFast, earlyAda each, SS each but in order, then
%posShort

data = cell(2,3); %groupx sessions
alldata = cell(2,3);
for gp = 1:2
    for v = 1:3
        if v == 1 || v == 3
            earlyAdaRefinedWindow = ep{v}(startsWith(ep{v}.Properties.ObsNames,'Adaptation') &...
                    (~endsWith(ep{v}.Properties.ObsNames,'SS}')) & ...
                    (~endsWith(ep{v}.Properties.ObsNames,'ea}')),:);
            relevantEps = [tmfastEp;earlyAdaRefinedWindow;
                earlyAdaEp{v};lateAdaEp{v};...
                ep{v}(strcmp(ep{v}.Properties.ObsNames,'PosShort_{ea}'),:);...
                ep{v}(strcmp(ep{v}.Properties.ObsNames,'PosShort_{la}'),:)];
            epochNames{v} = [{'TMFast'},...
                earlyAdaRefinedWindow.Properties.ObsNames',...
                {'EarlyAdapt(1:30)','LateAdapt(-40:end)','EarlyPosShort(2:6)',...
                'LatePosShort(-10:end)'}];
        else
            relevantEps = [tmfastEp;ep{v}(strcmp(ep{v}.Properties.ObsNames,'Adapt1_{Early}'),:);...
                ep{v}(strcmp(ep{v}.Properties.ObsNames,'Adapt1_{Late}'),:);...
                ep{v}(strcmp(ep{v}.Properties.ObsNames,'Adapt2_{Early}'),:);...
                ep{v}(strcmp(ep{v}.Properties.ObsNames,'Adapt2_{Late}'),:);...
                ep{v}(strcmp(ep{v}.Properties.ObsNames,'Adapt3_{Early}'),:);...
                ep{v}(strcmp(ep{v}.Properties.ObsNames,'Adapt3_{Late}'),:);...
                ep{v}(strcmp(ep{v}.Properties.ObsNames,'Adapt4_{Early}'),:);...
                ep{v}(strcmp(ep{v}.Properties.ObsNames,'Adapt4_{Late}'),:);...
                ep{v}(strcmp(ep{v}.Properties.ObsNames,'Adapt5_{Early}'),:);...
                ep{v}(strcmp(ep{v}.Properties.ObsNames,'Adapt5_{Late}'),:);...
                ep{v}(strcmp(ep{v}.Properties.ObsNames,'PosShort_{ea}'),:);...
                ep{v}(strcmp(ep{v}.Properties.ObsNames,'PosShort_{la}'),:)];
            epochNames{v} = {'TMFast','EarlyAdapt1(1:30)','LateAdapt1(-40:end)',...
                'EarlyAdapt2(1:30)','LateAdapt2(-40:end)',...
                'EarlyAdapt3(1:30)','LateAdapt3(-40:end)',...
                'EarlyAdapt4(1:30)','LateAdapt4(-40:end)',...
                'EarlyAdapt5(1:30)','LateAdapt5(-40:end)',...
                'EarlyPosShort(2:6)','LatePosShort(-10:end)'};
        end
        %labels is 12x20 (intervals x 20 muscles), dataE is 240x1x20 (240 labels x
        %1 epoch x 20 people), allData is a cell of epochs, each cell contains
        %40x240x20 (40 strides, 240 labels, and 20 people)  the dataE is summarized
        %over strides (using method defined in ep, often is nanmean)
        [data{gp,v},labels,alldata{gp,v}]=eval(['data' groupNameFormatted{gp} 'Orig.' , ...
            visitNameFormatted{v} ...
            '.getPrefixedEpochData(normEMGPrefix,relevantEps,true);']); %Padding with NaNs
        Np=size(labels,1);
        %now change dataE to 12x20x1x20 = intervals x muscles x epoch x subjects
        data{gp,v}=reshape(data{gp,v},Np,length(normEMGPrefix),size(data{gp,v},2),size(data{gp,v},3));
        %flip around interval to align all at HS of that side, by default
        %everything is lined up to slow HS so the fast side trace will look
        %odd.
        data{gp,v}(:,fastIdx,:,:)=fftshift(data{gp,v}(:,fastIdx,:,:),1); 
    end
end
%insert a fake row of nan in data{1,1} for AUC05V01 for easier manipulation
%later
data{1,1} = cat(4, data{1,1}(:,:, :, 1:4), nan(size(data{1,1},1:3)), data{1,1}(:, :, :, 5:end));
cellfun(@size, data, 'UniformOutput', false)
toc

% see content (size) of data
data

%% Step 3. plot_waterfall_figures.m
close all; clc
groupNamesFormatted = groupNameFormatted;
visitNamesFormatted = visitNameFormatted;
msNames = regexprep(regexprep(normEMGPrefix,'_s',''),'Norm','');

%
% Assumes:
%   data                - 2 x 3 cell array {group, visit}, each cell:
%                         [nIntervals x nMuscles x nEpochs x nSubjects]
%   groupNamesFormatted - 1 x 2 cell of strings, e.g. {'Control', 'Patient'}
%   visitNamesFormatted - 1 x 3 cell of strings, e.g. {'Pre', 'Post', 'Follow-up'}
%   msNames             - 1 x nMuscles cell of strings, e.g. {'TA', 'SOL', 'GM'}
%   epochNames          - 1 x nVisits cell array; each cell is a 1 x nEpochs
%                         cell of strings, e.g.:
%                         {{'Baseline','Early','Late'}, ...
%                          {'Baseline','Early','Late'}, ...
%                          {'Baseline','Early','Late'}}
%                         Epoch counts may differ across visits.

% %% ---- Demo data (remove/replace with your own variables) -----------------
% % Uncomment this block to test the script standalone.
% 
% % nIntervals = 50;
% % nMuscles   = 3;
% % nEpochs    = 3;
% % nSubjects  = 8;
% % nGroups    = 2;
% % nVisits    = 3;
% % 
% % data = cell(nGroups, nVisits);
% % rng(42);
% % for g = 1:nGroups
% %     for v = 1:nVisits
% %         base = randn(nIntervals, nMuscles, nEpochs, nSubjects) * 0.3;
% %         for ep = 1:nEpochs
% %             base(:, :, ep, :) = base(:, :, ep, :) + (ep - 1) * 0.4;
% %         end
% %         data{g, v} = base;
% %     end
% % end
% % groupNamesFormatted = {'Control', 'Patient'};
% % visitNamesFormatted = {'Pre', 'Post', 'Follow-up'};
% % msNames             = {'TA', 'SOL', 'GM'};
% % epochNames          = {{'Baseline','Early','Late'}, ...
% %                        {'Baseline','Early','Late'}, ...
% %                        {'Baseline','Early','Late'}};
% 
% %% -------------------------------------------------------------------------

resDirCur = [resDir filesep 'EarlyEvery5' filesep];
if saveResAndFigure && (~isfolder(resDirCur))
    mkdir(resDirCur);
end

[nGroups, nVisits] = size(data);
nMuscles   = size(data{1,1}, 2);
nSubjects  = size(data{1,1}, 4);
nIntervals = size(data{1,1}, 1);

% ---- Subject colours (consistent across ALL figures) ---------------------
% 'lines' gives perceptually distinct colours; swap for 'turbo', 'hsv', etc.
subjectCmap = lines(nSubjects);   % [nSubjects x 3] RGB

% Mean / SD appearance
meanColor = [0.10 0.10 0.10];    % near-black mean line
sdColor   = [0.55 0.55 0.55];    % grey SD fill

% ---- Global y-limits across ALL data ------------------------------------
allMin = inf;
allMax = -inf;
for g = 1:nGroups
    for v = 1:nVisits
        d = data{g, v};
        allMin = min(allMin, min(d(:)));
        allMax = max(allMax, max(d(:)));
    end
end
dataRange  = allMax - allMin;
yPad       = dataRange * 0.05;   % 5% padding per trace
globalYMin = allMin - yPad;
globalYMax = allMax + yPad;
traceSpan  = globalYMax - globalYMin;

% Vertical gap between successive epoch baselines (increase to space more)
epochSpacing = traceSpan * 1.15;

xVec = (1:nIntervals)';

% ---- Main loop -----------------------------------------------------------
for ms = 1:nMuscles
    for g = 1:nGroups

        allMin = inf;
        allMax = -inf;
        for v = 1:nVisits
            d = squeeze(data{g, v}(:, ms, :, :));
            allMin = min(allMin, min(d(:)));
            allMax = max(allMax, max(d(:)));
        end
        dataRange  = allMax - allMin;
        yPad       = dataRange * 0.05;   % 5% padding per trace
        globalYMin = allMin - yPad;
        globalYMax = allMax + yPad;
        traceSpan  = globalYMax - globalYMin;

        figTitle = sprintf('%s — %s', groupNamesFormatted{g}, msNames{ms});

        fig = figure('Name', figTitle, ...
                     'NumberTitle', 'off', ...
                     'Color', 'w', ...
                     'Units', 'normalized', ...
                     'OuterPosition', [0 0 1 1]);

        for v = 1:nVisits

            ax = subplot(1, nVisits, v);
            hold(ax, 'on');

            % Epoch names and count for this visit
            visEpochNames = epochNames{v};       % 1 x nEpochsV cell
            nEpochsV      = numel(visEpochNames);

            % Extract [nIntervals x nEpochs x nSubjects] for this muscle
            d = squeeze(data{g, v}(:, ms, :, :));
            % Guard: if nEpochsV == 1, squeeze collapses the epoch dim
            if nEpochsV == 1 && ndims(d) == 2
                d = reshape(d, nIntervals, 1, nSubjects);
            end

            % Pre-allocate ytick positions and labels
            yTickPos    = zeros(1, nEpochsV);
            yTickLabels = cell(1, nEpochsV);
            yOffset = 0;
            for epIdx = 1:nEpochsV
                % Epoch 1 at TOP (largest offset), epoch N at BOTTOM (0)
                % yOffset = (nEpochsV - epIdx) * epochSpacing;
                epochData = squeeze(d(:, epIdx, :)); % [nIntervals x nSubjects]

                % Individual subject traces — colour by subject index
                for s = 1:nSubjects
                    plot(ax, xVec, epochData(:, s) + yOffset, ...
                        'Color',     [subjectCmap(s, :), 0.55], ...
                        'LineWidth', 0.7);
                end
                if epIdx == 1
                    totalYMin = min(epochData,[],'all')-0.5;
                end
                
                % Mean ± SD
                mu = mean(epochData, 2,'omitnan');
                sd = std(epochData,  0, 2,'omitnan');

                xPatch = [xVec; flipud(xVec)];
                yPatch = [(mu + sd) + yOffset; ...
                          flipud((mu - sd) + yOffset)];
                fill(ax, xPatch, yPatch, sdColor, ...
                    'FaceAlpha', 0.30, 'EdgeColor', 'none');

                plot(ax, xVec, mu + yOffset, ...
                    'Color', meanColor, 'LineWidth', 1.8);

                % have the ytick lined up with the 1st data points of the
                % mean trace.
                yTickPos(epIdx)    = yOffset + mu(1);
                yTickLabels{epIdx} = visEpochNames{epIdx};
                % yOffset = yOffset+2*max(epochData,[],'all'); %hard code spacing is 2.
                yOffset = yOffset + max(abs(max(epochData,[],'all')),abs(min(epochData,[],'all')));

            end % epoch loop

            % ---- Axes formatting -----------------------------------------
            % totalYMin = 0; %globalYMin;
            totalYMax = yOffset+0.5;
            %globalYMax + (nEpochsV - 1) * epochSpacing;

                % 'YLim',          [totalYMin - epochSpacing * 0.1, ...
                                  % totalYMax + epochSpacing * 0.1], ...
                %                   'YTick',         yTickPos(end:-1:1), ...
                % 'YTickLabel',    yTickLabels(end:-1:1), ...
            set(ax, ...
                'YLim',          [totalYMin, ...
                                  totalYMax], ...
                'XLim',          [1, nIntervals], ...
                'YTick',         yTickPos, ...
                'YTickLabel',    yTickLabels, ...
                'Box',           'off', ...
                'FontSize',      9, ...
                'TickDir',       'out');  % hide tick marks; labels only
                %The plot plots from top to bottom (higher y-value to lower
                %y-value, so flip the ytick locations and labels
            xlabel(ax, 'IntervalWithinStride', 'FontSize', 10);
            title(ax, visitNamesFormatted{v}, ...
                'FontSize', 11, 'FontWeight', 'normal');

            hold(ax, 'off');
        end % visit loop

        % ---- Super-title -------------------------------------------------
        sgtitle(fig, figTitle, 'FontSize', 13, 'FontWeight', 'bold');

        % ---- Legend on last subplot (subjects + mean/SD) -----------------
        axLast = subplot(1, nVisits, nVisits);
        hold(axLast, 'on');

        lh = gobjects(nSubjects + 2, 1);
        ll = cell(nSubjects + 2, 1);

        for s = 1:nSubjects
            lh(s) = plot(NaN, NaN, ...
                'Color', [subjectCmap(s, :), 0.85], 'LineWidth', 1.5);
        end
        ll(1:s)  = eval([groupNameFormatted{g} 'Ids']);
        lh(nSubjects + 1) = patch(NaN, NaN, sdColor, ...
            'FaceAlpha', 0.30, 'EdgeColor', 'none');
        ll{nSubjects + 1}  = 'Mean \pm SD';

        lh(nSubjects + 2) = plot(NaN, NaN, ...
            'Color', meanColor, 'LineWidth', 2);
        ll{nSubjects + 2}  = 'Mean';

        legend(axLast, lh, ll, ...
            'Location',    'northeast', ...
            'Orientation', 'horizontal', ...
            'NumColumns',  1, ...
            'Box',         'off', ...
            'FontSize',    8);

        hold(axLast, 'off');

        if saveResAndFigure
            % fig
            set(gcf,'renderer','painters')
            saveas(fig,[resDirCur groupNameFormatted{g} '_' msNames{ms}]);
            saveas(fig,[resDirCur groupNameFormatted{g} '_' msNames{ms}],'png');
        end

    end % group loop
end % muscle loop

fprintf('Done. %d figure(s) created.\n', nGroups * nMuscles);

%% Step 4.1. Show a more compact version to plot: early/late of visit1 vs visit 3
resDirCur = [resDir filesep 'keyPrePostAda' filesep];
if saveResAndFigure && (~isfolder(resDirCur))
    mkdir(resDirCur)
end

%% Step 4.2. First get data for the smaller set of key epochs
dataKeyPrePost = cell(1,2);
preEpochIdx = [1,3,14]; 
fprintf('KeyEpochsToExtract from Pre: %s\n',strjoin(epochNames{1}(preEpochIdx)))
postEpochIdx = [3,14];
fprintf('KeyEpochsToExtract from Post: %s\n',strjoin(epochNames{3}(postEpochIdx)))

for gp = 1:2
    predata = data{gp,1};postdata = data{gp,3};
    %get relevant data and concatenate on dimension3 = epoch
    dataKeyPrePost{gp} = cat(3,predata(:,:,preEpochIdx,:),postdata(:,:,postEpochIdx,:)); 
end

%% Step 4.3. plot the smaller set of key epochs without the waterfall layout, each epoch can be its own figure for easier and cleaner visualization
close all; clc
syncYaxis = true; %link y axis
emgAnalysis.plotKeyEpochTraces(dataKeyPrePost, msNames, ...
    [strcat('Pre ',epochNames{1}(preEpochIdx)),strcat('Post ', epochNames{3}(postEpochIdx))], ...
    groupNamesFormatted, saveResAndFigure, resDirCur, syncYaxis,{'ep4-ep2','ep5-ep2'}); %plot additional contrast of 4-2 (

%% Step 5. Check if a new pattern was formed via adaptation by plotting baseline vs SS (day3)
%My intuition is that SS just returns to baseline
%Goal of this visual is to see if SS vs baseline differed, if they are
%means a new pattern was developed with ada

%5.1. Set up new saving folder
resDirCur = [resDir filesep 'baseVsSS' filesep];
if saveResAndFigure && (~isfolder(resDirCur))
    mkdir(resDirCur)
end

% Step 4.2. First get data for the smaller set of key epochs
dataKeyPrePost = cell(1,2); %per group
preEpochIdx = [1]; 
fprintf('KeyEpochsToExtract from Pre: %s\n',strjoin(epochNames{1}(preEpochIdx)))
postEpochIdx = [1,14];
fprintf('KeyEpochsToExtract from Post: %s\n',strjoin(epochNames{3}(postEpochIdx)))

for gp = 1:2
    predata = data{gp,1};postdata = data{gp,3};
    %get relevant data and concatenate on dimension3 = epoch
    dataKeyPrePost{gp} = cat(3,predata(:,:,preEpochIdx,:),postdata(:,:,postEpochIdx,:)); 
end

% Step 5.3. plot the smaller set of key epochs without the waterfall layout, each epoch can be its own figure for easier and cleaner visualization
close all; clc
plotGrpTogether = true;
for syncYaxis = 0:1  %link Y axis for the noncontrast columns per row, and link the contrast columns per row.
    if syncYaxis
        resDirCur = [resDir filesep 'baseVsSS' filesep 'linkY' filesep];
    else
        resDirCur = [resDir filesep 'baseVsSS' filesep];
    end
    if saveResAndFigure && (~isfolder(resDirCur))
        mkdir(resDirCur)
    end
    emgAnalysis.plotKeyEpochTraces(dataKeyPrePost, msNames, ...
        [strcat('Pre ',epochNames{1}(preEpochIdx)),strcat('Post ', epochNames{3}(postEpochIdx))], ...
        groupNamesFormatted, saveResAndFigure, resDirCur, syncYaxis,[], plotGrpTogether); %do not plot any contrast, but plot both age groups together in 1 figure.
end

%% Step 6.1. Plot the regresion component ypre, ypost vs x1,x2
%Goal of this visualization is to see 1) if there is truly low colinearity
% 2) if our fit value (betas) and R2 is resaonable (matching our intuition)

%6.1.1 Extract the data
% 1st reset new epochs, we need reactive (2-5), contextual (last 40) and each visit's pre 6-30
[ep, lateAdaEp, ~,~,~,~, ~] = ...
    emgAnalysis.emgRegressionHelper.getEpochs(emgAnalysis.emgConsts.studyIDYA, emgAnalysis.emgConsts.visitNumYA);
epochNames = cell(1,3);

data = cell(2,3); %group x sessions
for gp = 1:2
    for v = 1:3
        relevantEps = ep{v}(strcmp(ep{v}.Properties.ObsNames,relevantPrePostYEp),:); 
        if v == 1
            relevantEps= [relevantEps; ep{v}(strcmp(ep{v}.Properties.ObsNames,'Adaptation_{2-5}'),:)];
            epochNames{v} = {strrep(relevantPrePostYEp,'_',''),'Reactive(EarlyAda2:5)'}; %first name use epoch name but get rid of underline for easier visual on the figure
        elseif v == 3
            relevantEps= [relevantEps; ep{v}(strcmp(ep{v}.Properties.ObsNames,'Adaptation_{SS}'),:)];
            epochNames{v} = {strrep(relevantPrePostYEp,'_',''),'Contextual(LateAda-40:-5)'};
        end
        %add baseline
        relevantEps= [relevantEps; ep{v}(strcmp(ep{v}.Properties.ObsNames,'TMBase'),:);
             ep{v}(strcmp(ep{v}.Properties.ObsNames,'TMFast'),:);
              ep{v}(strcmp(ep{v}.Properties.ObsNames,'TMSlow'),:)];
        epochNames{v} = [epochNames{v},'TMBase','TMFast','TMSlow'];
        
        %labels is 12x20 (intervals x 20 muscles), dataE is 240x1x20 (240 labels x
        %1 epoch x 20 people), allData is a cell of epochs, each cell contains
        %40x240x20 (40 strides, 240 labels, and 20 people)  the dataE is summarized
        %over strides (using method defined in ep, often is nanmean)
        [data{gp,v},labels,~]=eval(['data' groupNameFormatted{gp} 'Orig.' , ...
            visitNameFormatted{v} ...
            '.getPrefixedEpochData(normEMGPrefix,relevantEps,true);']); %Padding with NaNs
        Np=size(labels,1);
        %now change dataE to 12x20x1x20 = intervals x muscles x epoch x subjects
        data{gp,v}=reshape(data{gp,v},Np,length(normEMGPrefix),size(data{gp,v},2),size(data{gp,v},3));
        %flip around interval to align all at HS of that side, by default
        %everything is lined up to slow HS so the fast side trace will look
        %odd.
        data{gp,v}(:,fastIdx,:,:)=fftshift(data{gp,v}(:,fastIdx,:,:),1); 
    end
end
% insert a fake row of nan in data{1,1} for AUC05V01 for easier manipulation
%later
data{1,1} = cat(4, data{1,1}(:,:, :, 1:4), nan(size(data{1,1},1:3)), data{1,1}(:, :, :, 5:end));
cellfun(@size, data, 'UniformOutput', false)
toc

%% 6.1.2 get relevant data and concatenate for 1 data per group with 4D data (interval x muscles x epoch x sub)
dataKeyPrePost = cell(1,2);  %reset the data variable
for gp = 1:2
    predata = data{gp,1}; postdata = data{gp,3};
    %get ypre, ypost, then reactive, contextual
    dataKeyPrePost{gp} = cat(3,predata(:,:,1,:),postdata(:,:,1,:),predata(:,:,2,:),postdata(:,:,2,:)); 
end
epochNamesCurr = [strcat('Pre ', epochNames{1}(1)),strcat('Post ', epochNames{3}(1)),epochNames{1}(2),epochNames{3}(2)];

% 6.1.3 Now plot it
%set up a new saving directory
close all; 
plotGrpTogether = true;
for syncYaxis = 0:1  %link Y axis for the noncontrast columns per row, and link the contrast columns per row.
    if syncYaxis
        resDirCur = [resDir filesep 'regressionTerms' filesep 'linkY' filesep];
    else
        resDirCur = [resDir filesep 'regressionTerms' filesep];
    end
    if saveResAndFigure && (~isfolder(resDirCur))
        mkdir(resDirCur)
    end
    emgAnalysis.plotKeyEpochTraces(dataKeyPrePost, msNames, ...
        epochNamesCurr, groupNamesFormatted, saveResAndFigure, resDirCur, ...
        syncYaxis,[], plotGrpTogether); %do not plot any contrast, but plot both age groups together in 1 figure.
end

% 6.1.3b Additional plot: overlay the two group MEAN traces (no per-subject
% lines) with a +/-1 SE shaded band, one panel per epoch (Pre y, Post y,
% Reactive, Contextual = 4 columns) and one row per muscle (5 muscles/figure
% -> 4 figures for 20 muscles). OA in #0B72B9, YA in #D75427; the SE band is
% a lighter tint of each group's color. Y-axis is linked per muscle row.
% Group order matches dataKeyPrePost: {1}=YA, {2}=OA, so colors map by row.
grpOverlayColors = [0.8431 0.3294 0.1529;    % YA  #D75427
                    0.0431 0.4471 0.7255];   % OA  #0B72B9
resDirOverlay = [resDir filesep 'regressionTerms' filesep 'grpOverlayMeanSE' filesep];
if saveResAndFigure && (~isfolder(resDirOverlay))
    mkdir(resDirOverlay)
end
emgAnalysis.plotKeyEpochTracesGrpOverlay(dataKeyPrePost, msNames, ...
    epochNamesCurr, groupNamesFormatted, saveResAndFigure, resDirOverlay, ...
    true, grpOverlayColors); %syncYAxis=true: link per-muscle across the 4 epochs

% 6.1.3c Heatmap summary of the same data.
% One figure, 8 columns = nGroups(2) x nEpochs(4): OA occupies the first 4
% columns, YA the last 4; within each group the columns are ypre, ypost,
% reactive, contextual (epochNamesCurr order). Each heatmap is 20 muscle rows
% (top row = msNames{1}) x 12 interval columns, colored by the group mean
% across subjects. Color style via emgRegressionHelper.setupCheckerBoardColor.
% data order is {1}=YA, {2}=OA, so pass groupOrder [2 1] to put OA first.
resDirHeat = [resDir filesep 'regressionTerms' filesep 'grpEpochHeatmap' filesep];
if saveResAndFigure && (~isfolder(resDirHeat))
    mkdir(resDirHeat)
end
%reorder this to do fast on top from proximal to distal
msNamesProx2Dis = msNames([10:-1:1,20:-1:11]);
%reorganize the data to also be in this order.
dataKeyPrePostProx2Dis = dataKeyPrePost; %cell array of group, within each cell is 12x20x4x21 double for 12 intervals, 20 muscles, 4 epoch, 21 subjects.
for i = 1:numel(dataKeyPrePostProx2Dis)
    dataKeyPrePostProx2Dis{i} = dataKeyPrePostProx2Dis{i}(:,[10:-1:1,20:-1:11],:,:); %reorder the muscle dimension
end
emgAnalysis.plotKeyEpochTracesHeatmap(dataKeyPrePostProx2Dis, msNamesProx2Dis, ...
    epochNamesCurr, groupNamesFormatted, saveResAndFigure, resDirHeat, [2 1]);

%% Step 6.2. Compare key regressors, y, and baseline to determine appropriate baseline to remove 
%A good baseline should have sufficient activation, not purely noise, in
%similar magnitude of the regressor and the ys.

%6.2.1. get relevant data and concatenate for 1 data per group with 4D data (interval x muscles x epoch x sub)
dataKeyPrePost = cell(1,2);  %reset the data variable
for gp = 1:2
    predata = data{gp,1}; postdata = data{gp,3};
    %get reactive, contextual, ypre, ypost, then TMfast,mid,slow pre, then
    %post
    dataKeyPrePost{gp} = cat(3,predata(:,:,2,:),postdata(:,:,2,:),...
        predata(:,:,1,:),postdata(:,:,1,:),...
        predata(:,:,3:end,:),postdata(:,:,3:end,:)); 
end
epochNamesCur = [epochNames{1}(2),epochNames{3}(2),...
    strcat('Pre ', epochNames{1}(1)),strcat('Post ', epochNames{3}(1)),...
    strcat('Pre ', epochNames{1}(3:end)),strcat('Post ', epochNames{3}(3:end))];

% 6.3 Now plot it
%set up a new saving directory
close all;
plotGrpTogether = false;
for syncYaxis = 0:1  %link Y axis to see if baseline's signal is sufficiently activated
    %Goal of baseline removal is to remove any between visits difference or
    %individual biases that exist within the person (we are removing a
    %signal we do not care about, or a "noise", which should be << the
    %signal we do care about (regressors, and ys)
    % (we don't want a baseline that's noisy and the noise is the same
    % magnitude as the signal (regressors, and ys)
    if syncYaxis
        resDirCur = [resDir filesep 'regressionTermsWithBaseline' filesep 'linkY' filesep];
    else
        resDirCur = [resDir filesep 'regressionTermsWithBaseline' filesep];
    end
    if saveResAndFigure && (~isfolder(resDirCur))
        mkdir(resDirCur)
    end
    emgAnalysis.plotKeyEpochTraces(dataKeyPrePost, msNames, ...
        epochNamesCur, groupNamesFormatted, saveResAndFigure, resDirCur, ...
        syncYaxis,[], plotGrpTogether); %do not plot any contrast, but plot both age groups together in 1 figure.
end

%% Step 7. Plot the key contrast for main effect of group, session and interaction
% Goal of this is to see if we can visually see any main effects without
% separating them into components (beta regressors)

%7.1 Extract the data
% 1st reset new epochs, we need reactive (2-5), contextual (last 40) and each visit's pre 6-30
[ep, lateAdaEp, ~,~,~,~, ~] = ...
    emgAnalysis.emgRegressionHelper.getEpochs(emgAnalysis.emgConsts.studyIDYA, emgAnalysis.emgConsts.visitNumYA);
epochNames = {};

data = cell(2,3); %group x sessions
for gp = 1:2
    for v = [1,3]
        relevantEps = ep{v}(strcmp(ep{v}.Properties.ObsNames,relevantPrePostYEp),:);
        epochNames{v} = strrep(relevantPrePostYEp,'_','');

        %labels is 12x20 (intervals x 20 muscles), dataE is 240x1x20 (240 labels x
        %1 epoch x 20 people), allData is a cell of epochs, each cell contains
        %40x240x20 (40 strides, 240 labels, and 20 people)  the dataE is summarized
        %over strides (using method defined in ep, often is nanmean)
        [data{gp,v},labels,~]=eval(['data' groupNameFormatted{gp} 'Orig.' , ...
            visitNameFormatted{v} ...
            '.getPrefixedEpochData(normEMGPrefix,relevantEps,true);']); %Padding with NaNs
        Np=size(labels,1);
        %now change dataE to 12x20x1x20 = intervals x muscles x epoch x subjects
        data{gp,v}=reshape(data{gp,v},Np,length(normEMGPrefix),size(data{gp,v},2),size(data{gp,v},3));
        %flip around interval to align all at HS of that side, by default
        %everything is lined up to slow HS so the fast side trace will look
        %odd.
        data{gp,v}(:,fastIdx,:,:)=fftshift(data{gp,v}(:,fastIdx,:,:),1); 
    end
end
% insert a fake row of nan in data{1,1} for AUC05V01 for easier manipulation
%later
data{1,1} = cat(4, data{1,1}(:,:, :, 1:4), nan(size(data{1,1},1:3)), data{1,1}(:, :, :, 5:end));
cellfun(@size, data, 'UniformOutput', false)
toc

% 7.2 get relevant data and concatenate for 1 data per group with 4D data (interval x muscles x epoch x sub)
%get data in 1 group format which contains:
% Column1: (OA post-pre) - (YA post -pre), 
% Column 2-3 post-pre per group, for session effect
% Column 4-5 per session, OA-YA for group effect
predataYA = data{1,1}; postdataYA = data{1,3};
predataOA = data{2,1}; postdataOA = data{2,3};

%put all contrast goether into 1 group only {1}
dataKeyPrePost = cell(1,1); %reset data variable, 1 grp only
dataKeyPrePost{1} = cat(3,(postdataOA - predataOA) - (postdataYA - predataYA), ...
    postdataOA - predataOA, postdataYA - predataYA, predataOA - predataYA, postdataOA - postdataYA); 

epochNames = {'Interaction((OA post-pre) - (YA post -pre))','Session OApost-OApre','Session YApost-YAPre',...
    'Grp OApre-YApre','Grp OApost-YApost'};

% 7.3 Now plot it
%set up a new saving directory
close all; clc
plotGrpTogether = false; %only one group
for syncYaxis = 0  %link Y axis for the noncontrast columns per row, and link the contrast columns per row.
    if syncYaxis
        resDirCur = [resDir filesep 'anovaEffectContrast' filesep 'linkY' filesep];
    else
        resDirCur = [resDir filesep 'anovaEffectContrast' filesep];
    end
    if saveResAndFigure && (~isfolder(resDirCur))
        mkdir(resDirCur)
    end
    %provide a new group name to be used in the title
    emgAnalysis.plotKeyEpochTraces(dataKeyPrePost, msNames, ...
        epochNames, {'2wayAnovaContrast'}, saveResAndFigure, resDirCur, ...
        syncYaxis,[], plotGrpTogether); %do not plot any contrast, but plot both age groups together in 1 figure.
end

%% Step 8. Count smallest interval size (fastest adapting muscles) greater than stride 2-5 (reactive component).
%row: msNames; Column: YAFast, YASlow, OAFast, OAslow; 
%Focus on Day1 only, each cell is per window start, ned, next window start,
%end, etc. Meaning odd index is start and even index is end; numel/2 = # of
%unique window set
%The max per group shows you at what stride they are still different from
%SS (max is 50 which is the windows we looked at, 50 = even at 50 still not fully adapted, < 50 = adapted and
%reached SS before 50)
adaptingWindows = {[2,5],[1,20,21,35],[2,5,6,10],[1,40,41,50];...
    [2,5,6,30,31,35,36,50],[2,5,6,10,11,50],[2,20,21,45,46,50],[2,50];...
    [2,5,6,25,26,45,45,50],[2,5,6,2,25,50],[2,5,6,20,21,50],[2,5,6,35,36,50];...
    [2,5,6,30,31,50],[2,5,6,15,16,30,31,50],[2,5,6,20,21,50],[1,50];...
    [2,50],[2,5,6,20,21,45,46,50],[2,5,6,20,21,40],[2,5,6,15,16,25,16,45,46,50];...
    [2,5,6,40],[2,30],[2,40],[2,50];...
    [2,5,6,40],[2,15],[1,10,11,25],[2,50];...
    [2,5],[nan],[2,10],[2,50];...
    [nan],[nan],[nan],[2,50];...
    [1,5],[2,30],[2,5],[2,30];...
    };

%look at the window ending size only, to see smallest ending window data
%points that is not 2-5
minPerWindow = cellfun(@(x) findMinEndSize(x), adaptingWindows,'UniformOutput',false);
minPerWindowValid = cell2mat(minPerWindow(~cellfun(@isempty, minPerWindow)));
f = figure(); subplot(1,2,1);histogram(minPerWindowValid); 
title('Ending Size Distribution'); ylabel('Count'); xlabel('Min Window Size with Fast Dynamics (with distinct EMG patterns)')
subplot(1,2,2); plot(minPerWindowValid,'.');
ylabel('Min Ending Size > 5 per valid window'); xlabel('window index')
fprintf('Average max window size >5 is %.2f and median is %d.\n',mean(minPerWindowValid),median(minPerWindowValid));

if saveResAndFigure
    set(gcf,'renderer','painters')
    saveas(f,[resDir 'minStridesNeededToCaptureFastestDynamics']);
    saveas(f,[resDir 'minStridesNeededToCaptureFastestDynamics'],'png');
end

function mins = findMinEndSize(x)
    %return the smallest ending location > 5
    evenLoc = false(1,numel(x));
    evenLoc(2:2:end) = true;
    mins = min(x(x>5 & evenLoc)); 
end

%Result: most popular choice is 50, smallest choice is 10, mean in 30
%The best choice should be the min to capture most dynamics without averaging
%(smoothing out the transient fast changes) and also capture the feature
% of slow adapting muscle. But 6-10 is very small window
% with very few strides (which could be noisy).
%The max is due to window size that I examined in the previous step, and the average is likely
%also linked to window size that I examined in previous step.

%% Step 8.2 this gives a hint of the speed of adaptation per muscle (smaller values
%means faster they reached SS)
maxPerWindow = cellfun(@(x) max(x(x>5)), adaptingWindows,'UniformOutput',false);
maxPerWindow(cellfun(@isempty, maxPerWindow)) = {nan};
maxPerWindow = cell2mat(maxPerWindow);
maxPerWindowByLeg = [maxPerWindow(:,[1,3]);maxPerWindow(:,[2,4])];

f = figure(); hold on;
maxByLeg = [mean(maxPerWindow(:,[1,3]),2,'omitnan'),mean(maxPerWindow(:,[2,4]),2,'omitnan')]
bar(maxByLeg);
xticks(1:10)
xticklabels(emgAnalysis.emgConsts.yaMuscleOrder); 
offset = 0.25;
plot([1:10]-offset, maxPerWindow(:,[1,3]),'.','MarkerSize',20);
plot([1:10]+offset, maxPerWindow(:,[2,4]),'.','MarkerSize',20);
legend({'Mean fast','Mean slow','YA fast','OA fast','YA slow','OA slow'})
ylabel('Max Window Still Differed from SS\n (larger = slower adapting)')
title('Max Window Still Differed from SS (max possible =50 means still changing up to 50)')

if saveResAndFigure
    set(gcf,'renderer','painters')
    saveas(f,[resDir 'adaptSpeed(qualitative)byMuscle=maxStridesStillShowAdaptation']);
    saveas(f,[resDir 'adaptSpeed(qualitative)byMuscle=maxStridesStillShowAdaptation'],'png');
end

%Result: lower leg calf is slowe adapting for all groups and all sides
% TA fast side is fast adapting (or not adapting), TA slow side is slow adapting.
% Upper leg is faster adapting except for slow VM/VL but caveat is lots of
% missing data.
% fast/slow difference in TA and VM, but overall lower vs upper is
% different at adapting speed.

%%
diary off   