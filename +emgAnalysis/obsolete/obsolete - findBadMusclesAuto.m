%Using an automated way to identify bad muscles to remove.
%Do this on normalized data and we will focus on per muscle norm that is
%too low or too high using either 1) outlier removal via quartile, or 2)
%some hard threshold..

% tricky to do stride by stride and save the data because of the alignment
% (some participants may have more or less data per condition)
%either 1) align first, 2) remove by strides and save the removed data and
%work on those data moving forward,
%or OPTION2. try to get all the data, compute a rejection range

%Try OPTION2 for now.


%% 1st try to remove data that has too small variance (suggesting flat signal) + remove unrealistic SD using 3SD to be the most conservative
tic
dataOA = dataOAOrig;
dataYA = dataYAOrig;

removeBySD= false;
removeByRange = true;
removeByMean = true;

[dataYA, dataOA, rmStatsTable,rmStatsBySub,rmStatsBySubInAdaptBase,excessiveRemoval,excessiveRemovalAdaptBase] =...
    emgAnalysis.aiFindBadMuscleHelper.removeBadMsData(dataYA, dataOA, ...
                normalizedNormParams, normalizedEMGPrefix,removeBySD,removeByRange,removeByMean,groupNameFormatted,...
                visitNameFormatted,msName,OAIds, YAIds,rangeThresholdLByMs,rangeThresholdUByMs,sdThresholdLByMs,sdThresholdUByMs,...
                meanThresholdAllL,meanThresholdAllU,meanThresholdLByMs,meanThresholdUByMs);

% Plot removal stats
f = emgAnalysis.aiFindBadMuscleHelper.plotRemovalRatio(rmStatsBySub,rmStatsBySubInAdaptBase,rmStatsTable,msName,groupNameFormatted,visitNameFormatted,outlierMethod);
if saveResAndFigure
    figure(f(1));
    set(gcf,'renderer','painters')
    saveas(f(1),[resDir 'emgPercent_removalRatio_all_afterRangeMean'])
    saveas(f(1),[resDir 'emgPercent_removalRatio_all_afterRangeMean'],'png')
    figure(f(2));
    set(gcf,'renderer','painters')
    saveas(f(2),[resDir 'emgPercent_removalRatio_adaptBaseOnly_afterRangeMean'])
    saveas(f(2),[resDir 'emgPercent_removalRatio_adaptBaseOnly_afterRangeMean'],'png')

    save([resDir 'rmStats_rmvRangeMean'],'rmStatsTable','rmStatsBySub','rmStatsBySubInAdaptBase')
end

%% Look at after removal distribution
[f]=emgAnalysis.aiFindBadMuscleHelper.getOutlierThreFromDataDistribution(cellfun(@(x) x.adaptData,...
    {dataOA.Pre, dataOA.Practice,dataOA.Post,...
    dataYA.Pre, dataYA.Practice,dataYA.Post},'UniformOutput',false), ...
    normalizedEMGPrefix,outlierMethod, msName,'rmdRangeMean');

if saveResAndFigure
    set(gcf,'renderer','painters')
    saveas(f,[resDir 'emgPercentUnit_SD_Range_Mean_afterRmvRangeMean'])
    saveas(f,[resDir 'emgPercentUnit_SD_Range_Mean_afterRmvRangeMean'],'png')
end

%% Focus on Pre/Post and look at subject x muscle removal ratio


%% Now look at removal examples to see if they are reasonabel

numExmp = 3;
% Flatten the array into a 1D vector
flatRmStats = rmStatsBySubInAdaptBase(:,:,:,:,3);
flatRmStats = flatRmStats(:);
[sortedVals, linearIdx] = maxk(flatRmStats, numExmp);  % maxk finds the K largest (R2017b+)
% Convert linear indices to subscript indices (5 outputs for 5 dimensions)
[i1, i2, i3, i4] = ind2sub(size(rmStatsBySubInAdaptBase,1:4), linearIdx);
% Display results
for k = 2%:numExmp
    %in size: grp x visits x sub x muscles
    fprintf('Element %d: Value = %f, Index = (%d, %d, %d, %d)\n', ...
        k, sortedVals(k), i1(k), i2(k), i3(k), i4(k));
    [fh1,data1] = emgAnalysis.aiFindBadMuscleHelper.plotExample(dataYAOrig, dataOAOrig, rmStatsBySubInAdaptBase, msName,...
        msName{i4(k)}, i1(k),i2(k),i4(k), i3(k), groupNameFormatted,visitNameFormatted,OAIds, YAIds);
    [fh2,data2] = emgAnalysis.aiFindBadMuscleHelper.plotExample(dataYA, dataOA, rmStatsBySubInAdaptBase, msName,...
        msName{i4(k)}, i1(k),i2(k),i4(k), i3(k), groupNameFormatted,visitNameFormatted,OAIds, YAIds);
end

%TODO: this is not working

%% Next remove unreliastic range (too small or too large).
removeBySD= true;
removeByRange = true;

[dataYA, dataOA, rmStatsTable_afterSDRange,rmStatsBySub_afterSDRange,rmStatsBySubInAdaptBase_afterSDRange,~,~] =...
    emgAnalysis.aiFindBadMuscleHelper.removeBadMsData(dataYA, dataOA, ...
                normalizedNormParams, normalizedEMGPrefix,removeBySD,removeByRange,groupNameFormatted,...
                visitNameFormatted,msName,OAIds, YAIds,rangeThresholdLByMs,rangeThresholdUByMs,sdThresholdLByMs,sdThresholdUByMs);

% Plot removal stats
% f = emgAnalysis.aiFindBadMuscleHelper.plotRemovalRatio(rmStatsBySub,rmStatsBySubInAdaptBase,rmStatsTable,msName,groupNameFormatted,visitNameFormatted,outlierMethod);
if saveResAndFigure
    %TODO: could save f
end

%look at after removal distribution
[f]=emgAnalysis.aiFindBadMuscleHelper.getOutlierThreFromDataDistribution(cellfun(@(x) x.adaptData,...
    {dataOA.Pre, dataOA.Practice,dataOA.Post,...
    dataYA.Pre, dataYA.Practice,dataYA.Post},'UniformOutput',false), ...
    normalizedEMGPrefix,outlierMethod, msName,'rmdSDrmdRange');

%% Let's use the median, remove range outside of 3MAD in norm, report removal stats, plot 
% Then remove var  0, then plot the norm figure total vs per muscle
dataOA = dataOAOrig;
dataYA = dataYAOrig;


% Plot removal stats
f = emgAnalysis.aiFindBadMuscleHelper.plotRemovalRatio(rmStatsBySub,rmStatsBySubInAdaptBase,rmStatsTable,msName,groupNameFormatted,visitNameFormatted)
if saveResAndFigure
    %TODO: could save f
end

%Result: This step will take care of values with large SD, the only remaining ones
%are the strides with close to 0 SD.

%% Recompute norms after removal
fprintf('Recompuing norms for common muscles aftering remoing bad muscles');
%the overall norm needs to be recomputed for both groups
dataOA = emgAnalysis.recalculateCommonMuscleNorms(dataOA, strcat(emgAnalysis.emgConsts.commonMuscles,'_s'));
dataYA = emgAnalysis.recalculateCommonMuscleNorms(dataYA, strcat(emgAnalysis.emgConsts.commonMuscles,'_s'));

%% Check if this step alreayd helps with SD outliers
tic
adaptData=cellfun(@(x) x.adaptData,{dataOA.Pre, dataOA.Practice,dataOA.Post,...
    dataYA.Pre, dataYA.Practice,dataYA.Post},'UniformOutput',false); 
varsByLabel = []; %strides x labels variance per stride
for i = 1:numel(adaptData)
    for j = 1:numel(adaptData{i})
        temp = adaptData{i}{j}.removeBadStrides;
        curvar = [];
            for p = 1:numel(normalizedEMGPrefix)
                paramCol = startsWith(temp.data.labels,normalizedEMGPrefix{p}) & (~contains(temp.data.labels,'L2norm'));
                curdata = temp.data.Data(:,paramCol); %strides x labels
                %if current norm is nan, nan this stride data
                paramCol = startsWith(temp.data.labels,normalizedEMGPrefix{p}) & (endsWith(temp.data.labels,'L2normPercentUnit'));
                nanrows = isnan(temp.data.Data(:,paramCol));
                curdata(nanrows,:) = nan; %manually nan the raw data too
                curvar(:,p) = nanvar(curdata,0,2); %variance over subintervals per strides
                clear curdata
            end
        varsByLabel = [varsByLabel;curvar]; %append by row (var per stride, col = muscles)
        if any(curvar == 0)
            fprintf('\n found var = 0, group %d sub %d',i,j);
        end
        clear curvar
    end
end
toc

figure(); boxplot(varsByLabel); title('SD across all data after outlier norm removal.')

%% Plot a few example high removal cases, show the orig data over time.
%sglu post OA, sVL YA pre; fVM young pre, fLG young post.
msExamples = {'sGLU','sVL','fVM','fLG'};
grpExamples = [2,1,1,1];
visitExamples = [3,1,1,3];
for ex = 1:numel(grpExamples)
    mIdx = ismember(msName,msExamples{ex});
    [m,i] = max(squeeze(rmStatsBySubInAdaptBase(grpExamples(ex),visitExamples(ex),:,mIdx,3)));
          
    fprintf('Max val: %.2f \n',m)
    fh = emgAnalysis.aiFindBadMuscleHelper.plotExample(dataYAOrig, dataOAOrig, rmStatsBySubInAdaptBase, msName,...
        msExamples{ex}, grpExamples(ex),visitExamples(ex), mIdx, i ,groupNameFormatted,visitNameFormatted,OAIds, YAIds);
    if saveResAndFigure
        %TODO
    end
end

%Result: median removal will remove data that seems ok. The removal should
%focus on: flat (no activaiton), or loose sensor (super high and irregular
%activation)

%%


%% Now plot the EMGNorm after removal
emgAnalysis.aiFindBadMuscleHelper.plotEMGNorm(dataOA, dataYA,normalizedNormParams,saveResAndFigure,['rmdNormOutlier_' char(outlierMethod)]);
%Compared to before
emgAnalysis.aiFindBadMuscleHelper.plotEMGNorm(dataOAOrig, dataYAOrig,normalizedNormParams,saveResAndFigure,['rmdNormOutlier_none']);

%% Now remove additional outlier with min variance

%% plot
% %% --- Setup ---
% % Assumes your data matrix is called 'data' with size [N x 20]
% % Replace with your actual variable name
% % data = your_N_by_20_matrix;
% 
% numLabels = length(labels);
% 
% % Preallocate
% lowerBound_perLabel = nan(1, numLabels);
% upperBound_perLabel = nan(1, numLabels);
% center_perLabel     = nan(1, numLabels);
% 
% % ── 1. Per-Label Cutoffs ─────────────────────────────────────────────────────
% % isoutlier operates column-wise by default
% % Returns: TF (logical), lower bound, upper bound, center (median)
% 
% for col = 1:numLabels
%     [~, lo, hi, ctr] = isoutlier(data(:, col), 'quartiles');
%     lowerBound_perLabel(col) = lo;
%     upperBound_perLabel(col) = hi;
%     center_perLabel(col)     = ctr;
% end
% 
% % Display as a table for readability
% labelNames = compose("Label_%02d", 1:numLabels)';
% T_perLabel = table(labelNames, lowerBound_perLabel', upperBound_perLabel', center_perLabel', ...
%     'VariableNames', {'Label', 'LowerCutoff', 'UpperCutoff', 'Center_Median'});
% disp('=== Per-Label Quartile Cutoffs ===');
% disp(T_perLabel);
% 
% % ── 2. All-Data-Together Cutoffs ─────────────────────────────────────────────
% % Flatten the entire matrix into a single vector so isoutlier
% % computes one global threshold across all N*20 values
% 
% dataFlat = data(:);  % N*20 x 1 vector
% 
% [~, lowerBound_global, upperBound_global, center_global] = ...
%     isoutlier(dataFlat, 'quartiles');
% 
% fprintf('\n=== Global Cutoffs (All Data Combined) ===\n');
% fprintf('  Center  (Median) : %.4f\n', center_global);
% fprintf('  Lower Cutoff     : %.4f\n', lowerBound_global);
% fprintf('  Upper Cutoff     : %.4f\n', upperBound_global);
% 
% %%
% % ── Setup ────────────────────────────────────────────────────────────────────
% % Assumes: data is [N x 20]
% numLabels = length(labels);
% 
% % ── 1. Compute Outlier Flags ─────────────────────────────────────────────────
% 
% % Per-label: column-wise
% isOut_perLabel = false(size(data));
% for col = 1:numLabels
%     isOut_perLabel(:, col) = isoutlier(data(:, col), 'quartiles');
% end
% 
% % Global: flatten all data, then reshape back
% tf_flat      = isoutlier(data(:), 'quartiles');
% isOut_global = reshape(tf_flat, size(data));
% 
% % Categorize each point (mutually exclusive for clean legend)
% onlyPerLabel = isOut_perLabel & ~isOut_global;   % red circle ●
% onlyGlobal   = isOut_global   & ~isOut_perLabel; % blue diamond ◆
% bothOutlier  = isOut_perLabel &  isOut_global;   % magenta star ★
% 
% % ── 2. Plot ──────────────────────────────────────────────────────────────────
% figure('Color', 'w', 'Position', [100 100 1200 480]);
% 
% % Draw boxplot — suppress its own outlier markers with 'Symbol',''
% boxplot(data, ...
%     'Symbol',       '',   ...  % hide default outlier marks
%     'Colors',       'k',  ...
%     'MedianStyle',  'line', ...
%     'Widths',       0.5);
% 
% hold on;
% 
% % Style definitions
% sz = 55;  % marker size
% perLabelColor  = [0.85  0.15  0.15];  % vivid red
% globalColor    = [0.08  0.38  0.85];  % strong blue
% bothColor      = [0.75  0.00  0.75];  % magenta
% 
% % Overlay outliers per column
% for col = 1:numLabels
%     jitter = 0.12;  % tiny horizontal jitter to avoid overlap
% 
%     % ● Per-label only
%     y = data(onlyPerLabel(:, col), col);
%     if ~isempty(y)
%         xv = col + (rand(size(y)) - 0.5) * jitter;
%         scatter(xv, y, sz, perLabelColor, 'o', ...
%             'LineWidth', 1.8, 'HandleVisibility', 'off');
%     end
% 
%     % ◆ Global only
%     y = data(onlyGlobal(:, col), col);
%     if ~isempty(y)
%         xv = col + (rand(size(y)) - 0.5) * jitter;
%         scatter(xv, y, sz, globalColor, 'd', ...
%             'LineWidth', 1.8, 'HandleVisibility', 'off');
%     end
% 
%     % ★ Both
%     y = data(bothOutlier(:, col), col);
%     if ~isempty(y)
%         xv = col + (rand(size(y)) - 0.5) * jitter;
%         scatter(xv, y, sz * 1.5, bothColor, 'p', ...  % pentagram star
%             'LineWidth', 1.8, 'HandleVisibility', 'off');
%     end
% end
% 
% % ── 3. Legend (dummy handles) ────────────────────────────────────────────────
% h1 = scatter(nan, nan, sz,        perLabelColor, 'o', 'LineWidth', 1.8);
% h2 = scatter(nan, nan, sz,        globalColor,   'd', 'LineWidth', 1.8);
% h3 = scatter(nan, nan, sz * 1.5,  bothColor,     'p', 'LineWidth', 1.8);
% 
% legend([h1 h2 h3], ...
%     'Per-label outlier only (IQR per column)', ...
%     'Global outlier only (IQR across all data)', ...
%     'Both (per-label AND global)', ...
%     'Location', 'northwest', ...
%     'FontSize', 9);
% 
% % ── 4. Formatting ────────────────────────────────────────────────────────────
% xlabel('Label', 'FontSize', 11);
% ylabel('Value', 'FontSize', 11);
% title('Boxplots with Quartile Outliers by Detection Method', ...
%     'FontSize', 13, 'FontWeight', 'bold');
% 
% xticks(1:numLabels);
% xticklabels(labels);
% xtickangle(45);
% 
% grid on;
% set(gca, 'GridAlpha', 0.25, 'Box', 'off', 'TickDir', 'out');
% hold off;

%%
% close all; clc

%% local functions


diary off
