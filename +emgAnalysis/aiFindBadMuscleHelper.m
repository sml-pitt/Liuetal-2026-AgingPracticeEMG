classdef aiFindBadMuscleHelper
    methods(Static)
        
        function [dataYA, dataOA,rmStatsTable,rmStatsBySub,rmStatsBySubInAdaptBase]=removeBadMsFromNorm(...
                dataYA, dataOA,normalizedNormParams,groupNameFormatted,visitNameFormatted, ...
                OAIds, YAIds, normThresholdLAll,normThresholdUAll, msName)
            %REMOVEBADMSFROMNORM Flag and NaN-out strides whose EMG L2-norm falls
            %outside a single, dataset-wide [normThresholdLAll, normThresholdUAll]
            %band, then set the corresponding raw and normalized samples to NaN in
            %place so recomputation of parameters downstream is unaffected.
            %
            % Examples:
            % [dataYA, dataOA, rmStatsTable, rmStatsBySub, rmStatsBySubInAdaptBase] = ...
            %   aiFindBadMuscleHelper.removeBadMsFromNorm(dataYA, dataOA, normalizedNormParams, ...
            %   {'YA','OA'}, {'Pre','Practice','Post'}, OAIds, YAIds, -5, 10, msName)
            %
            % [OUTPUTARGS]
            %   - dataYA: input dataYA struct with outlier strides NaN'd out in
            %       data.Data for the raw, norm-raw, and norm-percent columns.
            %   - dataOA: same as dataYA, but for the OA group.
            %   - rmStatsTable: table of removal counts/ratios per muscle (rows)
            %       and per group x visit statistic (columns), plus Sum/Avg rows
            %       and YA/OA/combined summary columns.
            %   - rmStatsBySub: [group x visit x subject x muscle x 3] array of
            %       [totalStrides, removedStrides, removedRatio] across the
            %       whole session.
            %   - rmStatsBySubInAdaptBase: same shape as rmStatsBySub, but 
            %       counting strides removed that are within adaptation and TMBase/TMFast only
            %       note the ratio will be computed against the whole
            %       session's strides
            %
            % [INPUTARGS]
            %   - dataYA: struct with fields per visit (e.g. Pre, Practice, Post),
            %       each containing .ID and .adaptData (cell array of
            %       adaptationData objects).
            %   - dataOA: same shape as dataYA, for the OA group.
            %   - normalizedNormParams: cell array of L2-norm parameter names
            %       (one per muscle) used to identify the outlier column.
            %   - groupNameFormatted: cell array of group names (e.g. 'YA','OA'),
            %       used to build variable names via eval and to size/index
            %       output arrays.
            %   - visitNameFormatted: cell array of visit names, used the same
            %       way as groupNameFormatted.
            %   - OAIds: cell array of OA subject ID strings; only the count is
            %       used here, to size outputs.
            %   - YAIds: cell array of YA subject ID strings; only the count is
            %       used here, to size outputs.
            %   - normThresholdLAll: scalar lower bound applied uniformly across
            %       all muscles (not per-muscle).
            %   - normThresholdUAll: scalar upper bound, same scope as above.
            %   - msName: cell array of muscle names, in the same order as
            %       normalizedNormParams, used for row labels and formatting.
            %
            % See also: aiFindBadMuscleHelper.removeBadMsData, aiFindBadMuscleHelper.formatRmStatsTable
            warning(['Verify your data input is 2 groups with YA at group 1, 3 visits.' ...
                ' Because rmStats is indexed with hardcoded offsets (6 rows per'...
                ' group-visit, 18 = 6*3 per group), which assumes exactly 3'...
                ' visits per group. This will silently misindex if'...
                ' visitNameFormatted has a different length.']);
            tic
            rmStats = nan(6 * 6, numel(normalizedNormParams)); %rows = 6 rows per group per visit: 
            % [total strides, rmed strides, %rmstrides, total person,
            % person with any removal, %person with any removal]
            rmStatsBySub = nan(numel(groupNameFormatted),numel(visitNameFormatted), numel(OAIds), numel(normalizedNormParams),3); 
            %group x visit x subject x muscles x 3 (total strides, total strides removed, %removed across all strides within a person)
            rmStatsBySubInAdaptBase = nan(numel(groupNameFormatted),numel(visitNameFormatted), numel(OAIds), numel(normalizedNormParams),3);
            %group x visit x subject x muscles x 3 (total strides, total strides removed that are in adapt and baseline,
            % #strides removed in adapt and baseline as a % of total strides within a person)
            
            %col = muscles
            excessiveRemoval = zeros(numel(groupNameFormatted),numel(visitNameFormatted),numel(normalizedNormParams));
            excessiveRemovalAdaptBase = zeros(numel(groupNameFormatted),numel(visitNameFormatted),numel(normalizedNormParams));
            for gIdx = 1:numel(groupNameFormatted)
                for vIdx = 1:numel(visitNameFormatted)
                    curdata = eval(['data' groupNameFormatted{gIdx} '.' visitNameFormatted{vIdx}]);
                    totalStrides = 0; totalRmdStrides = zeros(1,numel(normalizedNormParams)); %1x20, per parameter
                    totalSubs = numel(curdata.ID); numSubWtAnyRmv = zeros(1,numel(normalizedNormParams)); 
                    for i = 1:numel(curdata.ID)
                        for p = 1:numel(normalizedNormParams)
                            %let's do this per parameter also to make sure the norm and raw
                            %data removal is lined up, if doing by matrix assumes
                            %paramCol(1) is normalizedNormParms(1) which is not always the
                            %case
                            paramCol = ismember(curdata.adaptData{i}.data.labels,normalizedNormParams{p});
                            %identify data < lower bounds and > upper bounds
                            outlierIdx = curdata.adaptData{i}.data.Data(:,paramCol) < normThresholdLAll | curdata.adaptData{i}.data.Data(:,paramCol) > normThresholdUAll;
                            
                            %get removal stats
                            if p == 1 %total strides is the same for all parameters, only add it once.
                                totalStrides = totalStrides + size(outlierIdx,1);
                            end
                            totalRmdStrides(p) = totalRmdStrides(p) + sum(outlierIdx,1); %rmd strides per coln
                            numSubWtAnyRmv(p) = numSubWtAnyRmv(p) + any(outlierIdx,1); %if there is any removal, add 1 for that column
                            %size(outlierIdx,1) is the toal strides available
                            %in this current person's data, here compute
                            %out of total strides how many are removed
                            rmStatsBySub(gIdx, vIdx, i, p, :) = [size(outlierIdx,1),sum(outlierIdx,1),sum(outlierIdx,1)/size(outlierIdx,1)];
                            if rmStatsBySub(gIdx, vIdx, i, p, 3) > 0.2
                                excessiveRemoval(gIdx,vIdx,p) = excessiveRemoval(gIdx,vIdx,p)+1;
                                fprintf('Excessive removal for %s in parameter:%s. Total: %d, removed: %d, ratio: %.2f\n',curdata.ID{i},normalizedNormParams{p},...
                                    size(outlierIdx,1),sum(outlierIdx,1),sum(outlierIdx,1)/size(outlierIdx,1));
                            end
            
                            %get stats in adaptation only
                            trialCol = find(ismember(curdata.adaptData{i}.data.labels,'trial'));
                            trialInAdaptBase = cell2mat(curdata.adaptData{i}.metaData.trialsInCondition(startsWith(curdata.adaptData{i}.metaData.conditionName,...
                                {'Adaptation','TMFast','TMBase'})));
                            outlierInAdapt = outlierIdx & ismember(curdata.adaptData{i}.data.Data(:,trialCol),trialInAdaptBase);
                            rmStatsBySubInAdaptBase(gIdx, vIdx, i, p, :) = [size(outlierIdx,1),sum(outlierInAdapt,1),sum(outlierInAdapt,1)/size(outlierIdx,1)];
                            if rmStatsBySubInAdaptBase(gIdx, vIdx, i, p, 3) > 0.2
                                excessiveRemovalAdaptBase(gIdx,vIdx,p) = excessiveRemovalAdaptBase(gIdx,vIdx,p)+1;
                                fprintf('Adaptation Excessive removal for %s in parameter %s. Total: %d, removed: %d, ratio: %.2f\n',curdata.ID{i},normalizedNormParams{p},...
                                    size(outlierIdx,1),sum(outlierIdx,1),sum(outlierIdx,1)/size(outlierIdx,1));
                            end
            
                            %make the outlier nan. Look for parameters that start with muscle names (e.g., NormfGLU_s)
                            % so that we will make the original 1x12 nan, and 'NormfGLU_s_L2normPercentUnit', 'NormfGLU_s_L2normPercentUnitUnbiased'} nan
                            % so that whenever we recompute parameters, the bad muscle will remain nan.
                            paramCol = startsWith(curdata.adaptData{i}.data.labels,regexprep(normalizedNormParams{p},'_L2normPercentUnit',''));
                            % curdata.adaptData{i}.data.labels(paramCol)
                            curdata.adaptData{i}.data.Data(outlierIdx,paramCol) = nan; %set norm, normunbaised, and each interval to nan.
                            %apply the same index on the raw unit data,
                            %this will remove fGLU_s 1 through 12, and
                            %fGLU_s_L2normRawUnit,
                            %fGLU_s_L2normRawUnitUnbiased as nan.
                            paramraw = startsWith(curdata.adaptData{i}.data.labels,regexprep(regexprep(normalizedNormParams{p},'Norm',''),'_L2normPercentUnit',''));
                            % curdata.adaptData{i}.data.labels(paramraw)
                            curdata.adaptData{i}.data.Data(outlierIdx,paramraw) = nan;
                        end
                    end
                    %assign the data back to the struct
                    eval(['data' groupNameFormatted{gIdx} '.' visitNameFormatted{vIdx} '=curdata;']);
                    rmStats([1:6] + 6 * (vIdx - 1) + 18 * (gIdx - 1),:) = [repmat(totalStrides,1,numel(normalizedNormParams));...
                        totalRmdStrides; totalRmdStrides./totalStrides;...
                        repmat(totalSubs,1,numel(normalizedNormParams)); numSubWtAnyRmv; numSubWtAnyRmv./totalSubs];
                end
            end
            %fix missing sub and reformatted remove stats
            [rmStatsTable,rmStatsBySub,rmStatsBySubInAdaptBase] = ...
                emgAnalysis.aiFindBadMuscleHelper.formatRmStatsTable(rmStats,...
                rmStatsBySub,rmStatsBySubInAdaptBase,YAIds,groupNameFormatted,...
                visitNameFormatted,msName);
            toc

        end

        function [dataYA, dataOA, rmStatsTable,rmStatsBySub,rmStatsBySubInAdaptBase,...
                excessiveRemoval,excessiveRemovalAdaptBase] = removeBadMsData(dataYA, dataOA, ...
                normalizedNormParams, normalizedEMGPrefix,removeBySD,removeByRange,removeByMean,groupNameFormatted,...
                visitNameFormatted,msName,OAIds,YAIds,rangeThresholdLByMs,rangeThresholdUByMs,sdThresholdLByMs,...
                sdThresholdUByMs,meanThresholdAllL,meanThresholdAllU,meanThresholdLByMs,meanThresholdUByMs)
            %REMOVEBADMSDATA Flag and NaN-out strides based on per-muscle
            %within-stride variance, range, and/or mean of the raw (non-L2norm)
            %per-subinterval EMG data, using whichever of SD/Range/Mean flags are
            %passed in as true. A stride is removed if it is flagged by ANY of the
            %enabled criteria (logical OR).
            %
            % Examples:
            % [dataYA, dataOA, rmStatsTable, rmStatsBySub, rmStatsBySubInAdaptBase, ...
            %   excessiveRemoval, excessiveRemovalAdaptBase] = aiFindBadMuscleHelper.removeBadMsData( ...
            %   dataYA, dataOA, normalizedNormParams, normalizedEMGPrefix, true, false, false, ...
            %   groupNameFormatted, visitNameFormatted, msName, OAIds, YAIds, [],[], sdThresholdLByMs, ...
            %   sdThresholdUByMs, [],[],[],[])
            %
            % [OUTPUTARGS]
            %   - dataYA: input dataYA struct with outlier strides NaN'd out.
            %   - dataOA: input dataOA struct with outlier strides NaN'd out.
            %   - rmStatsTable: see removeBadMsFromNorm.
            %   - rmStatsBySub: see removeBadMsFromNorm.
            %   - rmStatsBySubInAdaptBase: see removeBadMsFromNorm.
            %   - excessiveRemoval: [group x visit x muscle] counts of subjects
            %       whose overall removal ratio exceeded excessiveThre (0.2) for
            %       that muscle.
            %   - excessiveRemovalAdaptBase: same as excessiveRemoval, but
            %       restricted to Adaptation/TMFast/TMBase trials.
            %
            % [INPUTARGS]
            %   - dataYA: see removeBadMsFromNorm.
            %   - dataOA: see removeBadMsFromNorm.
            %   - normalizedNormParams: cell array of L2-norm parameter names,
            %       used only for sizing rmStats and for logging.
            %   - normalizedEMGPrefix: cell array of per-muscle parameter name
            %       prefixes (e.g. 'NormfTA','NormsTA') used to select the raw
            %       per-subinterval columns for each muscle.
            %   - removeBySD: logical flag enabling the variance-based outlier
            %       criterion; requires sdThresholdLByMs/UByMs to be supplied.
            %   - removeByRange: logical flag enabling the range-based outlier
            %       criterion; requires rangeThresholdLByMs/UByMs to be supplied.
            %   - removeByMean: logical flag enabling the mean-based outlier
            %       criterion; requires meanThresholdLByMs/UByMs to be supplied.
            %   - groupNameFormatted: see removeBadMsFromNorm.
            %   - visitNameFormatted: see removeBadMsFromNorm.
            %   - msName: see removeBadMsFromNorm.
            %   - OAIds: cell array of OA subject ID strings; only the count is
            %       used here, to size the subject dimension of rmStatsBySub and
            %       rmStatsBySubInAdaptBase (matching removeBadMsFromNorm's
            %       sizing convention).
            %   - YAIds: cell array of YA subject ID strings; passed through to
            %       formatRmStatsTable, where its count bounds the AUC05V01
            %       subject-index correction (see formatRmStatsTable).
            %   - rangeThresholdLByMs: per-muscle lower range bound vector, one
            %       entry per normalizedEMGPrefix.
            %   - rangeThresholdUByMs: per-muscle upper range bound vector.
            %   - sdThresholdLByMs: per-muscle lower variance bound vector.
            %   - sdThresholdUByMs: per-muscle upper variance bound vector.
            %   - meanThresholdAllL: accepted as input but not referenced
            %       inside this function body.
            %   - meanThresholdAllU: accepted as input but not referenced
            %       inside this function body.
            %   - meanThresholdLByMs: per-muscle lower mean bound vector.
            %   - meanThresholdUByMs: per-muscle upper mean bound vector.
            %
            % [NOTES]
            %   - this function takes both OAIds and YAIds (like
            %       removeBadMsFromNorm) because they serve two different
            %       purposes: OAIds sizes the subject dimension of the
            %       rmStatsBySub/rmStatsBySubInAdaptBase arrays, while YAIds is
            %       forwarded to formatRmStatsTable to bound its AUC05V01
            %       subject-index correction. Passing a single ID list for both
            %       purposes is only safe if numel(OAIds) == numel(YAIds); do
            %       not collapse these back into one parameter without
            %       confirming that.
            %
            % See also: aiFindBadMuscleHelper.removeBadMsFromNorm, aiFindBadMuscleHelper.formatRmStatsTable
            warning(['Verify your data input is 2 groups with YA at group 1, 3 visits.' ...
                ' Because rmStats is indexed with hardcoded offsets (6 rows per'...
                ' group-visit, 18 = 6*3 per group), which assumes exactly 3'...
                ' visits per group. This will silently misindex if'...
                ' visitNameFormatted has a different length.']);
            
            tic
            rmStats = nan(6 * 6, numel(normalizedNormParams)); %for each group x visit combination (6 total), will have 6 rows of data
            % rows = total strides (across all subjects in that group x visit),
            % total rmed strides, %rmstrides, total person, person with any removal, %person with any removal
            rmStatsBySub = nan(numel(groupNameFormatted),numel(visitNameFormatted), numel(OAIds), numel(normalizedNormParams),3);
            %group x visit x subject x muscles x 3 (total strides, total strides removed, %removed across all strides within a person)
            rmStatsBySubInAdaptBase = nan(numel(groupNameFormatted),numel(visitNameFormatted), numel(OAIds), numel(normalizedNormParams),3); 
            %group x visit x subject x muscles x 3 (total strides, total strides removed that are in adapt and TMBase,
            %percentage of removed strides in adapt and TMBase vs all strides collected within a person)
            
            %col = muscles
            excessiveRemoval = zeros(numel(groupNameFormatted),numel(visitNameFormatted),numel(normalizedNormParams));
            excessiveRemovalAdaptBase = zeros(numel(groupNameFormatted),numel(visitNameFormatted),numel(normalizedNormParams));
            excessiveThre = 0.2; %if removing more than 20% of data report excessive
            for gIdx = 1:numel(groupNameFormatted)
                for vIdx = 1:numel(visitNameFormatted)
                    curdata = eval(['data' groupNameFormatted{gIdx} '.' visitNameFormatted{vIdx}]);
                    totalStrides = 0; totalRmdStrides = zeros(1,numel(normalizedNormParams)); %1x20, per parameter
                    totalSubs = numel(curdata.ID); numSubWtAnyRmv = zeros(1,numel(normalizedNormParams)); 
                   
                    for i = 1:numel(curdata.ID)
                        cursub = curdata.adaptData{i};
                        for p = 1:numel(normalizedEMGPrefix)
                            paramCol = startsWith(cursub.data.labels,normalizedEMGPrefix{p}) & (~contains(cursub.data.labels,'L2norm'));
                            dataNorm = cursub.data.Data(:,paramCol); %strides x labels
                            
                            curvar = var(dataNorm,0,2,'omitnan'); %variance over subintervals per strides
                            %if any variance is outside of range nan it too.
                            outlierRow = false(size(curvar)); %strides x 1
                            if removeBySD
                                outlierRow = outlierRow | curvar < sdThresholdLByMs(p) | curvar > sdThresholdUByMs(p);
                            end               
                            curRange = range(dataNorm,2);
                            %if any variance is outside of range nan it too.
                            if removeByRange
                                outlierRow = outlierRow | curRange< rangeThresholdLByMs(p) | curRange > rangeThresholdUByMs(p);
                            end

                            curMean = mean(dataNorm,2,'omitnan');
                            %if any variance is outside of range nan it too.
                            if removeByMean
                                outlierRow = outlierRow | curMean< meanThresholdLByMs(p) | curMean > meanThresholdUByMs(p);
                            end
            
                            %get removal stats
                            if p == 1 %total strides is the same for all parameters, only add it once.
                                totalStrides = totalStrides + size(outlierRow,1);
                            end
                            totalRmdStrides(p) = totalRmdStrides(p) + sum(outlierRow,1); %rmd strides per coln
                            numSubWtAnyRmv(p) = numSubWtAnyRmv(p) + any(outlierRow,1); %if there is any removal, add 1 for that column
                            rmStatsBySub(gIdx, vIdx, i, p, :) = [size(outlierRow,1),sum(outlierRow,1),sum(outlierRow,1)/size(outlierRow,1)];
                            if rmStatsBySub(gIdx, vIdx, i, p, 3) > excessiveThre
                                excessiveRemoval(gIdx,vIdx,p) = excessiveRemoval(gIdx,vIdx,p)+1;
                                fprintf('Excessive removal for %s in parameter:%s. Total: %d, removed: %d, ratio: %.2f\n',curdata.ID{i},normalizedNormParams{p},...
                                    size(outlierRow,1),sum(outlierRow,1),sum(outlierRow,1)/size(outlierRow,1));
                            end
            
                            %get stats in adaptation only
                            trialCol = find(ismember(curdata.adaptData{i}.data.labels,'trial'));
                            trialInAdaptBase = cell2mat(curdata.adaptData{i}.metaData.trialsInCondition(startsWith(curdata.adaptData{i}.metaData.conditionName,...
                                {'Adaptation','TMFast','TMBase'})));
                            tmbaseAdaptData= ismember(curdata.adaptData{i}.data.Data(:,trialCol),trialInAdaptBase);
                            outlierInAdapt = outlierRow & tmbaseAdaptData; %the size is the total # strides within this person
                            rmStatsBySubInAdaptBase(gIdx, vIdx, i, p, :) = [size(outlierInAdapt,1), sum(outlierInAdapt), sum(outlierInAdapt)/size(outlierInAdapt,1)];
                            if rmStatsBySubInAdaptBase(gIdx, vIdx, i, p, 3) > excessiveThre
                                excessiveRemovalAdaptBase(gIdx,vIdx,p) = excessiveRemovalAdaptBase(gIdx,vIdx,p)+1;
                                fprintf('Adaptation Excessive removal for %s in parameter %s. Total: %d, removed: %d, ratio: %.2f\n',curdata.ID{i},normalizedNormParams{p},...
                                    size(outlierInAdapt,1), sum(outlierInAdapt),sum(outlierInAdapt,1)/size(outlierInAdapt,1));
                            end
            
                            %set nan in corresponding row in the original subject data
                            %set the corresponding rows of the raw param, norm raw,
                            %norm percent, norm unbiased (raw and percent) as nan.
                            paramCol = startsWith(cursub.data.labels,normalizedEMGPrefix{p});
                            cursub.data.Data(outlierRow,paramCol) = nan;
                            rawParamCol = startsWith(cursub.data.labels,regexprep(normalizedEMGPrefix{p},'Norm',''));
                            cursub.data.Data(outlierRow,rawParamCol) = nan;
                        end
                        %assign the value back
                        eval(['data' groupNameFormatted{gIdx} '.' visitNameFormatted{vIdx} '.adaptData{i}= cursub;']);
                    
                        % curdata.adaptData{i} = cursub; 
                    end
                    %assign the value back
                    % eval(['data' groupNameFormatted{gIdx} '.' visitNameFormatted{vIdx} '= curdata;']);
                    rmStats([1:6] + 6 * (vIdx - 1) + 18 * (gIdx - 1),:) = [repmat(totalStrides,1,numel(normalizedNormParams)); ...
                        totalRmdStrides; totalRmdStrides./totalStrides;...
                        repmat(totalSubs,1,numel(normalizedNormParams)); ...
                        numSubWtAnyRmv; numSubWtAnyRmv./totalSubs];
                end
            end
            toc
            %fix missing sub and reformatted remove stats
            [rmStatsTable,rmStatsBySub,rmStatsBySubInAdaptBase] = ...
                emgAnalysis.aiFindBadMuscleHelper.formatRmStatsTable(rmStats,...
                rmStatsBySub,rmStatsBySubInAdaptBase,YAIds,groupNameFormatted,...
                visitNameFormatted,msName);
        end

        function [f, outlierThreshold, outlierThresholdAll]=getOutlierThreFromNorm(...
                adaptData,normalizedNormParams,outlierMethod, ttlSuffix)
            %GETOUTLIERTHREFROMNORM Pool the EMG L2-norm (percent unit) across all
            %supplied subjects/visits/muscles, plot its boxplot+histogram, and
            %compute outlier thresholds via MATLAB's isoutlier using the 'mean',
            %'median', and 'quartiles' methods (both pooled-across-muscles and
            %per-muscle), returning the set corresponding to outlierMethod.
            %
            % Examples:
            % [f, outlierThreshold, outlierThresholdAll] = aiFindBadMuscleHelper.getOutlierThreFromNorm( ...
            %   adaptData, normalizedNormParams, emgAnalysis.rmOutlierMtd.threeSD, 'beforeAnyRemoval')
            %
            % [OUTPUTARGS]
            %   - f: figure handle with boxplot + histogram of pooled norm
            %       values.
            %   - outlierThreshold: struct with fields allL, allU (pooled scalar
            %       bounds) and byMsL, byMsU (per-muscle bound vectors) for the
            %       method selected by outlierMethod.
            %   - outlierThresholdAll: struct with the same fields computed for
            %       all three methods (mean/median/quartiles), useful for
            %       comparing methods.
            %
            % [INPUTARGS]
            %   - adaptData: cell array (one cell per group/visit combination)
            %       of cell arrays of adaptationData objects (one per subject),
            %       i.e. adaptData{i}{j}.
            %   - normalizedNormParams: cell array of L2-norm parameter names
            %       (one per muscle) to pool across.
            %   - outlierMethod: emgAnalysis.rmOutlierMtd enum value selecting
            %       which of mean/median/quartile thresholds to return as
            %       outlierThreshold.
            %   - ttlSuffix: string appended to the figure's sgtitle, used to
            %       label before/after-removal comparisons.
            %
            % See also: aiFindBadMuscleHelper.getOutlierThreFromDataDistribution
            tic
            alldata = []; %strides x labels for all
            for i = 1:numel(adaptData)
                for j = 1:numel(adaptData{i})
                    temp = adaptData{i}{j}.removeBadStrides;
                    paramCol = find(ismember(temp.data.labels,normalizedNormParams));
                    curdata = temp.data.Data(:,paramCol); %strides x labels
                    alldata = [alldata;curdata]; %append to always have the same # columns, and append all data together
                    clear curdata
                end
            end
            clear temp i j 
            toc
            
            f=figure('Color','w','Units','normalized','Position',[0.03 0.05 0.95 0.88]);
            subplot(1,2,1); boxplot(alldata);  sgtitle(['norm in percent unit across all data ' ttlSuffix])
            subplot(1,2,2); histogram(alldata);

            %% Get a sense of outlier range from different methods. the range are max in mean > median > quartile (most stringent).
            %the norm is also always positive
            outlierThresholdAll = struct();
            %norm cannot be lower than 0, set the lower bound to a small # close 0, so that norm of 0 will be rejected
            lowerFloor = eps; %will hard set the lower limit to machine precision if the 3SD gives a negative value
            % becuase the bounds are inclusive, later the data will be
            % INCLUDED if data is in [lower, upper],
            [~,L,U,~] = isoutlier(reshape(alldata,[],1),'mean'); 
            fprintf('Using mean outlier cutoff: lower = %.2f, upper = %.2f.\n',L,U)
            outlierThresholdAll.mean.allL = max(L, lowerFloor); %-10.59
            outlierThresholdAll.mean.allU = U; %13.76U
            [~,outlierThresholdAll.mean.byMsL,outlierThresholdAll.mean.byMsU,~] = isoutlier(alldata,'mean');
            outlierThresholdAll.mean.byMsL = max(outlierThresholdAll.mean.byMsL, lowerFloor);
        
            [~,L,U,~] = isoutlier(reshape(alldata,[],1),'median'); 
            fprintf('Using median outlier cutoff: lower = %.2f, upper = %.2f.\n',L,U)
            outlierThresholdAll.median.allL = max(L, lowerFloor); %-0.3407
            outlierThresholdAll.median.allU = U; %3.0838
            [~,outlierThresholdAll.median.byMsL,outlierThresholdAll.median.byMsU,~] = isoutlier(alldata,'median');
            outlierThresholdAll.median.byMsL = max(outlierThresholdAll.median.byMsL, lowerFloor);
        
            [~,L,U,~] = isoutlier(reshape(alldata,[],1),'quartiles'); 
            fprintf('Using quartiles outlier cutoff: lower = %.2f, upper = %.2f.\n',L,U)
            outlierThresholdAll.quartiles.allL = max(L, lowerFloor); 
            outlierThresholdAll.quartiles.allU = U; 
            [~,outlierThresholdAll.quartiles.byMsL,outlierThresholdAll.quartiles.byMsU,~] = isoutlier(alldata,'quartiles');
            outlierThresholdAll.quartiles.byMsL = max(outlierThresholdAll.quartiles.byMsL, lowerFloor);
    
            if outlierMethod == emgAnalysis.rmOutlierMtd.threeSD
                outlierThreshold = outlierThresholdAll.mean;
            elseif outlierMethod == emgAnalysis.rmOutlierMtd.threeMAD
                outlierThreshold = outlierThresholdAll.median;
            elseif outlierMethod == emgAnalysis.rmOutlierMtd.quartile
                outlierThreshold = outlierThresholdAll.quartiles;
            end
        end
        
        function [f,sdThresholdAllL,sdThresholdAllU,sdThresholdLByMs,sdThresholdUByMs,...
                rangeThresholdAllL,rangeThresholdAllU,rangeThresholdLByMs,...
                rangeThresholdUByMs,meanThresholdAllL,meanThresholdAllU, ...
                meanThresholdLByMs,meanThresholdUByMs] = getOutlierThreFromDataDistribution(adaptData, ...
            normalizedEMGPrefix,outlierMethod, msName, ttlSuffix)
            %GETOUTLIERTHREFROMDATADISTRIBUTION Compute, across all subjects and
            %sessions, the per-stride within-stride variance, range, and mean of
            %each muscle's raw (non-L2norm) per-subinterval EMG data; plot their
            %boxplots; and derive outlier thresholds (isoutlier 'mean' method,
            %pooled and per-muscle) when outlierMethod is emgAnalysis.rmOutlierMtd.threeSD.
            %
            % Examples:
            % [f,sdThresholdAllL,sdThresholdAllU,sdThresholdLByMs,sdThresholdUByMs, ...
            %   rangeThresholdAllL,rangeThresholdAllU,rangeThresholdLByMs,rangeThresholdUByMs, ...
            %   meanThresholdAllL,meanThresholdAllU,meanThresholdLByMs,meanThresholdUByMs] = ...
            %   aiFindBadMuscleHelper.getOutlierThreFromDataDistribution(adaptData, ...
            %   normalizedEMGPrefix, emgAnalysis.rmOutlierMtd.threeSD, msName, 'beforeAnyRemoval')
            %
            % [OUTPUTARGS]
            %   - f: figure handle with 3 boxplots (SD/variance, range, mean)
            %       across muscles.
            %   - sdThresholdAllL: pooled scalar lower variance bound. Remains
            %       NaN unless outlierMethod is emgAnalysis.rmOutlierMtd.threeSD.
            %   - sdThresholdAllU: pooled scalar upper variance bound; same
            %       condition as sdThresholdAllL.
            %   - sdThresholdLByMs: per-muscle lower variance bound vector;
            %       same condition as sdThresholdAllL.
            %   - sdThresholdUByMs: per-muscle upper variance bound vector;
            %       same condition as sdThresholdAllL.
            %   - rangeThresholdAllL: pooled scalar lower range bound; same
            %       condition as sdThresholdAllL.
            %   - rangeThresholdAllU: pooled scalar upper range bound; same
            %       condition as sdThresholdAllL.
            %   - rangeThresholdLByMs: per-muscle lower range bound vector;
            %       same condition as sdThresholdAllL.
            %   - rangeThresholdUByMs: per-muscle upper range bound vector;
            %       same condition as sdThresholdAllL.
            %   - meanThresholdAllL: pooled scalar lower mean bound; same
            %       condition as sdThresholdAllL.
            %   - meanThresholdAllU: pooled scalar upper mean bound; same
            %       condition as sdThresholdAllL.
            %   - meanThresholdLByMs: per-muscle lower mean bound vector; same
            %       condition as sdThresholdAllL.
            %   - meanThresholdUByMs: per-muscle upper mean bound vector; same
            %       condition as sdThresholdAllL.
            %
            % [INPUTARGS]
            %   - adaptData: cell array (one cell per group/visit combination)
            %       of cell arrays of adaptationData objects, i.e.
            %       adaptData{i}{j}.
            %   - normalizedEMGPrefix: cell array of per-muscle parameter name
            %       prefixes (e.g. 'NormfTA','NormsTA') identifying the raw
            %       per-subinterval columns for each muscle.
            %   - outlierMethod: emgAnalysis.rmOutlierMtd enum; only the
            %       threeSD branch populates the numeric outputs.
            %   - msName: cell array of muscle names (x-tick labels).
            %   - ttlSuffix: string appended to the figure's sgtitle.
            %
            % See also: aiFindBadMuscleHelper.getOutlierThreFromNorm, aiFindBadMuscleHelper.removeBadMsData

            tic
        
            varsByLabel = []; %strides x labels variance per stride
            rangeByLabel = []; %strides x labels range per stride
            meanByLabel = []; %strides x labels range per stride
            for i = 1:numel(adaptData)
                for j = 1:numel(adaptData{i})
                    temp = adaptData{i}{j}.removeBadStrides;
                    curvar = []; curRange = []; curMean = [];
                        for p = 1:numel(normalizedEMGPrefix)
                            paramCol = startsWith(temp.data.labels,normalizedEMGPrefix{p}) & (~contains(temp.data.labels,'L2norm'));
                            curdata = temp.data.Data(:,paramCol); %strides x labels
                            %if current norm is nan (maybe because they were excluded for some reason), nan this stride data
                            paramCol = startsWith(temp.data.labels,normalizedEMGPrefix{p}) & (endsWith(temp.data.labels,'L2normPercentUnit'));
                            nanrows = isnan(temp.data.Data(:,paramCol));
                            curdata(nanrows,:) = nan; %manually nan the raw data too
                            curvar(:,p) = var(curdata,0,2,'omitnan'); %variance over subintervals per strides
                            curRange(:,p) = range(curdata,2);
                            curMean(:,p) = mean(curdata,2,'omitnan');
                            if any(curRange(:,p) < 0.15)
                                % fprintf('found outlier example.\n')
                            end
                            if any(curvar(:,p) == 0)
                                fprintf('\n found var = 0, sub %s and muscle %s',temp.subData.ID,normalizedEMGPrefix{p});
                            end
                            if any(curRange(:,p) == 0)
                                fprintf('\n found range = 0, sub %s and muscle %s',temp.subData.ID,normalizedEMGPrefix{p});
                            end
                            clear curdata
                        end
                    varsByLabel = [varsByLabel;curvar]; %append by row (var per stride, col = muscles)
                    rangeByLabel = [rangeByLabel;curRange];
                    meanByLabel = [meanByLabel;curMean];
                    clear curvar curRange
                end
            end
            toc
            
            f=figure('Color','w','Units','normalized','Position',[0.03 0.05 0.95 0.88]);
            subplot(1,3,1); boxplot(varsByLabel); title('SD across all data'); xticklabels(msName)
            subplot(1,3,2); boxplot(rangeByLabel); title('Range across all data'); xticklabels(msName)
            subplot(1,3,3); boxplot(meanByLabel); title('Mean across all data'); xticklabels(msName)
            sgtitle(ttlSuffix);
            
            %% Get a sense of range from different methods. the range are max in mean > median > quartile (most stringent).
            %the variance is also always positive
        
            %initialize return variables
            sdThresholdAllL = nan;
            sdThresholdAllU = nan;
            sdThresholdLByMs=[];
            sdThresholdUByMs = [];
            rangeThresholdAllL = nan;
            rangeThresholdAllU = nan;
            rangeThresholdLByMs=[];
            rangeThresholdUByMs = [];
            meanThresholdLByMs = [];
            meanThresholdUByMs = [];
            meanThresholdAllL = nan;
            meanThresholdAllU = nan;

            %range: quartile <= median (very similar) << mean, 
            %Results: 1) here can see using mean
            %is way off, the variability shouldn't be at ~44
            %2) no data will be rejected at the lower end because all 3 methods give a
            %lower bounds < 0 and we know the min variances is > 0 
            [~,L,U,C] = isoutlier(reshape(varsByLabel,[],1),'mean'); 
            fprintf('Using SD mean outlier cutoff: lower = %.2f, upper = %.2f and center value = %.2f.\n',L,U,C);
            if outlierMethod == emgAnalysis.rmOutlierMtd.threeSD
                sdThresholdAllL = L; 
                sdThresholdAllU = U; 
                sdThresholdAllL = max(quantile(reshape(varsByLabel,[],1),0.01), sdThresholdAllL);

                [~,sdThresholdLByMs,sdThresholdUByMs,C] = isoutlier((varsByLabel),'mean'); 
                fprintf('Using mean outlier cutoff: lower = %.2f, upper = %.2f.\n',sdThresholdLByMs,sdThresholdUByMs)
                lower1quart = quantile(varsByLabel,0.01); 
                %The range and SD cannot be negative, so set the lower bound to the 1%
                sdThresholdLByMs = max(lower1quart, sdThresholdLByMs);
                % sdThresholdLByMs = max(1e-5, sdThresholdLByMs); %less than 1e-5 considered not active
            end
            
            [~,L,U,C] = isoutlier(reshape(varsByLabel,[],1),'median'); 
            fprintf('Using SD median outlier cutoff: lower = %.2f, upper = %.2f and center value = %.2f.\n',L,U,C);
            [~,L,U,C] = isoutlier(reshape(varsByLabel,[],1),'quartiles'); 
            fprintf('Using SD quartiles outlier cutoff: lower = %.2f, upper = %.2f and center value = %.2f.\n',L,U,C);
            quantile(reshape(varsByLabel,[],1),[0.01 0.1 0.25 0.75 0.9 0.99])
            
            [~,L,U,C] = isoutlier(reshape(rangeByLabel,[],1),'mean'); 
            fprintf('Using range mean outlier cutoff: lower = %.2f, upper = %.2f and center value = %.2f.\n',L,U,C);
            if outlierMethod == emgAnalysis.rmOutlierMtd.threeSD
                rangeThresholdAllL = L; 
                rangeThresholdAllU = U; 
                rangeThresholdAllL = max(quantile(reshape(rangeByLabel,[],1),0.01), rangeThresholdAllL);

                [~,rangeThresholdLByMs,rangeThresholdUByMs,C] = isoutlier((rangeByLabel),'mean'); 
                fprintf('Using mean outlier cutoff: lower = %.2f, upper = %.2f.\n',rangeThresholdLByMs,rangeThresholdUByMs);
                % lower1quart = quantile(rangeByLabel,0.01); 
                % rangeThresholdLByMs = max(lower1quart, rangeThresholdLByMs);
                
                %The range of data should not be negative, if the data range is less than 0.1%
                %considered that this muscles doesn't have enough
                %activation in a stride.
                rangeThresholdLByMs = max(0.1, rangeThresholdLByMs); %less than 10% modulation considered not active 
            end
            [~,L,U,C] = isoutlier(reshape(rangeByLabel,[],1),'median'); 
            fprintf('Using range median outlier cutoff: lower = %.2f, upper = %.2f and center value = %.2f.\n',L,U,C);
            [~,L,U,C] = isoutlier(reshape(rangeByLabel,[],1),'quartiles'); 
            fprintf('Using range quartiles outlier cutoff: lower = %.2f, upper = %.2f and center value = %.2f.\n',L,U,C);
            %this will be too slow....
            % [~,L,U,C] = isoutlier(reshape(rangeByLabel,[],1),'gesd'); 
            % fprintf('Using range gesd outlier cutoff: lower = %.2f, upper = %.2f and center value = %.2f.\n',L,U,C);
            quantile(reshape(rangeByLabel,[],1),[0.01 0.1 0.25 0.75 0.9 0.99])
            
            [~,L,U,C] = isoutlier(reshape(meanByLabel,[],1),'mean'); 
            fprintf('Using min mean outlier cutoff: lower = %.2f, upper = %.2f and center value = %.2f.\n',L,U,C);
            if outlierMethod == emgAnalysis.rmOutlierMtd.threeSD
                meanThresholdAllL = L; 
                meanThresholdAllU = U; 
                meanThresholdAllL = max(quantile(reshape(meanByLabel,[],1),0.01), meanThresholdAllL);

                [~,meanThresholdLByMs,meanThresholdUByMs,C] = isoutlier((meanByLabel),'mean'); 
                fprintf('Using mean outlier cutoff: lower = %.2f, upper = %.2f.\n',meanThresholdLByMs,meanThresholdUByMs);
                % lower1quart = quantile(meanByLabel,0.01); 
                % meanThresholdLByMs = max(lower1quart, meanThresholdLByMs); 

                %The range of data should not be negative, if the data's
                %mean value is less than machine precision, set it to bad
                %data
                meanThresholdLByMs = max(eps, meanThresholdLByMs); 
            end

            [~,L,U,C] = isoutlier(reshape(meanByLabel,[],1),'median'); 
            fprintf('Using min median outlier cutoff: lower = %.2f, upper = %.2f and center value = %.2f.\n',L,U,C);
            [~,L,U,C] = isoutlier(reshape(meanByLabel,[],1),'quartiles'); 
            fprintf('Using min quartiles outlier cutoff: lower = %.2f, upper = %.2f and center value = %.2f.\n',L,U,C);
            quantile(reshape(meanByLabel,[],1),[0.01 0.1 0.25 0.75 0.9 0.99])
        end
        
        function [rmStatsTable,rmStatsBySub,rmStatsBySubInAdaptBase] = formatRmStatsTable(rmStats,...
                rmStatsBySub,rmStatsBySubInAdaptBase,YAIds,groupNameFormatted,visitNameFormatted,msName)
            %FORMATRMSTATSTABLE Apply a hardcoded subject-index correction for a
            %missing subject (AUC05V01) in visit 1, then reshape the raw removal
            %counts into an annotated table with Sum/Avg rows and per-group and
            %combined-group summary columns.
            %
            % Examples:
            % [rmStatsTable, rmStatsBySub, rmStatsBySubInAdaptBase] = ...
            %   aiFindBadMuscleHelper.formatRmStatsTable(rmStats, rmStatsBySub, ...
            %   rmStatsBySubInAdaptBase, YAIds, {'YA','OA'}, {'Pre','Practice','Post'}, msName)
            %
            % [OUTPUTARGS]
            %   - rmStatsTable: table, rows = muscles (msName) plus 'Sum' and
            %       'Avg', columns = one {TotalStrides,RmdStrides,
            %       RatioRmdStrides,TotalSub,SubWtAnyRmv,RatioAnyRmvSub} sextet
            %       per group x visit, followed by YA-combined, OA-combined,
            %       and grand-combined {TotalStrides,RmdStrides,
            %       RatioRmdStrides} triples.
            %   - rmStatsBySub: same array passed in, with AUC05V01
            %       inserted with nan.
            %   - rmStatsBySubInAdaptBase: same as rmStatsBySub, with the same
            %       shift applied.
            %
            % [INPUTARGS]
            %   - rmStats: [6*6 x nMuscles] matrix as built by
            %       removeBadMsFromNorm/removeBadMsData (6 stat rows per
            %       group-visit combination, stacked with an 18-row offset
            %       per group).
            %   - rmStatsBySub: [group x visit x subject x muscle x 3] array,
            %       see removeBadMsFromNorm.
            %   - rmStatsBySubInAdaptBase: same shape as rmStatsBySub, see
            %       removeBadMsFromNorm.
            %   - YAIds: cell array of YA subject ID strings; only its count
            %       is used, to bound the AUC05V01 shift below.
            %   - groupNameFormatted: see removeBadMsFromNorm.
            %   - visitNameFormatted: see removeBadMsFromNorm.
            %   - msName: see removeBadMsFromNorm.
            %
            % [NOTES]
            %   - the column indices used to build the YA/OA/combined summary
            %       columns (e.g. [1,7,13], [19,25,31]) and the 6/18 row
            %       offsets in the caller hardcode an assumption of exactly 2
            %       groups x 3 visits x 6 stats. This will silently produce
            %       wrong sums if that shape changes.
            %
            % See also: aiFindBadMuscleHelper.removeBadMsFromNorm, aiFindBadMuscleHelper.removeBadMsData
            
            %(AUC05V01) has missing data which is in group1, visit1, and
            %subject position 5, rmStatsBySub is in grp, visit, sub
            rmStatsBySub(1, 1, 6:numel(YAIds), :, :) = rmStatsBySub(1, 1, 5:numel(YAIds)-1, :, :);
            rmStatsBySub(1, 1, 5,:,:) = nan;
            rmStatsBySubInAdaptBase(1, 1, 6:numel(YAIds), :, :) = rmStatsBySubInAdaptBase(1, 1, 5:numel(YAIds)-1, :, :);
            rmStatsBySubInAdaptBase(1, 1, 5, :, :) = nan;
            
            rmStats = rmStats';
            lastDataRow = size(rmStats,1);
            rmStats(lastDataRow+[1:2],:) = [sum(rmStats,'omitnan'); mean(rmStats,'omitnan')];
            
            warning(['Verify your data input is 2 groups with YA at group 1, 3 visits.' ...
                ' Because we have hard-coded the column indices used to build the YA/OA/combined summary'...
                ' columns (e.g. [1,7,13], [19,25,31]) and the 6/18 row'...
                ' offsets in the caller hardcode an assumption of exactly 2'...
                ' groups x 3 visits x 6 stats. This will silently produce'...
                ' wrong sums if that shape changes.']);
            %fix the ratio
            for colIdx = [3:3:36]
                rmStats(lastDataRow+[1:2],colIdx) = rmStats(lastDataRow+[1:2],colIdx-1)./rmStats(lastDataRow+[1:2],colIdx-2);
            end
            %also add YAAllVisit, OAAllVisits
            rmStats(:,size(rmStats,2)+[1:3]) = [sum(rmStats(:,[1,7,13]),2),...
                sum(rmStats(:,[2,8,14]),2),...
                sum(rmStats(:,[2,8,14]),2)./sum(rmStats(:,[1,7,13]),2)];
            
            rmStats(:,size(rmStats,2)+[1:3]) = [sum(rmStats(:,[19,25,31]),2),...
                sum(rmStats(:,[20,26,32]),2),...
                sum(rmStats(:,[20,26,32]),2)./sum(rmStats(:,[19,25,31]),2)];
            
            %now both groups combined
            rmStats(:,size(rmStats,2)+[1:3]) = [sum(rmStats(:,[1,7,13,19,25,31]),2),...
                sum(rmStats(:,[2,8,14,20,26,32]),2),...
                sum(rmStats(:,[2,8,14,20,26,32]),2)./sum(rmStats(:,[1,7,13,19,25,31]),2)];
            
            %get col name
            colName = combinations(groupNameFormatted,visitNameFormatted);
            colName = join(colName{:,:},'');
            colName = combinations(colName,{'TotalStrides','RmdStrides','RatioRmdStrides','TotalSub','SubWtAnyRmv','RatioAnyRmvSub'});
            colName = join(colName{:,:},' ');
            colName = [colName;{'YATotalStrides','YARmdStrides','YARatioRmdStrides',...
                'OATotalStrides','OARmdStrides','OARatioRmdStrides',...
                'TotalStrides','RmdStrides','RatioRmdStrides'}'];
            rmStatsTable = array2table(rmStats,'RowNames',[msName;{'Sum';'Avg'}],'VariableNames',colName);
            rmStatsTable
        end
                
        function [avg,indiv] = plotParamsAllMsAndByMs(dataOA, dataYA, byMsParams, allMsParam,...
                dataName, saveResAndFigure, resDir, titleSuffix, msNames)
            %PLOTPARAMSALLMSANDBYMS Plot group-average time courses across the main
            %session (OGBase/TMBase/TMFast/Adaptation/OGPost/TMPost) and, separately,
            %across the Practice session, both for the pooled all-muscle parameter
            %and for each muscle broken into 4 subgroups of 5, in both group-mean
            %and individual-subject flavors. Optionally saves each figure.
            %
            % Examples:
            % [avg, indiv] = aiFindBadMuscleHelper.plotParamsAllMsAndByMs(dataOA, dataYA, ...
            %   normalizedNormParams, 'BothLegEMGL2normPercentUnitAvg', 'emgnorm', true, ...
            %   resDir, 'rmd_none', msName)
            %
            % [OUTPUTARGS]
            %   - avg: cell array accumulating the average-time-course outputs
            %       of adaptationData.plotAvgTimeCourse for each call
            %       (all-muscle param, then 4 muscle subgroups), for the main
            %       session and then again for Practice. Only reflects the
            %       last indivFlag pass, though this is
            %       ok because the data should be the same regardless of
            %       the indivFlag
            %   - indiv: same accumulation pattern as avg, but for
            %       individual-subject outputs.
            %
            % [INPUTARGS]
            %   - dataOA: struct with .Pre/.Practice/.Post (and similar)
            %       fields, each with .adaptData.
            %   - dataYA: same shape as dataOA.
            %   - byMsParams: cell array of per-muscle parameter names,
            %       assumed to have exactly 20 entries grouped into 4
            %       subgroups of 5 in a fixed order (hardcoded "for subgrp =
            %       1:4" / "[1:5] + 5*(subgrp-1)" indexing).
            %   - allMsParam: single parameter name string for the
            %       pooled/all-muscle plot, or [] to skip it.
            %   - dataName: string tag included in figure titles.
            %   - saveResAndFigure: logical, whether to save each figure (as
            %       .fig and .png) into resDir.
            %   - resDir: destination directory for saved figures.
            %   - titleSuffix: string appended to figure titles/filenames.
            %   - msNames: OPTIONAL cell array parallel to byMsParams, used
            %       for prettier filenames; defaults to byMsParams itself.
            %
            % See also: adaptationData.plotAvgTimeCourse
            
            %set up default arg
            if nargin < 9 
                msNames = [];
            end

            for indivFlag = [0,1]
                binwidth=1; %Window of the running average
                trialMarkerFlag=1; %1 if you want to separete the time course by trial 0 to separece by condition 
                % indivFRlag=1; %0 to plot group mean 1 to plot indiv subjects
                indivSubs=[]; %Use when you want to plot a specidfic subject in a group 
                colorOrder=[]; %Let the function take care of this at least you wanted in a specific set of color then by my guess and add the list here
                biofeedback= 0; % At least that you are providing with biofeedback to the subject
                removeBiasFlag=0; %if you want to remove bias 
                filterFlag=[];
                plotHandles=[];
                alignIni=0;% 100 %forAdapt1st100 and AdaptPost_1st100Last40; %0 %for AllConds_exceptShort
                alignEnd=0;  %40 %for AdaptPost_1st100Last40; %0 %for Adapt1st100 and AllConds_exceptShort
                conditions = {'OGBase','TMBase','TMFast','Adaptation','OGPost','TMPost'};
                condSaveTag = ['OGBaseTMBaseTMFastAdaOGPostTMPost ' dataName];
                adaptData=cellfun(@(x) x.adaptData,{dataOA.Pre,dataOA.Post,...
                    dataYA.Pre,dataYA.Post},'UniformOutput',false); %Notice that adaptDataGroups(1) decide that I only want to plot the CG group 
                labels={'OAPre','OAPost','YAPre','YAPost'}; %Groups names alignIni=100; %  # strides align at the beginning of the trial (PLAY with it as see what happens) 
                
                avg = {}; indiv = {}; 
                %this is reset after each indivFlag loop, but this is ok because whether or not indiv flag is on/off the data returned is the same.
                if ~isempty(allMsParam)
                    [f,avg{end+1},indiv{end+1}] = adaptationData.plotAvgTimeCourse(adaptData,{allMsParam},...
                            conditions,binwidth,trialMarkerFlag,indivFlag,indivSubs,colorOrder,biofeedback,removeBiasFlag,...
                            labels,filterFlag,plotHandles,alignEnd,alignIni);
                    sgtitle([condSaveTag ' BiasRemove' num2str(removeBiasFlag) ' ' titleSuffix])
                    yline(0)
                    if saveResAndFigure
                        set(gcf,'renderer','painters')
                        saveas(f,[resDir 'bothlegs_TimeCourse_Bin_' num2str(binwidth) '_removebias_' num2str(removeBiasFlag) condSaveTag '_bothlegs_' titleSuffix '_indiv' num2str(indivFlag)])
                        saveas(f,[resDir 'bothlegs_TimeCourse_Bin_' num2str(binwidth) '_removebias_' num2str(removeBiasFlag) condSaveTag '_bothlegs_' titleSuffix '_indiv' num2str(indivFlag)],'png')
                    end
                end
                
                % plot by muscle
                for subgrp = 1:4
                    %if params is in a column will overlay in 1 figure, if it's in a row
                    %will be in subplots
                    [f,avg{end+1},indiv{end+1}] = adaptationData.plotAvgTimeCourse(adaptData,byMsParams([1:5] + 5*(subgrp-1))',...
                        conditions,binwidth,trialMarkerFlag,indivFlag,indivSubs,colorOrder,biofeedback,removeBiasFlag,...
                        labels,filterFlag,plotHandles,alignEnd,alignIni);
                    sgtitle([condSaveTag ' BiasRemove' num2str(removeBiasFlag) ' ' titleSuffix])
                    yline(0)
                    if saveResAndFigure
                        set(gcf,'renderer','painters')
                        if ~isempty(msNames)
                            labelsuffx = strjoin(msNames([1:5] + 5*(subgrp-1))');
                        else
                            labelsuffx = strjoin(byMsParams([1:5] + 5*(subgrp-1))');
                        end
                        labelsuffx = regexprep(regexprep(labelsuffx,'_s_L2normPercentUnit',''),'Norm','');
                        saveas(f,[resDir 'TimeCourse_Bin_' num2str(binwidth) '_removebias_' num2str(removeBiasFlag) condSaveTag '_' labelsuffx '_' titleSuffix '_indiv' num2str(indivFlag)])
                        saveas(f,[resDir 'TimeCourse_Bin_' num2str(binwidth) '_removebias_' num2str(removeBiasFlag) condSaveTag '_' labelsuffx '_' titleSuffix '_indiv' num2str(indivFlag)],'png')
                    end
                end
                
                if isfield(dataOA, 'Practice') && isfield(dataYA, 'Practice')
                % plot the practice session
                condSaveTag = ['all_prac_common ' dataName];
                adaptData=cellfun(@(x) x.adaptData,{dataOA.Practice,dataYA.Practice,...
                    },'UniformOutput',false); %Notice that adaptDataGroups(1) decide that I only want to plot the CG group 
                labels={'OAPractice','YAPractice'}; %Groups names alignIni=100; %  # strides align at the beginning of the trial (PLAY with it as see what happens) 
                conditions = adaptData{1}{1}.metaData.conditionName;
                %exclude conditions that are not present in all subs (due
                %to data collection or processing issues)
                conditions(ismember(conditions,{'TMTiedMid3','Adaptation3','OGPost3','TMPost','TMSlow','TMTiedMid6','PosShort'})) = [];
                %first plot the overall, raw or percentage depends on the
                %individual muscle parameter
                if ~isempty(allMsParam)
                    [f,avg{end+1},indiv{end+1}] = adaptationData.plotAvgTimeCourse(adaptData,{allMsParam},...
                            conditions,binwidth,trialMarkerFlag,indivFlag,indivSubs,colorOrder,biofeedback,removeBiasFlag,...
                            labels,filterFlag,plotHandles,alignEnd,alignIni);
                    sgtitle([condSaveTag ' BiasRemove' num2str(removeBiasFlag)  ' ' titleSuffix])
                    yline(0)
                    if saveResAndFigure
                        set(gcf,'renderer','painters')
                        saveas(f,[resDir 'bothlegs_TimeCourse_Bin_' num2str(binwidth) '_removebias_' num2str(removeBiasFlag) condSaveTag '_bothlegs' titleSuffix '_indiv' num2str(indivFlag)])
                        saveas(f,[resDir 'bothlegs_TimeCourse_Bin_' num2str(binwidth) '_removebias_' num2str(removeBiasFlag) condSaveTag '_bothlegs' titleSuffix '_indiv' num2str(indivFlag)],'png')
                    end
                end
                
                %plot by muscle
                for subgrp = 1:4
                    %if params is in a column will overlay in 1 figure, if it's in a row
                    %will be in subplots
                    [f,avg{end+1},indiv{end+1}] = adaptationData.plotAvgTimeCourse(adaptData,byMsParams([1:5] + 5*(subgrp-1))',...
                        conditions,binwidth,trialMarkerFlag,indivFlag,indivSubs,colorOrder,biofeedback,removeBiasFlag,...
                        labels,filterFlag,plotHandles,alignEnd,alignIni);
                    sgtitle([condSaveTag ' BiasRemove' num2str(removeBiasFlag) ' ' titleSuffix])
                    yline(0)
                    if saveResAndFigure
                        set(gcf,'renderer','painters')
                        if ~isempty(msNames)
                            labelsuffx = strjoin(msNames([1:5] + 5*(subgrp-1))');
                        else
                            labelsuffx = strjoin(byMsParams([1:5] + 5*(subgrp-1))');
                        end
                        labelsuffx = regexprep(regexprep(labelsuffx,'_s_L2normPercentUnit',''),'Norm','');
                        saveas(f,[resDir 'TimeCourse_Bin_' num2str(binwidth) '_removebias_' num2str(removeBiasFlag) condSaveTag '_' labelsuffx '_' titleSuffix '_indiv' num2str(indivFlag)])
                        saveas(f,[resDir 'TimeCourse_Bin_' num2str(binwidth) '_removebias_' num2str(removeBiasFlag) condSaveTag '_' labelsuffx '_' titleSuffix '_indiv' num2str(indivFlag)],'png')
                    end
                end
                end % no Practice session (e.g. the Pre/Post-only upload data): skip its plots
            end
        end

        
        function f = plotRemovalRatio(rmStatsBySub, rmStatsBySubInAdaptBase, rmStatsTable, ...
                              msName, groupNameFormatted, visitNameFormatted, outlierMethod)
            %PLOTREMOVALRATIO Build two 2x2-figure sets (raw per-subject scatter,
            %and group/visit summary scatter) of removal ratio by muscle, split
            %into "fast" and "slow" leg muscle columns, once for all strides and
            %once restricted to Adaptation/TMFast/TMBase strides. Returns
            %f(dt, fig): f(:,1) = raw figures, f(:,2) = summary figures.
            %
            % Examples:
            % f = aiFindBadMuscleHelper.plotRemovalRatio(rmStatsBySub, rmStatsBySubInAdaptBase, ...
            %   rmStatsTable, msName, groupNameFormatted, visitNameFormatted, outlierMethod)
            %
            % [OUTPUTARGS]
            %   - f: 2x2 array of figure handles. f(1,1)/f(2,1): raw
            %       per-subject scatter (all strides / adaptation-base only),
            %       one row of subplots per muscle, one column each for
            %       fast- and slow-leg muscles. f(1,2)/f(2,2): matching
            %       group x visit summary scatter figures built from
            %       rmStatsTable's RatioRmdStrides columns.
            %
            % [INPUTARGS]
            %   - rmStatsBySub: [group x visit x subject x muscle x 3] array,
            %       see removeBadMsFromNorm.
            %   - rmStatsBySubInAdaptBase: same shape as rmStatsBySub, see
            %       removeBadMsFromNorm.
            %   - rmStatsTable: table from formatRmStatsTable; only the
            %       YA/OA Pre/Practice/Post RatioRmdStrides columns (minus
            %       the trailing Sum/Avg rows) are used, for the summary
            %       figures.
            %   - msName: cell array of muscle names; names starting with
            %       'f' are plotted as "fast" leg, names starting with 's'
            %       as "slow" leg (column split for both figure types).
            %   - groupNameFormatted: see removeBadMsFromNorm; also used
            %       directly for the legend.
            %   - visitNameFormatted: see removeBadMsFromNorm; also used
            %       directly for the legend.
            %   - outlierMethod: emgAnalysis.rmOutlierMtd enum, used only to
            %       annotate the figures' sgtitle.
            %
            % See also: aiFindBadMuscleHelper.formatRmStatsTable
            
            dataType = {'All','InAdaptBase'};
            f = gobjects(numel(dataType), 2);
        
            for dt = 1:numel(dataType)
                data = rmStatsBySub;
                if dt == 2, data = rmStatsBySubInAdaptBase; end
        
                dataSummary = rmStatsTable{1:end-2, ...
                    {'YAPre RatioRmdStrides','YAPractice RatioRmdStrides','YAPost RatioRmdStrides', ...
                     'OAPre RatioRmdStrides','OAPractice RatioRmdStrides','OAPost RatioRmdStrides'}};
        
                fastColIdx = find(startsWith(msName,'f'));
                slowColIdx = find(startsWith(msName,'s'));
        
                [nGroups, nVisits, nSubjects, ~, ~] = size(data);
                dataTypeIdx = 3;
                nRows       = max(numel(fastColIdx), numel(slowColIdx));
        
                % ── STYLE ─────────────────────────────────────────────────────────────
                groupColors   = lines(nGroups);
                markerList    = {'o','s','^','d','v','p','h','*','+','x'};
                jitterAmt     = 0.12;
                subjectGap    = 2;
                groupSpacingS = 0.15;
                rng(0);
        
                FONT_AX    = 10;
                FONT_COL   = 11;
                FONT_SGTIT = 10;
                MRK_RAW    = 18;
                MRK_SUMM   = 30;
        
                subjXOffset = @(g) (g-1) * (nSubjects + subjectGap);
                totalSpanX  = nGroups*nSubjects + (nGroups-1)*subjectGap;
        
                % ── LAYOUT ────────────────────────────────────────────────────────────
                leftMgn  = 0.09;
                rightMgn = 0.01;
                topMgn   = 0.07;
                botMgn   = 0.10;
                colGap   = 0.05;
                rowGap   = 0.025;   % <-- increased for clearer row separation
        
                totalW  = 1 - leftMgn - rightMgn - colGap;
                colW    = totalW / 2;
                totalH  = 1 - topMgn - botMgn;
                rowH    = (totalH - (nRows-1)*rowGap) / nRows;
                colLeft = [leftMgn,  leftMgn + colW + colGap];
                rowBot  = @(r) 1 - topMgn - r*rowH - (r-1)*rowGap;
        
                sgStr = sprintf('Remove Ratio – %s  |  Outlier: %s', ...
                                dataType{dt}, char(outlierMethod));
        
                colDef = {fastColIdx, slowColIdx};
        
                legendHandles = gobjects(nGroups + nVisits, 1);
                legendLabels  = [groupNameFormatted(:); visitNameFormatted(:)];
        
                % ══════════════════════════════════════════════════════════════════════
                %  FIGURE 1 – RAW DATA
                % ══════════════════════════════════════════════════════════════════════
                f(dt,1) = figure('Color','w','Units','normalized', ...
                                 'Position',[0 0 1 1], ...
                                 'Name', sprintf('Raw – %s', dataType{dt}));
        
                rawAx      = gobjects(nRows, 2);
                rawHeaders = {'Fast – Raw', 'Slow – Raw'};
                legendBuilt = false;
        
                for col = 1:2
                    muscleArr = colDef{col};
                    for r = 1:numel(muscleArr)
                        mIdx      = muscleArr(r);
                        isBot     = (r == numel(muscleArr));
                        isTopLeft = (col == 1 && r == 1);
        
                        ax = axes('Position', [colLeft(col), rowBot(r), colW, rowH]); %#ok<LAXES>
                        rawAx(r, col) = ax;
                        hold(ax,'on');
        
                        for g = 1:nGroups
                            xBase = subjXOffset(g);
                            for v = 1:nVisits
                                vals = squeeze(data(g, v, :, mIdx, dataTypeIdx));
                                xPos = xBase + (1:nSubjects)' + (rand(nSubjects,1)-0.5)*jitterAmt;
                                h = scatter(ax, xPos, vals, MRK_RAW, ...
                                    'Marker',          markerList{v}, ...
                                    'MarkerEdgeColor', groupColors(g,:), ...
                                    'MarkerFaceColor', groupColors(g,:), ...
                                    'MarkerFaceAlpha', 0.45, ...
                                    'LineWidth',       0.8);
        
                                if isTopLeft && ~legendBuilt
                                    if v == 1,  legendHandles(g)         = h; end
                                    if g == 1,  legendHandles(nGroups+v) = h; end
                                end
                            end
                        end
                        if isTopLeft, legendBuilt = true; end
        
                        % Vertical group separators
                        for g = 1:nGroups-1
                            xline(ax, subjXOffset(g)+nSubjects+subjectGap/2, '--', ...
                                  'Color',[0.80 0.80 0.80],'LineWidth',0.6,'HandleVisibility','off');
                        end
        
                        allTicks = [];
                        for g = 1:nGroups
                            allTicks = [allTicks, subjXOffset(g)+(1:nSubjects)]; %#ok<AGROW>
                        end
        
                        set(ax, 'XLim',   [0.5, totalSpanX+0.5], ...
                                'XTick',  allTicks, ...
                                'Box',    'off', 'TickDir','out', ...
                                'FontSize', FONT_AX, ...
                                'XGrid',  'off', 'YGrid', 'off');
        
                        if isBot
                            lbls = repmat(arrayfun(@num2str,1:nSubjects,'UniformOutput',false),1,nGroups);
                            set(ax,'XTickLabel',lbls,'XTickLabelRotation',0);
                            xlabel(ax,'Subject index','FontSize',FONT_AX);
                        else
                            set(ax,'XTickLabel',{});
                        end
        
                        ylabel(ax, msName{mIdx}, 'FontSize',FONT_AX,'FontWeight','bold', ...
                               'Rotation',0,'HorizontalAlignment','right','VerticalAlignment','middle');
                        if r == 1
                            title(ax, rawHeaders{col}, 'FontSize',FONT_COL,'FontWeight','bold');
                        end
                        hold(ax,'off');
                    end
                end
        
                % ── Force dynamic y-limits on every valid axis, THEN link ─────────────
                for col = 1:2
                    for r = 1:nRows
                        if isvalid(rawAx(r,col))
                            ylim(rawAx(r,col), 'auto');   % let MATLAB scale to actual data
                        end
                    end
                end
                for col = 1:2
                    v = rawAx(:,col); v = v(isvalid(v));
                    % if numel(v) > 1, linkaxes(v,'y'); end
                end
        
                % Group name labels under bottom row (after linkaxes so ylim is final)
                for col = 1:2
                    muscleArr = colDef{col};
                    botAx  = rawAx(numel(muscleArr), col);
                    yL     = ylim(botAx);
                    yPos   = yL(1) - 0.28*(yL(2)-yL(1));
                    for g = 1:nGroups
                        xC = subjXOffset(g) + (nSubjects+1)/2;
                        text(botAx, xC, yPos, groupNameFormatted{g}, ...
                             'HorizontalAlignment','center','FontSize',FONT_AX+1, ...
                             'Color',groupColors(g,:),'FontWeight','bold','Clipping','off');
                    end
                end
        
                % lgd = legend(rawAx(1,1), legendHandles, legendLabels, ...
                %              'Location','northwest','Box','on', ...
                %              'FontSize',FONT_AX-1,'NumColumns',5);
                % 
                sgtitle(f(dt,1), sgStr, 'FontSize',FONT_SGTIT,'FontWeight','bold');
        
                % ══════════════════════════════════════════════════════════════════════
                %  FIGURE 2 – SUMMARY
                % ══════════════════════════════════════════════════════════════════════
                f(dt,2) = figure('Color','w','Units','normalized', ...
                                 'Position',[0 0 1 1], ...
                                 'Name', sprintf('Summary – %s', dataType{dt}));
        
                summAx      = gobjects(nRows, 2);
                summHeaders = {'Fast – Summary', 'Slow – Summary'};
                halfSpan    = (nGroups-1)/2 * groupSpacingS;
                legendBuilt = false;
        
                for col = 1:2
                    muscleArr = colDef{col};
                    for r = 1:numel(muscleArr)
                        mIdx      = muscleArr(r);
                        isBot     = (r == numel(muscleArr));
                        isTopLeft = (col == 1 && r == 1);
        
                        ax2 = axes('Position', [colLeft(col), rowBot(r), colW, rowH]); %#ok<LAXES>
                        summAx(r, col) = ax2;
                        hold(ax2,'on');
        
                        for g = 1:nGroups
                            grpOffset = (g - (nGroups+1)/2) * groupSpacingS;
                            for v = 1:nVisits
                                summCol = (g-1)*nVisits + v;
                                val     = dataSummary(mIdx, summCol);
                                h = scatter(ax2, v+grpOffset, val, MRK_SUMM, ...
                                    'Marker',          markerList{v}, ...
                                    'MarkerEdgeColor', groupColors(g,:), ...
                                    'MarkerFaceColor', groupColors(g,:), ...
                                    'MarkerFaceAlpha', 0.85, ...
                                    'LineWidth',       1.1);
        
                                if isTopLeft && ~legendBuilt
                                    if v == 1,  legendHandles(g)         = h; end
                                    if g == 1,  legendHandles(nGroups+v) = h; end
                                end
                            end
                        end
                        if isTopLeft, legendBuilt = true; end
        
                        set(ax2, 'XLim',  [0.5-halfSpan, nVisits+0.5+halfSpan], ...
                                 'XTick', 1:nVisits, ...
                                 'Box',   'off', 'TickDir','out', ...
                                 'FontSize', FONT_AX, ...
                                 'XGrid','off','YGrid','off');
        
                        if isBot
                            set(ax2,'XTickLabel',visitNameFormatted,'XTickLabelRotation',20);
                            xlabel(ax2,'Visit','FontSize',FONT_AX);
                        else
                            set(ax2,'XTickLabel',{});
                        end
        
                        ylabel(ax2, msName{mIdx}, 'FontSize',FONT_AX,'FontWeight','bold', ...
                               'Rotation',0,'HorizontalAlignment','right','VerticalAlignment','middle');
                        if r == 1
                            title(ax2, summHeaders{col}, 'FontSize',FONT_COL,'FontWeight','bold');
                        end
                        hold(ax2,'off');
                    end
                end
        
                % ── Force dynamic y-limits on every valid axis, THEN link ─────────────
                for col = 1:2
                    for r = 1:nRows
                        if isvalid(summAx(r,col))
                            ylim(summAx(r,col), 'auto');   % let MATLAB scale to actual data
                        end
                    end
                end
                for col = 1:2
                    v = summAx(:,col); v = v(isvalid(v));
                    if numel(v) > 1, linkaxes(v,'y'); end
                end
        
                lgd2 = legend(summAx(1,1), legendHandles, legendLabels, ...
                              'Location','northwest','Box','on', ...
                              'FontSize',FONT_AX-1,'NumColumns',5);
                
                sgtitle(f(dt,2), sgStr, 'FontSize',FONT_SGTIT,'FontWeight','bold');
            end % dt
        end


        function [fh,data,subID] = plotExample(dataYAOrig, dataOAOrig, rmStatsBySubInAdaptBase, ...
                exMsName, gpIdx,visitIdx,mIdx, i,groupNameFormatted,visitNameFormatted,...
                OAIds, YAIds,threshold)
            %PLOTEXAMPLE Plot a single subject/muscle example across the whole
            %session (per-subinterval surface, EMG norm time series with threshold
            %line, and per-interval traces split by whether the stride was flagged
            %as an outlier), to visually sanity-check a chosen outlier threshold.
            %
            % Examples:
            % [fh, data, subID] = aiFindBadMuscleHelper.plotExample(dataYAOrig, dataOAOrig, ...
            %   rmStatsBySubInAdaptBase, 'sVM', 1, 1, mIdx, 7, groupNameFormatted, ...
            %   visitNameFormatted, OAIds, YAIds, 3.0)
            %
            % [OUTPUTARGS]
            %   - fh: figure handle with the 4 subplots described above.
            %   - data: strides x 12 matrix of the raw (non-normalized-to-L2norm)
            %       per-subinterval data for exMsName, concatenated across
            %       conditions with 50-stride NaN padding between conditions.
            %   - subID: the subject's ID string, read back from the underlying
            %       adaptData for a sanity check.
            %
            % [INPUTARGS]
            %   - dataYAOrig: unmodified (pre-removal) YA group data struct, used
            %       so the example reflects the raw data.
            %   - dataOAOrig: same as dataYAOrig, for the OA group.
            %   - rmStatsBySubInAdaptBase: array from removeBadMsFromNorm /
            %       removeBadMsData, used only to print this subject's existing
            %       adaptation-base removal ratio in the title.
            %   - exMsName: muscle name string (e.g. 'sVM') to plot.
            %   - gpIdx: integer index into groupNameFormatted selecting which
            %       group to pull.
            %   - visitIdx: integer index into visitNameFormatted selecting which
            %       visit to pull.
            %   - mIdx: logical/linear index into msName identifying the row of
            %       rmStatsBySubInAdaptBase to report in the title.
            %   - i: subject index as counted in the *full* OAIds/YAIds list
            %       (i_fullsample); internally offset by -1 for gpIdx==1 &
            %       visitIdx==1 & i>=5 to account for a subject (AUC05V01)
            %       missing from that specific group/visit's adaptData array.
            %   - groupNameFormatted: see removeBadMsFromNorm.
            %   - visitNameFormatted: see removeBadMsFromNorm.
            %   - OAIds: see removeBadMsFromNorm.
            %   - YAIds: see removeBadMsFromNorm.
            %   - threshold: scalar EMG-norm threshold plotted as a reference
            %       line and used to split strides into outlier/non-outlier for
            %       the bottom two subplots.
            %
            % [NOTES]
            %   - the AUC05V01 offset (line with "i = i -1") is hardcoded to
            %       gpIdx==1 & visitIdx==1 only; verify this still matches the
            %       current dataset before reusing for other cohorts.
            %
            % See also: aiFindBadMuscleHelper.removeBadMsFromNorm, aiFindBadMuscleHelper.removeBadMsData
            
            i_fullsample = i; %this includes AUC05
            if gpIdx == 1 && visitIdx == 1 && i >= 5 %AUCV01
                i = i -1; %off set by 1 to go back to the data struct (the data struct doesn't include AUC05V01
            end
            curdata = eval(['data' groupNameFormatted{gpIdx} 'Orig.' visitNameFormatted{visitIdx} '.adaptData{i};']);
            if ~strcmpi(eval([groupNameFormatted{gpIdx} 'Ids(i_fullsample)']),curdata.subData.ID(1:end-3))
                error('ID mismatch')
            end
            paramCol = contains(curdata.data.labels,['Norm' exMsName]) & (~contains(curdata.data.labels,'L2norm'));
            % curdata.data.labels(paramCol)
            
            %get data per condition with nan padding of 50 strides in between
            data = [curdata.getParamInCond(curdata.data.labels(paramCol),'OGBase');...
                nan(50,12);... 
                curdata.getParamInCond(curdata.data.labels(paramCol),'TMFast');...
                nan(50,12);... 
                curdata.getParamInCond(curdata.data.labels(paramCol),'TMBase');...
                nan(50,12);... 
                curdata.getParamInCond(curdata.data.labels(paramCol),'Adaptation');...
                nan(50,12);... 
                curdata.getParamInCond(curdata.data.labels(paramCol),'OGPost');...
                nan(50,12);... 
                curdata.getParamInCond(curdata.data.labels(paramCol),'TMPost');...
                ];
            
            [X, Y] = meshgrid(1:size(data,1),1:size(data,2));  %meshgrid y,x
            fh=figure('Units','Normalized','OuterPosition',[0 0 1 1]);
            subplot(4,1,1); hold on;
            surf(X, Y, data', 'EdgeColor', 'none');
            subID = curdata.subData.ID;
            sgtitle(sprintf('%s %s with removal in adapt and base %.2f',subID, exMsName,...
                rmStatsBySubInAdaptBase(gpIdx,visitIdx,i_fullsample,mIdx,3)));
            
            % map = emgAnalysis.emgRegressionHelper.setupColormap();
            % colormap(map);
            % Set colormap limits to the data limits
            cmin = min(data(:));
            cmax = max(data(:));
            caxis([cmin cmax]);
            % caxis([-cmax cmax]);
            colorbar;
           
            xlabel('stride interval (1:12)');
            ylabel('Strides');
            zlabel([exMsName 'percent unit']);
            view(0,90)

            subplot(4,1,2); hold on
            normCol = contains(curdata.data.labels,['Norm' exMsName]) & (endsWith(curdata.data.labels,'L2normPercentUnit'));
            dataNorm1 = [curdata.getParamInCond(curdata.data.labels(normCol),'OGBase');...
                nan(50,1);...
                curdata.getParamInCond(curdata.data.labels(normCol),'TMFast');...
                nan(50,1);...
                curdata.getParamInCond(curdata.data.labels(normCol),'TMBase');...
                nan(50,1);...
                curdata.getParamInCond(curdata.data.labels(normCol),'Adaptation');...
                nan(50,1);];
            dataNorm2 = [...
                curdata.getParamInCond(curdata.data.labels(normCol),'OGPost');...
                nan(50,1);... 
                curdata.getParamInCond(curdata.data.labels(normCol),'TMPost');...
                ];
            plot([dataNorm1;dataNorm2]);
            ylabel('||EMG|| percent unit');
            hold on;
            yline(threshold,'k--','DisplayName',sprintf('NormThreshold=%f',threshold));
            xlabel('Strides over session');
            legend()

            subplot(4,1,3);
            data1 = data(1:length(dataNorm1),:);
            outlierRows = (dataNorm1 >=threshold);
            plot(data1(outlierRows,:)','--');
            hold on
            plot(data1(~outlierRows,:)');
            title(sprintf('OGBase TMFast TMBase Adapt (dashed: norm>%f)',threshold));
            ylabel('data in % unit')
            xlabel('Subinterval of Strides');

            subplot(4,1,4);
            data2 = data(length(dataNorm1)+1:end,:);
            outlierRows = (dataNorm2 >=threshold);
            plot(data2(outlierRows,:)','--','DisplayName','Norm>10');
            hold on
            plot(data2(~outlierRows,:)','DisplayName','Norm<=10');
            title(sprintf('OGPost TMPost (dashed: norm>%f)',threshold))
            ylabel('data in % unit')
            xlabel('Subinterval of Strides');
            % legend();
        end
    end
end
