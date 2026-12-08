%Find a good condition to remove bias from, the bias removal condition
%should have similar activation magnitude as the epoch of interests (early
%adapt and SS in this case).
%First, normalize everything against the chosen normalization condition
%from the previous step. Then check the magnitude in the normalized unit. 

%% Step 0. Set up path to load and save data
close all; clear all; clc

saveResAndFigure     = true;

%% Load data
[OAIds, YAIds,studies,groupNameFormatted,visitNameFormatted,groupResDirByVist, resDir,dataPath, dataOAOrig, dataYAOrig]=emgAnalysis.loadGroupData();
resDir = [resDir filesep 'findBestUnbiasCond' filesep];
if saveResAndFigure && (~isfolder(resDir))
    mkdir(resDir)
end

if saveResAndFigure
    dateStamp     = char(datetime);
    dateStamp     = regexprep(dateStamp,{' ',':'},{'-','-'});
    diaryFileName = [resDir filesep 'log-find-stable-unbiascond-' ...
        dateStamp '.log'];
    diary(diaryFileName)
end

%% 1. Get normalized data
%raw data is format muscle_s (e.g., fTA_s), normalized data in format
%NormsTA_s 1
newLabelPrefix=([strcat('Normf',emgAnalysis.emgConsts.yaMuscleOrder) strcat('Norms',emgAnalysis.emgConsts.yaMuscleOrder)]);
%all fast labels have alignment messed up. 
fastIdx = startsWith(newLabelPrefix,'Normf');
newLabelPrefix = strcat(newLabelPrefix,'_s');
[ep, lateAdaEp, earlyAdaEp,refEp,OGBaseEp,OGPostEarlyEp, TMPostEarlyEp] = ...
    emgAnalysis.emgRegressionHelper.getEpochs(emgAnalysis.emgConsts.studyIDYA, emgAnalysis.emgConsts.visitNumYA);
tmfastEp = ep{1}(strcmp(ep{1}.Properties.ObsNames,'TMFast_{Late}'),:);

data = cell(2,3); %groupx sessions
alldata = cell(2,3);
for gp = 1:2
    for v = 1:3
        %labels is 12x20 (intervals x 20 muscles), dataE is 240x1x20 (240 labels x
        %1 epoch x 20 people), allData is a cell of epochs, each cell contains
        %40x240x20 (40 strides, 240 labels, and 20 people)  the dataE is summarized
        %over strides (using method defined in ep, often is nanmean)
        [data{gp,v},labels,alldata{gp,v}]=eval(['data' emgAnalysis.emgConsts.groupNameFormatted{gp} 'Orig.' , ...
            emgAnalysis.emgConsts.visitNameFormatted{v} '.getPrefixedEpochData(newLabelPrefix,[OGBaseEp;tmfastEp;refEp; earlyAdaEp{v}; lateAdaEp{v}],true);']); %Padding with NaNs
        Np=size(labels,1);
        %now change dataE to 12x20x1x20 = intervals x muscles x epoch x subjects
        data{gp,v}=reshape(data{gp,v},Np,length(newLabelPrefix),size(data{gp,v},2),size(data{gp,v},3));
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

%% 2. Now compare magnitude similarity of epochs of interests (ealryAda, steady states) vs baseline choices (TMBase, TMFast, or OGBase)
%this would focus mainly on the range, as long as range is similar this
%gives reasonable subtraction results.
% =========================================================================
%  Epoch-comparison figures + ranking
%  data  : {nGroups x nVisits} cell, each = [intervals x muscles x epochs x subjects]
%  commonMuscles, visitNames, groupNames, epochNames : cell arrays of strings
%
%  Figures  : 1 per muscle per group
%             Row order: epoch 4,5,1,2,3
%             Cols 1-3  : timeseries per visit (all rows)
%             Cols 4-7  : relative-change boxplots (rows 3-5 only)
%               Col 4: (rng(e4)-rng(eX))/rng(e4)  per visit
%               Col 5: (mn(e4) -mn(eX)) /mn(e4)   per visit
%               Col 6: (rng(e5)-rng(eX))/rng(e5)  per visit
%               Col 7: (mn(e5) -mn(eX)) /mn(e5)   per visit
%             where eX = epoch of the current row (epochs 1, 2, or 3)
%
%  Ranking  : epochs 1-3 ranked per muscle per group on 6 criteria
%               Criteria 1-3 : |% change in range vs epoch4|, one per visit
%               Criteria 4-6 : |% change in range vs epoch5|, one per visit
%             Smallest absolute value = rank 1 (best)
%% =========================================================================
commonMuscles = regexprep(newLabelPrefix,'_s','');
visitNames = emgAnalysis.emgConsts.visitNameFormatted;
groupNames = emgAnalysis.emgConsts.groupNameFormatted;
epochNames = {'OGBase','TMFast','TMBase','EarlyAda','LateAda'};

epochOrder    = [4, 5, 1, 2, 3];
refEpochs     = [4, 5];
compRowsDisp  = [3, 4, 5];
compEpochs    = epochOrder(compRowsDisp);   % = [1 2 3]

scatterJitter = 0.08;
boxLineWidth  = 1.6;
meanLineWidth = 2.5;
subjLineWidth = 1.0;
alphaShade    = 0.15;

nGroups       = size(data, 1);
nVisits       = size(data, 2);
[nIntervals, nMuscles, nEpochsTotal, ~] = size(data{1,1});

nCompEpochs   = numel(compEpochs);          % 3  (epochs 1-3)
nCriteria     = nVisits * numel(refEpochs); % 6  (3 visits x 2 refs)

%% =========================================================================
%  SECTION 1 — FIGURES
%% =========================================================================
for m = 1:nMuscles
    for g = 1:nGroups

    nSubj_g    = size(data{g,1}, 4);
    subjColors = lines(nSubj_g);
        %% ------------------------------------------------------------------
        %  Pre-compute per-subject range and mean for every epoch x visit
        %% ------------------------------------------------------------------
        rangeES = cell(nEpochsTotal, nVisits);
        meanES  = cell(nEpochsTotal, nVisits);

        for e = 1:nEpochsTotal
            for v = 1:nVisits
                ts = squeeze(data{g,v}(:, m, e, :));
                if nSubj_g == 1, ts = ts(:); end
                rng_s  = NaN(nSubj_g, 1);
                mean_s = NaN(nSubj_g, 1);
                for s = 1:nSubj_g
                    col = ts(:,s);
                    if any(~isnan(col))
                        rng_s(s)  = max(col,[],'omitnan') - min(col,[],'omitnan');
                        mean_s(s) = mean(col, 'omitnan');
                    end
                end
                rangeES{e,v} = rng_s;
                meanES{e,v}  = mean_s;
            end
        end

        %% ------------------------------------------------------------------
        %  Figure
        %% ------------------------------------------------------------------
        nRows = numel(epochOrder);
        nCols = 7;

        fig = figure('Color','w', ...
                     'Position', [40, 40, 2050, max(300, 200*nRows) + 110]);

        t_layout = tiledlayout(nRows, nCols, ...
                               'TileSpacing','compact', 'Padding','compact');

        title(t_layout, ...
              sprintf('Group: %s  |  Muscle: %s  |  Comparisons vs %s & %s', ...
                      groupNames{g}, commonMuscles{m}, ...
                      epochNames{refEpochs(1)}, epochNames{refEpochs(2)}), ...
              'FontSize',12, 'FontWeight','bold');

        %make the axies with traces have the same y range, similarly for
        %the norm difference axis
        emgTraceAxs = {}; normDiffAxs = {};
        for rowIdx = 1:nRows

            e          = epochOrder(rowIdx);
            isCompRow  = ismember(rowIdx, compRowsDisp);
            eX         = e;

            %% Columns 1-3: timeseries per visit
            for v = 1:nVisits
                ax = nexttile(t_layout, (rowIdx-1)*nCols + v);
                emgTraceAxs{end+1} = ax;
                hold(ax,'on');

                ts = squeeze(data{g,v}(:, m, e, :));
                if nSubj_g == 1, ts = ts(:); end

                for s = 1:nSubj_g
                    col = ts(:,s);
                    if all(isnan(col)), continue; end
                    plot(ax, 1:nIntervals, col, '-', ...
                         'Color', [subjColors(s,:), 0.55], ...
                         'LineWidth', subjLineWidth);
                end

                gmean = mean(ts, 2, 'omitnan');
                gsd   = std(ts,  0, 2, 'omitnan');
                xFill = [1:nIntervals, nIntervals:-1:1];
                yFill = [(gmean+gsd)', fliplr((gmean-gsd)')];
                if ~any(isnan(yFill))
                    fill(ax, xFill, yFill, [0.15 0.15 0.15], ...
                         'FaceAlpha',alphaShade, 'EdgeColor','none');
                end
                plot(ax, 1:nIntervals, gmean, 'k-', 'LineWidth',meanLineWidth);

                xlabel(ax,'Interval','FontSize',8);
                if v == 1
                    ylabel(ax, epochNames{e}, 'FontSize',9, 'FontWeight','bold');
                end
                if rowIdx == 1
                    title(ax, visitNames{v}, 'FontSize',9, 'FontWeight','bold');
                end
                box(ax,'off'); set(ax,'TickDir','out');
            end

            %% Cols 4-7: comparison plots — rows 3-5 only
            %for row 1 and 2, simply look over the tiles so that we have
            %the right handle of the sub figure, but skip the plotting
            if ~isCompRow
                for col = 4:nCols
                    axH = nexttile(t_layout, (rowIdx-1)*nCols + col);
                    axis(axH,'off');
                end
                continue
            end

            %% Build [nSubj x nVisits] relative-change matrices
            dRangeRef1 = NaN(nSubj_g, nVisits);
            dMeanRef1  = NaN(nSubj_g, nVisits);
            dRangeRef2 = NaN(nSubj_g, nVisits);
            dMeanRef2  = NaN(nSubj_g, nVisits);

            for v = 1:nVisits
                r1 = rangeES{refEpochs(1), v};
                r2 = rangeES{refEpochs(2), v};
                m1 = meanES{refEpochs(1),  v};
                m2 = meanES{refEpochs(2),  v};
                rX = rangeES{eX, v};
                mX = meanES{eX,  v};

                dRangeRef1(:,v) = (r1 - rX) ./ abs(r1);
                dMeanRef1(:,v)  = (m1 - mX) ./ abs(m1);
                dRangeRef2(:,v) = (r2 - rX) ./ abs(r2);
                dMeanRef2(:,v)  = (m2 - mX) ./ abs(m2);
            end

            colSpecs = { ...
                dRangeRef1, 'Rel.\Deltarange', ...
                    sprintf('Range(x-%s)/(abs(%s))', ...
                            epochNames{refEpochs(1)},epochNames{refEpochs(1)}); ...
                dMeanRef1,  'Rel.\Deltamean', ...
                    sprintf('Mean(x-%s)/(abs(%s))', ...
                            epochNames{refEpochs(1)},epochNames{refEpochs(1)}); ...
                dRangeRef2, 'Rel.\Deltarange', ...
                    sprintf('Range(x-%s)/(abs(%s))', ...
                            epochNames{refEpochs(2)},epochNames{refEpochs(2)}); ...
                dMeanRef2,  'Rel.\Deltamean', ...
                    sprintf('Mean(x-%s)/(abs(%s))', ...
                            epochNames{refEpochs(2)},epochNames{refEpochs(2)}); ...
            };

            for colOffset = 1:4
                colIdx = 3 + colOffset;
                ax = nexttile(t_layout, (rowIdx-1)*nCols + colIdx);
                normDiffAxs{end+1} = ax;
                hold(ax,'on');

                Dmat = colSpecs{colOffset, 1};
                ylbl = colSpecs{colOffset, 2};
                ttl  = colSpecs{colOffset, 3};

                validRows = ~all(isnan(Dmat), 2);
                if sum(validRows) >= 2
                    bh = boxplot(ax, Dmat(validRows,:), ...
                                 'Labels', visitNames(1:nVisits), ...
                                 'Widths', 0.42, 'OutlierSize', 0.1);
                    styleBoxplot(bh, [0.3 0.3 0.3], boxLineWidth);
                end

                jitter = (rand(nSubj_g,1)-0.5)*2*scatterJitter;
                for s = 1:nSubj_g
                    row = Dmat(s,:);
                    if any(isnan(row)), continue; end
                    xS = (1:nVisits) + jitter(s);
                    plot(ax, xS, row, '-o', ...
                         'Color',           subjColors(s,:), ...
                         'MarkerFaceColor', subjColors(s,:), ...
                         'MarkerEdgeColor', 'w', ...
                         'MarkerSize', 5.5, 'LineWidth', 1.3);
                end

                yline(ax, 0, '--', 'Color',[0.45 0.45 0.45], 'LineWidth',1);
                ylabel(ax, ylbl, 'FontSize',8);
                if rowIdx == compRowsDisp(1)
                    title(ax, ttl, 'FontSize',8, 'FontWeight','bold');
                end
                set(ax,'XTickLabelRotation',20,'TickDir','out');
                xlim(ax,[0.5, nVisits+0.5]);
                box(ax,'off');

                allY = Dmat(~isnan(Dmat));
                if numel(allY) >= 2
                    pad = 0.08*(max(allY)-min(allY)+eps);
                    ylim(ax,[min(allY)-pad, max(allY)+pad]);
                else
                    ylim(ax,'auto');
                end
            end  % colOffset

        end  % rows

        %% Subject legend
        dAx = axes(fig,'Visible','off','Position',[0 0 0.001 0.001]);
        hleg = gobjects(nSubj_g,1);
        legLabels = cell(nSubj_g,1);
        for s = 1:nSubj_g
            hleg(s) = plot(dAx, NaN, NaN, '-o', ...
                           'Color',subjColors(s,:), ...
                           'MarkerFaceColor',subjColors(s,:), ...
                           'LineWidth',1.3, 'MarkerSize',5);
            legLabels{s} = sprintf('Subj %d', s);
        end
        legend(dAx, legLabels, ...
               'Location','eastoutside','FontSize',8,'Box','off');
        linkaxes([emgTraceAxs{:}],'y');
        linkaxes([normDiffAxs{:}],'y');
        if saveResAndFigure
            saveas(fig,[resDir 'base_vs_adaEarLate_' groupNames{g} '_' commonMuscles{m}])
            saveas(fig,[resDir 'base_vs_adaEarLate_' groupNames{g} '_' commonMuscles{m}],'png')
        end
    end  % muscles
end  % groups


%% =========================================================================
% 3. Now also rank it to give me the best bias removal condition, the one  with the most similar range as epochs of interests
%(i.e., with smallest) normalized difference per visits for both conditions
%of interests.
%  SECTION 2 — EPOCH RANKING  (epochs 1-3 only)
%
%  6 criteria, all ranked ascending (smallest |value| = rank 1 = best):
%    Criteria 1-3 : |mean_subjects( (rng(e4,v)-rng(eX,v))/rng(e4,v) )|  v=1,2,3
%    Criteria 4-6 : |mean_subjects( (rng(e5,v)-rng(eX,v))/rng(e5,v) )|  v=1,2,3
%  NaN subjects excluded before scoring; NaN epoch scores → worst rank.
%% =========================================================================

% Criteria labels
criteriaLabels = cell(1, nCriteria);
for vi = 1:nVisits
    criteriaLabels{vi} = sprintf('|%%\Deltarng vs %s, %s|', ...
                                  epochNames{refEpochs(1)}, visitNames{vi});
    criteriaLabels{nVisits+vi} = sprintf('|%%\Deltarng vs %s, %s|', ...
                                          epochNames{refEpochs(2)}, visitNames{vi});
end

epochColLabels = arrayfun(@(e) sprintf('%s Total', epochNames{compEpochs(e)}), ...
                           1:nCompEpochs, 'UniformOutput',false);

%% --- Score and rank storage ---
allScores_rank = cell(1, nGroups);   % allScores_rank{g}(m, eIdx, c)
totalRanks_all = cell(1, nGroups);   % totalRanks_all{g}(m, eIdx)

for g = 1:nGroups

    nSubj_g = size(data{g,1}, 4);
    S    = zeros(nMuscles, nCompEpochs, nCriteria);
    TR   = zeros(nMuscles, nCompEpochs);

    for m = 1:nMuscles

        %% Pre-compute range per epoch x visit for this group/muscle
        rngMat = cell(nEpochsTotal, nVisits);
        for e = 1:nEpochsTotal
            for v = 1:nVisits
                ts = squeeze(data{g,v}(:, m, e, :));
                if nSubj_g == 1, ts = ts(:); end
                r = NaN(nSubj_g,1);
                for s = 1:nSubj_g
                    col = ts(:,s);
                    if any(~isnan(col))
                        r(s) = max(col,[],'omitnan') - min(col,[],'omitnan');
                    end
                end
                rngMat{e,v} = r;
            end
        end

        %% Compute scores for each compared epoch (1, 2, 3)
        scores = zeros(nCompEpochs, nCriteria);

        for ei = 1:nCompEpochs
            eX = compEpochs(ei);

            for vi = 1:nVisits
                % Criteria 1-3: vs epoch 4
                r_ref1 = rngMat{refEpochs(1), vi};
                r_X    = rngMat{eX, vi};
                delta1 = (r_ref1 - r_X) ./ abs(r_ref1);   % [nSubj x 1]
                scores(ei, vi) = safeScore(delta1, 'abs_mean');

                % Criteria 4-6: vs epoch 5
                r_ref2 = rngMat{refEpochs(2), vi};
                delta2 = (r_ref2 - r_X) ./ abs(r_ref2);
                scores(ei, nVisits+vi) = safeScore(delta2, 'abs_mean');
            end
        end

        S(m,:,:) = scores;

        %% Rank across compEpochs for each criterion (ascending, NaN → worst)
        ranks = rankIgnoreNaN_comp(scores, nCompEpochs);
        TR(m,:) = sum(ranks, 2)';

    end  % muscles

    allScores_rank{g} = S;
    totalRanks_all{g} = TR;
end

%% =========================================================================
%  RANKING SUMMARY FIGURES + COMMAND WINDOW PRINT
%% =========================================================================

%  Table layout:
%    Rows  : nMuscles * nGroups data rows  +  nGroups footer rows  +  1 combined row
%    Cols  : nCompEpochs totals  |  Best Epoch  |  Best Total Rank

nDataRows    = nMuscles * nGroups;
nFooterRows  = nGroups + 1;
nTableRows   = nDataRows + nFooterRows;
nTotalCols   = nCompEpochs + 2;

% Per-group and combined totals
groupTotal    = zeros(nGroups, nCompEpochs);
for g = 1:nGroups
    groupTotal(g,:) = sum(totalRanks_all{g}, 1);
end
combinedTotal = sum(groupTotal, 1);

tableData  = cell(nTableRows, nTotalCols);
rowLabels  = cell(nTableRows, 1);

for m = 1:nMuscles
    for g = 1:nGroups
        row = (m-1)*nGroups + g;
        for ei = 1:nCompEpochs
            tableData{row, ei} = totalRanks_all{g}(m, ei);
        end
        [bestVal, bestEI] = min(totalRanks_all{g}(m,:));
        tableData{row, nCompEpochs+1} = epochNames{compEpochs(bestEI)};
        tableData{row, nCompEpochs+2} = bestVal;
        rowLabels{row} = sprintf('  %s | %s', commonMuscles{m}, groupNames{g});
    end
end

for g = 1:nGroups
    row = nDataRows + g;
    for ei = 1:nCompEpochs
        tableData{row, ei} = groupTotal(g, ei);
    end
    [bestVal, bestEI] = min(groupTotal(g,:));
    tableData{row, nCompEpochs+1} = epochNames{compEpochs(bestEI)};
    tableData{row, nCompEpochs+2} = bestVal;
    rowLabels{row} = sprintf('▶ TOTAL %s', groupNames{g});
end

row = nTableRows;
for ei = 1:nCompEpochs
    tableData{row, ei} = combinedTotal(ei);
end
[bestVal, bestEI] = min(combinedTotal);
tableData{row, nCompEpochs+1} = epochNames{compEpochs(bestEI)};
tableData{row, nCompEpochs+2} = bestVal;
rowLabels{row} = '★ TOTAL COMBINED';

colLabels = [epochColLabels, {'Best Epoch','Best Total Rank'}];

%% Summary figure
figRank = figure('Color','w', ...
                 'Position', [60, 60, min(400+nCompEpochs*130,1600), ...
                              130 + nTableRows*30 + 200], ...
                 'Name','Epoch Ranking — Range % Change vs Epochs 4 & 5');

annotation(figRank,'textbox',[0,0.94,1,0.06], ...
           'String', sprintf(['Epoch Ranking  |  Epochs %s, %s, %s  |  ' ...
                              'Criteria: |%%\\Deltarng| vs %s & %s'], ...
                              epochNames{compEpochs(1)}, epochNames{compEpochs(2)}, ...
                              epochNames{compEpochs(3)}, ...
                              epochNames{refEpochs(1)},  epochNames{refEpochs(2)}), ...
           'FontSize',12,'FontWeight','bold','EdgeColor','none', ...
           'HorizontalAlignment','center','VerticalAlignment','middle');

annotation(figRank,'textbox',[0,0.90,1,0.04], ...
           'String',['Lower total rank = better  |  ' ...
                     'Two rows per muscle (' groupNames{1} ' / ' groupNames{2} ')  |  ' ...
                     'Rank 1 = smallest absolute % change'], ...
           'FontSize',9,'EdgeColor','none','Color',[0.4 0.4 0.4], ...
           'HorizontalAlignment','center');

uitable(figRank, ...
        'Data',       tableData, ...
        'ColumnName', colLabels, ...
        'RowName',    rowLabels, ...
        'Units',      'normalized', ...
        'Position',   [0.02, 0.38, 0.96, 0.50], ...
        'FontSize',   9.5, ...
        'ColumnWidth',[repmat({110},1,nCompEpochs), {160},{130}]);

%% Criteria score breakdown (lower half of figure)
breakData = cell(nGroups * nMuscles * (nCompEpochs+1), nCriteria+2);
bRow = 1;
for g = 1:nGroups
    for m = 1:nMuscles
        breakData{bRow,1} = sprintf('— %s | %s —', commonMuscles{m}, groupNames{g});
        for col = 2:nCriteria+2, breakData{bRow,col} = ''; end
        bRow = bRow+1;
        for ei = 1:nCompEpochs
            breakData{bRow,1} = epochNames{compEpochs(ei)};
            breakData{bRow,2} = totalRanks_all{g}(m,ei);
            for c = 1:nCriteria
                breakData{bRow,c+2} = round(allScores_rank{g}(m,ei,c), 4);
            end
            bRow = bRow+1;
        end
    end
end

annotation(figRank,'textbox',[0,0.34,1,0.04], ...
           'String','Criterion Scores (raw |mean % change| per epoch per criterion)', ...
           'FontSize',9,'EdgeColor','none','Color',[0.4 0.4 0.4], ...
           'HorizontalAlignment','center');

uitable(figRank, ...
        'Data',       breakData(1:bRow-1,:), ...
        'ColumnName', [{'Epoch','Total Rank'}, criteriaLabels], ...
        'RowName',    {}, ...
        'Units',      'normalized', ...
        'Position',   [0.02, 0.02, 0.96, 0.31], ...
        'FontSize',   8.5, ...
        'ColumnWidth',[{110},{90}, repmat({160},1,nCriteria)]);
    
if saveResAndFigure
    set(gcf,'renderer','painters')
    saveas(figRank,[resDir 'rankTable_rangeClosestToAdaEarlyLate'])
    saveas(figRank,[resDir 'rankTable_rangeClosestToAdaEarlyLate'],'png')
end

%% Command window print
fprintf('\n%s\n', repmat('=',1,95));
fprintf('  EPOCH RANKING  |  Epochs %s, %s, %s  vs  %s & %s\n', ...
        epochNames{compEpochs(1)}, epochNames{compEpochs(2)}, epochNames{compEpochs(3)}, ...
        epochNames{refEpochs(1)},  epochNames{refEpochs(2)});
fprintf('  Criterion: smallest |mean %% change in range|  (rank 1 = best)\n');
fprintf('%s\n', repmat('=',1,95));

hdrFmt = '%-22s  %-16s';
for ei = 1:nCompEpochs, hdrFmt = [hdrFmt '  %-12s']; end %#ok<AGROW>
hdrFmt = [hdrFmt '  %-18s  %-12s\n'];
args = [{'Muscle','Group'}, epochColLabels, {'Best Epoch','Best Total'}];
fprintf(hdrFmt, args{:});
fprintf('%s\n', repmat('-',1,95));

rowFmt = '%-22s  %-16s';
for ei = 1:nCompEpochs, rowFmt = [rowFmt '  %-12d']; end %#ok<AGROW>
rowFmt = [rowFmt '  %-18s  %-12d\n'];

for m = 1:nMuscles
    for g = 1:nGroups
        [bestVal, bestEI] = min(totalRanks_all{g}(m,:));
        rankVals = num2cell(totalRanks_all{g}(m,:));
        fprintf(rowFmt, commonMuscles{m}, groupNames{g}, ...
                rankVals{:}, epochNames{compEpochs(bestEI)}, bestVal);
    end
    fprintf('%s\n', repmat('-',1,95));
end

fprintf('\n  ▶ GROUP TOTALS\n%s\n', repmat('-',1,95));
for g = 1:nGroups
    [bestVal, bestEI] = min(groupTotal(g,:));
    rankVals = num2cell(groupTotal(g,:));
    fprintf(rowFmt, 'TOTAL', groupNames{g}, ...
            rankVals{:}, epochNames{compEpochs(bestEI)}, bestVal);
end

[bestVal, bestEI] = min(combinedTotal);
rankVals = num2cell(combinedTotal);
fprintf(rowFmt, 'TOTAL COMBINED', 'All Groups', ...
        rankVals{:}, epochNames{compEpochs(bestEI)}, bestVal);
fprintf('%s\n', repmat('=',1,95));

%% Pick frequency summary
fprintf('\n%s\n', repmat('=',1,95));
fprintf('  BEST EPOCH PICK FREQUENCY\n');
fprintf('%s\n', repmat('=',1,95));
fprintf('  %-16s', 'Group \ Epoch');
for ei = 1:nCompEpochs
    fprintf('  %-14s', epochNames{compEpochs(ei)});
end
fprintf('  (total muscles = %d)\n  %s\n', nMuscles, repmat('-',1,16+nCompEpochs*16));

combinedCounts = zeros(1, nCompEpochs);
for g = 1:nGroups
    counts = zeros(1, nCompEpochs);
    for m = 1:nMuscles
        [~, bestEI] = min(totalRanks_all{g}(m,:));
        counts(bestEI) = counts(bestEI) + 1;
    end
    combinedCounts = combinedCounts + counts;
    fprintf('  %-16s', groupNames{g});
    for ei = 1:nCompEpochs, fprintf('  %-14d', counts(ei)); end
    fprintf('\n');
end
fprintf('  %s\n  %-16s', repmat('-',1,16+nCompEpochs*16), 'COMBINED');
for ei = 1:nCompEpochs, fprintf('  %-14d', combinedCounts(ei)); end
fprintf('  (total picks = %d)\n  %-16s', nMuscles*nGroups, '% of picks');
for ei = 1:nCompEpochs
    fprintf('  %-13.1f%%', 100*combinedCounts(ei)/(nMuscles*nGroups));
end
fprintf('\n%s\n\n', repmat('=',1,95));

diary off
%% =========================================================================
%  LOCAL HELPER FUNCTIONS
%% =========================================================================

function styleBoxplot(bh, clr, lw)
    tags = {'Box','Median','Whisker','Cap'};
    for t = 1:numel(tags)
        set(findobj(bh,'Tag',tags{t}), 'Color',clr, 'LineWidth',lw);
    end
    set(findobj(bh,'Tag','Median'),   'LineWidth', lw+0.6);
    set(findobj(bh,'Tag','Outliers'), 'Marker','none');
end

function s = safeScore(x, type)
% Compute score after stripping NaNs. Returns NaN if fewer than 2 valid values.
    x = x(~isnan(x));
    if numel(x) < 2, s = NaN; return; end
    switch type
        case 'abs_mean',   s = abs(mean(x));
        case 'abs_median', s = abs(median(x));
        case 'range',      s = range(x);
        case 'mean',       s = mean(x);
        case 'std',        s = mean(std(x));
    end
end

function ranks = rankIgnoreNaN_comp(scores, nEpochs)
% Rank a [nEpochs x nCriteria] matrix column-wise, ascending (low = best).
% NaN scores receive worst rank (nEpochs).
    nCriteria = size(scores, 2);
    ranks     = zeros(nEpochs, nCriteria);
    for c = 1:nCriteria
        col       = scores(:,c);
        validMask = ~isnan(col);
        r         = repmat(nEpochs, nEpochs, 1);
        if any(validMask)
            [~, order]         = sort(col(validMask), 'ascend');
            validIdx           = find(validMask);
            r(validIdx(order)) = 1:sum(validMask);
        end
        ranks(:,c) = r;
    end
end

