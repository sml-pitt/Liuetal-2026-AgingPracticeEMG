%% Step 0. Set up path to load and save data
close all; clear all; clc

saveResAndFigure     = true;

%% Load data
normMethod = emgAnalysis.emgNormMethod.TMFast;
[OAIds, YAIds,studies,groupNameFormatted,visitNameFormatted,groupResDirByVist, resDir,dataPath, dataOAOrig, dataYAOrig]=emgAnalysis.loadGroupData();

resDir = [resDir filesep 'findNormalizationCond' filesep];
    
%% Step 0.1. Set up log + create result foldes if not exist already
if saveResAndFigure
    if ~isfolder(resDir), mkdir(resDir); end
    for i = 1:numel(groupResDirByVist)
        if ~isfolder(groupResDirByVist{i})
            mkdir(groupResDirByVist{i});
        end
    end
    dateStamp     = char(datetime);
    dateStamp     = regexprep(dateStamp,{' ',':'},{'-','-'});
    diaryFileName = [resDir filesep 'log-find-normalization-cond-' ...
        dateStamp '.log'];
    diary(diaryFileName)
end

% %% Step 2. Remove bad muscles 
% [dataYA, dataOA, muscleRemoved, rmStats]=emgAnalysis.obsolete_removeBadMusclesFromGroupDataManual(dataYAOrig,...
%     dataOAOrig, groupNameFormatted, visitNameFormatted, rmBadMuscleMethod, rmquartileOutlierMtd,...
%     rmDatasheetBadOnly, dataPath);
% 
% %recompute norm for common muscles
% dataOA = emgAnalysis.recalculateCommonMuscleNorms(dataOA, strcat(emgAnalysis.emgConsts.commonMuscles,'_s'));

%% For TMBase, OGBase, TMFast (those 3 are chosen bc SLA is somewhat stable over days) 
% SLSlow won't be reliable bc Post show clear aftereffects, plus we believe
% there is no sufficient activation in slow speed anyway.    

%% 1. Get data
%raw data is format muscle_s (e.g., fTA_s)
newLabelPrefix=([strcat('f',emgAnalysis.emgConsts.yaMuscleOrder) strcat('s',emgAnalysis.emgConsts.yaMuscleOrder)]);
%all fast labels have alignment messed up. 
fastIdx = startsWith(newLabelPrefix,'f');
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
            emgAnalysis.emgConsts.visitNameFormatted{v} '.getPrefixedEpochData(newLabelPrefix,[OGBaseEp;tmfastEp;refEp],true);']); %Padding with NaNs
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

%% Now plot them
% % - For each group, for each muscle, Example traces (median of the last 40), for all persons in 1 figure. There could clearly see bad signals (bad shape or too low in magnitude; it seems like too high is not a big issue)
%     - Each row have 3 columns: pre, practice, post. Do 4 figures with 5 rows each to cover the 20 muscles.
%     - Repeat for the 2 groups.
%     - Repeat for TMMid, TMFast
%4th column: plot the prac-pre, post-pre max magnitude %diff and range
%%diff

% 1. A good normalization condition should: 
% 1. be similar across sessions
% 2. Have sufficient activation (not flat and not super low) compared to the condition of interests (adaptation)

% - Mark for each baseline OG TM fast and mid, for each muscle, is the magnitude reliable over days. Is the magnitude reliable over people. Flag people who doesn't have reliable baseline and their data cannot be used period. 
% - Column4 plot max post-pre, train-pre per person box plot. Min post-pre, train-pre per person box. The y axis should be normalized against the mean of pre. Percentage change in max and min. If min has issues do range percentage change. Expectation: very small percentage change in range and max over session per person. (Expect to be <10-20%; should choose the baseline with the min percentage change. Decide so by averaging all percentage change over muscles): 
% - Should I flag certain muscle in certain people because of bad baseline (no activation), can flag for bad normalization or flag for bad bias removal
% - Is my recording reliable over days (they should be similar in magnitude over days, this will increase my confidence of normalizing the data using OGBase)
% - If OGBase and TMFast looks equally good, can also normalize using TMFast, though won’t solve the problem where certain participants just don’t have any baseline, those will not be usable

%%
commonMuscles = regexprep(newLabelPrefix,'_s','');
visitNames = emgAnalysis.emgConsts.visitNameFormatted;
groupNames = emgAnalysis.emgConsts.groupNameFormatted;
epochNames = {'OGBase','TMFast','TMBase'};

%% =========================================================================
%  Visualization + Epoch Ranking
%  data  : {nGroups x nVisits} cell array
%          each cell = [intervals x muscles x epochs x subjects]
%  commonMuscles, visitNames, groupNames, epochNames : cell arrays of strings
%% =========================================================================

scatterJitter = 0.08;
boxLineWidth  = 1.6;
meanLineWidth = 2.5;
subjLineWidth = 1.0;
alphaShade    = 0.15;

nGroups   = size(data, 1);
nVisits   = size(data, 2);
[nIntervals, nMuscles, nEpochs, ~] = size(data{1,1});

%% =========================================================================
%  SECTION 1 — FIGURES  (1 per muscle per group, rows = epochs, cols = 7)
%% =========================================================================

for m = 1:nMuscles
    for g = 1:nGroups

    nSubj_g    = size(data{g,1}, 4);
    subjColors = lines(nSubj_g);

        %% ------------------------------------------------------------------
        %  Pre-compute all per-subject summaries (all epochs, all visits)
        %% ------------------------------------------------------------------
        maxVal     = cell(1, nEpochs);   % peak value      [nSubj x nVisits]
        rangeVal   = cell(1, nEpochs);   % max - min       [nSubj x nVisits]
        meanBySubj = cell(1, nEpochs);   % mean over ints  [nSubj x nVisits]
        sdBySubj   = cell(1, nEpochs);   % SD   over ints  [nSubj x nVisits]

        for e = 1:nEpochs
            Mmax  = NaN(nSubj_g, nVisits);
            Mrng  = NaN(nSubj_g, nVisits);
            Mmean = NaN(nSubj_g, nVisits);
            Msd   = NaN(nSubj_g, nVisits);
            for v = 1:nVisits
                ts = squeeze(data{g,v}(:, m, e, :));
                if nSubj_g == 1, ts = ts(:); end
                validSubj = ~any(isnan(ts), 1);
                idx = find(validSubj);
                if ~isempty(idx)
                    tc = ts(:, validSubj);
                    Mmax(idx,v)  = max(tc,[],1)';
                    Mrng(idx,v)  = (max(tc,[],1) - min(tc,[],1))';
                    Mmean(idx,v) = mean(tc,1)';
                    Msd(idx,v)   = std(tc,0,1)';
                end
            end
            maxVal{e}     = Mmax;
            rangeVal{e}   = Mrng;
            meanBySubj{e} = Mmean;
            sdBySubj{e}   = Msd;
        end

        %% ------------------------------------------------------------------
        %  Outlier detection — isoutlier('quartiles') on mean & SD
        %  Flag subject if outlier in ANY visit OR epoch
        %% ------------------------------------------------------------------
        isOutlierMat = false(nSubj_g, nEpochs);
        for e = 1:nEpochs
            for v = 1:nVisits
                col_m = meanBySubj{e}(:,v);
                col_s = sdBySubj{e}(:,v);
                valid_m = ~isnan(col_m);
                valid_s = ~isnan(col_s);
                out_m = false(nSubj_g,1);
                out_s = false(nSubj_g,1);
                if sum(valid_m) >= 4
                    out_m(valid_m) = isoutlier(col_m(valid_m), 'quartiles');
                end
                if sum(valid_s) >= 4
                    out_s(valid_s) = isoutlier(col_s(valid_s), 'quartiles');
                end
                isOutlierMat(:,e) = isOutlierMat(:,e) | out_m | out_s;
            end
        end
        isOutlierSubj = any(isOutlierMat, 2);
        nOutliers     = sum(isOutlierSubj);

        %% ------------------------------------------------------------------
        %  Figure
        %% ------------------------------------------------------------------
        fig = figure('Color','w', ...
                     'Position', [40, 40, 2050, max(300, 210*nEpochs) + 110]);
        t_layout = tiledlayout(nEpochs, 7, ...
                               'TileSpacing','compact', 'Padding','compact');
        %make the axies with traces have the same y range, similarly for
        %the norm difference axis
        emgTraceAxs = {}; normDiffAxs = {}; meanAxis = []; sdAxis = [];
        
        titleStr = sprintf('Group: %s  |  Muscle: %s', groupNames{g}, commonMuscles{m});
        if nOutliers > 0
            outlierList = find(isOutlierSubj);
            titleStr = sprintf('%s     ★ Outliers: %s', titleStr, ...
                strjoin(arrayfun(@(s) sprintf('S%d',s), ...
                outlierList,'UniformOutput',false), ', '));
        end
        title(t_layout, titleStr, 'FontSize',12, 'FontWeight','bold');

        for e = 1:nEpochs

            %% Columns 1-3: timeseries per visit
            for v = 1:nVisits
                ax = nexttile(t_layout, (e-1)*7 + v);
                emgTraceAxs{end+1} = ax;
                hold(ax,'on');

                ts = squeeze(data{g,v}(:, m, e, :));
                if nSubj_g == 1, ts = ts(:); end

                for s = 1:nSubj_g
                    if ~isOutlierSubj(s)
                        plot(ax, 1:nIntervals, ts(:,s), '-', ...
                             'Color', subjColors(s,:), 'LineWidth', subjLineWidth);
                    end
                end
                for s = 1:nSubj_g
                    if isOutlierSubj(s)
                        plot(ax, 1:nIntervals, ts(:,s), '--', ...
                             'Color', subjColors(s,:), 'LineWidth', subjLineWidth*2.2);
                        text(ax, nIntervals*1.01, ts(end,s), '★', ...
                             'Color', subjColors(s,:), 'FontSize',7, ...
                             'VerticalAlignment','middle');
                    end
                end

                % Group mean ± SD (ignoring NaN)
                gmean = mean(ts, 2, 'omitnan');
                gsd   = std(ts,  0, 2, 'omitnan');
                xFill = [1:nIntervals, nIntervals:-1:1];
                yFill = [(gmean+gsd)', fliplr((gmean-gsd)')];
                fill(ax, xFill, yFill, [0.15 0.15 0.15], ...
                     'FaceAlpha',alphaShade, 'EdgeColor','none');
                plot(ax, 1:nIntervals, gmean, 'k-', 'LineWidth',meanLineWidth);

                xlabel(ax,'Interval','FontSize',8);
                if v == 1
                    ylabel(ax, sprintf('%s', epochNames{e}), ...
                           'FontSize',9, 'FontWeight','bold');
                end
                if e == 1
                    title(ax, visitNames{v}, 'FontSize',9, 'FontWeight','bold');
                end
                box(ax,'off'); set(ax,'TickDir','out');
            end

            %% Column 4: % change in peak (max)
            ax4 = nexttile(t_layout, (e-1)*7 + 4);
            normDiffAxs{end+1} = ax4;
            hold(ax4,'on');

            M = maxVal{e};
            rel_max = [(M(:,2)-M(:,1))./abs(M(:,1)), ...
                       (M(:,3)-M(:,1))./abs(M(:,1))];

            bh4 = boxplot(ax4, rel_max, ...
                          'Labels', {sprintf('%s/%s',visitNames{2},visitNames{1}), ...
                                     sprintf('%s/%s',visitNames{3},visitNames{1})}, ...
                          'Widths',0.42, 'OutlierSize',0.1);
            styleBoxplot(bh4, [0.3 0.3 0.3], boxLineWidth);

            jitter4 = (rand(nSubj_g,1)-0.5)*2*scatterJitter;
            for s = 1:nSubj_g
                row = rel_max(s,:);
                if any(isnan(row)), continue; end
                xS = [1+jitter4(s), 2+jitter4(s)];
                [mk,ec,msz,lw] = subjStyle(isOutlierSubj(s));
                plot(ax4, xS, row, ['-' mk], ...
                     'Color',subjColors(s,:), 'MarkerFaceColor',subjColors(s,:), ...
                     'MarkerEdgeColor',ec, 'MarkerSize',msz, 'LineWidth',lw);
                if isOutlierSubj(s)
                    text(ax4, 2+jitter4(s)+0.09, row(2), ...
                         sprintf('★S%d',s),'FontSize',6.5, ...
                         'Color',subjColors(s,:),'FontWeight','bold');
                end
            end
            yline(ax4,0,'--','Color',[0.45 0.45 0.45],'LineWidth',1);
            ylabel(ax4,'Rel. change','FontSize',8);
            if e==1, title(ax4,'% \DeltaPeak','FontSize',9,'FontWeight','bold'); end
            set(ax4,'XTickLabelRotation',20,'TickDir','out');
            xlim(ax4,[0.5,2.5]); box(ax4,'off');

            %% Column 5: % change in range (max - min)
            ax5 = nexttile(t_layout, (e-1)*7 + 5);
            hold(ax5,'on');
            normDiffAxs{end+1} = ax5;

            R = rangeVal{e};
            rel_rng = [(R(:,2)-R(:,1))./abs(R(:,1)), ...
                       (R(:,3)-R(:,1))./abs(R(:,1))];

            bh5 = boxplot(ax5, rel_rng, ...
                          'Labels', {sprintf('%s/%s',visitNames{2},visitNames{1}), ...
                                     sprintf('%s/%s',visitNames{3},visitNames{1})}, ...
                          'Widths',0.42, 'OutlierSize',0.1);
            styleBoxplot(bh5, [0.3 0.3 0.3], boxLineWidth);

            jitter5 = (rand(nSubj_g,1)-0.5)*2*scatterJitter;
            for s = 1:nSubj_g
                row = rel_rng(s,:);
                if any(isnan(row)), continue; end
                xS = [1+jitter5(s), 2+jitter5(s)];
                [mk,ec,msz,lw] = subjStyle(isOutlierSubj(s));
                plot(ax5, xS, row, ['-' mk], ...
                     'Color',subjColors(s,:), 'MarkerFaceColor',subjColors(s,:), ...
                     'MarkerEdgeColor',ec, 'MarkerSize',msz, 'LineWidth',lw);
                if isOutlierSubj(s)
                    text(ax5, 2+jitter5(s)+0.09, row(2), ...
                         sprintf('★S%d',s),'FontSize',6.5, ...
                         'Color',subjColors(s,:),'FontWeight','bold');
                end
            end
            yline(ax5,0,'--','Color',[0.45 0.45 0.45],'LineWidth',1);
            ylabel(ax5,'Rel. change','FontSize',8);
            if e==1, title(ax5,'% \DeltaRange','FontSize',9,'FontWeight','bold'); end
            set(ax5,'XTickLabelRotation',20,'TickDir','out');
            xlim(ax5,[0.5,2.5]); box(ax5,'off');

            %% Column 6: Mean over intervals per subject per visit
            ax6 = nexttile(t_layout, (e-1)*7 + 6);
            meanAxis{end+1} = ax6;
            hold(ax6,'on');

            Mmean = meanBySubj{e};

            bh6 = boxplot(ax6, Mmean, 'Labels', visitNames(1:nVisits), ...
                          'Widths',0.42, 'OutlierSize',0.1);
            styleBoxplot(bh6, [0.3 0.3 0.3], boxLineWidth);

            jitter6 = (rand(nSubj_g,1)-0.5)*2*scatterJitter;
            for s = 1:nSubj_g
                row = Mmean(s,:);
                if any(isnan(row)), continue; end
                xS = (1:nVisits) + jitter6(s);
                [mk,ec,msz,lw] = subjStyle(isOutlierSubj(s));
                plot(ax6, xS, row, ['-' mk], ...
                     'Color',subjColors(s,:), 'MarkerFaceColor',subjColors(s,:), ...
                     'MarkerEdgeColor',ec, 'MarkerSize',msz, 'LineWidth',lw);
                if isOutlierSubj(s)
                    text(ax6, nVisits+jitter6(s)+0.1, row(end), ...
                         sprintf('★S%d',s),'FontSize',6.5, ...
                         'Color',subjColors(s,:),'FontWeight','bold');
                end
            end
            ylabel(ax6,'Mean','FontSize',8);
            if e==1, title(ax6,'Mean / visit','FontSize',9,'FontWeight','bold'); end
            set(ax6,'XTickLabelRotation',20,'TickDir','out');
            xlim(ax6,[0.5, nVisits+0.5]); box(ax6,'off');
            allY6 = Mmean(:);
            allY6 = allY6(~isnan(allY6));
            if numel(allY6) >= 2
                pad6 = 0.08*(max(allY6)-min(allY6)+eps);
                ylim(ax6,[min(allY6)-pad6, max(allY6)+pad6]);
            else
                ylim(ax6,'auto');
            end

            %% Column 7: SD over intervals per subject per visit
            ax7 = nexttile(t_layout, (e-1)*7 + 7);
            sdAxis{end+1} = ax7;
            hold(ax7,'on');

            Msd = sdBySubj{e};

            bh7 = boxplot(ax7, Msd, 'Labels', visitNames(1:nVisits), ...
                          'Widths',0.42, 'OutlierSize',0.1);
            styleBoxplot(bh7, [0.3 0.3 0.3], boxLineWidth);

            jitter7 = (rand(nSubj_g,1)-0.5)*2*scatterJitter;
            for s = 1:nSubj_g
                row = Msd(s,:);
                if any(isnan(row)), continue; end
                xS = (1:nVisits) + jitter7(s);
                [mk,ec,msz,lw] = subjStyle(isOutlierSubj(s));
                plot(ax7, xS, row, ['-' mk], ...
                     'Color',subjColors(s,:), 'MarkerFaceColor',subjColors(s,:), ...
                     'MarkerEdgeColor',ec, 'MarkerSize',msz, 'LineWidth',lw);
                if isOutlierSubj(s)
                    text(ax7, nVisits+jitter7(s)+0.1, row(end), ...
                         sprintf('★S%d',s),'FontSize',6.5, ...
                         'Color',subjColors(s,:),'FontWeight','bold');
                end
            end
            ylabel(ax7,'SD','FontSize',8);
            if e==1, title(ax7,'SD / visit','FontSize',9,'FontWeight','bold'); end
            set(ax7,'XTickLabelRotation',20,'TickDir','out');
            xlim(ax7,[0.5, nVisits+0.5]); box(ax7,'off');
            allY7 = Msd(:);
            allY7 = allY7(~isnan(allY7));
            if numel(allY7) >= 2
                pad7 = 0.08*(max(allY7)-min(allY7)+eps);
                ylim(ax7,[min(allY7)-pad7, max(allY7)+pad7]);
            else
                ylim(ax7,'auto');
            end

        end  % epochs

        %% Subject legend
        dAx = axes(fig,'Visible','off','Position',[0 0 0.001 0.001]);
        hleg = gobjects(nSubj_g,1);
        legLabels = cell(nSubj_g,1);
        for s = 1:nSubj_g
            [mk,~,~,lw] = subjStyle(isOutlierSubj(s));
            hleg(s) = plot(dAx, NaN, NaN, ['-' mk], ...
                           'Color',subjColors(s,:), ...
                           'MarkerFaceColor',subjColors(s,:), ...
                           'LineWidth',lw, 'MarkerSize',5.5);
            if isOutlierSubj(s)
                legLabels{s} = sprintf('Subj %d  ★ outlier', s);
            else
                legLabels{s} = sprintf('Subj %d', s);
            end
        end
        legend(dAx, legLabels, ...
               'Location','eastoutside','FontSize',8,'Box','off');
        
        %link traces axis, then % axis
        linkaxes([emgTraceAxs{:}],'y');
        linkaxes([normDiffAxs{:}],'y');
        linkaxes([meanAxis{:}],'y');
        linkaxes([sdAxis{:}],'y');
        if saveResAndFigure
            set(gcf,'renderer','painters')
            saveas(fig,[resDir 'comp_OGTMbaseTMFast_' groupNames{g} '_' commonMuscles{m}])
            saveas(fig,[resDir 'comp_OGTMbaseTMFast_' groupNames{g} '_' commonMuscles{m}],'png')
        end

    end  % muscles
end  % groups


%% =========================================================================
%  SECTION 2 — EPOCH RANKING
%% =========================================================================
%
%  Criteria 1-8  (rank ascending — lower score = better):
%    1. |mean(% delta peak,   prac/pre)|
%    2. |mean(% delta peak,   post/pre)|
%    3.  range(% delta peak,  prac/pre)
%    4.  range(% delta peak,  post/pre)
%    5. |mean(% delta range,  prac/pre)|
%    6. |mean(% delta range,  post/pre)|
%    7.  range(% delta range, prac/pre)
%    8.  range(% delta range, post/pre)
%
%  Criteria 9-14 (rank descending — larger score = better):
%    9-11.  mean of per-subject means per visit (visits 1, 2, 3)
%   12-14.  mean of per-subject SDs   per visit (visits 1, 2, 3)
%
%  NaN handling: NaN subjects excluded before scoring;
%                NaN epoch scores assigned worst rank automatically.

nCriteria    = 14;
nCriteria_8  = 8;

criteriaLabels = {
    '|Mean \DeltaPeak prac/pre|',  '|Mean \DeltaPeak post/pre|', ...
    'Range \DeltaPeak prac/pre',   'Range \DeltaPeak post/pre', ...
    '|Mean \DeltaRange prac/pre|', '|Mean \DeltaRange post/pre|', ...
    'Range \DeltaRange prac/pre',  'Range \DeltaRange post/pre', ...
    sprintf('Mean Act %s', visitNames{1}), ...
    sprintf('Mean Act %s', visitNames{2}), ...
    sprintf('Mean Act %s', visitNames{3}), ...
    sprintf('Mean SD %s',  visitNames{1}), ...
    sprintf('Mean SD %s',  visitNames{2}), ...
    sprintf('Mean SD %s',  visitNames{3})};

%here taking just mean is ok becaue all the data is positive (no
%normalization yet, raw unit is ractified)
epochColLabels = arrayfun(@(e) sprintf('%s Total', epochNames{e}), ...
                           1:nEpochs, 'UniformOutput',false);

%% --- Compute scores and ranks for every group and muscle ---
allScores    = cell(1, nGroups);   % allScores{g}(m,e,c)
totalRanks14 = cell(1, nGroups);
totalRanks8  = cell(1, nGroups);

for g = 1:nGroups
    nSubj_g = size(data{g,1}, 4);
    S    = zeros(nMuscles, nEpochs, nCriteria);
    TR14 = zeros(nMuscles, nEpochs);
    TR8  = zeros(nMuscles, nEpochs);

    for m = 1:nMuscles
        scores = zeros(nEpochs, nCriteria);

        for e = 1:nEpochs
            Mmax  = NaN(nSubj_g, nVisits);
            Mrng  = NaN(nSubj_g, nVisits);
            Mmean = NaN(nSubj_g, nVisits);
            Msd   = NaN(nSubj_g, nVisits);

            for v = 1:nVisits
                ts = squeeze(data{g,v}(:, m, e, :));
                if nSubj_g == 1, ts = ts(:); end
                validSubj = ~any(isnan(ts), 1);
                idx = find(validSubj);
                if ~isempty(idx)
                    tc = ts(:, validSubj);
                    Mmax(idx,v)  = max(tc,[],1)';
                    Mrng(idx,v)  = (max(tc,[],1) - min(tc,[],1))';
                    Mmean(idx,v) = mean(tc,1)';
                    Msd(idx,v)   = std(tc,0,1)';
                end
            end

            rel_max = [(Mmax(:,2)-Mmax(:,1))./abs(Mmax(:,1)), ...
                       (Mmax(:,3)-Mmax(:,1))./abs(Mmax(:,1))];
            rel_rng = [(Mrng(:,2)-Mrng(:,1))./abs(Mrng(:,1)), ...
                       (Mrng(:,3)-Mrng(:,1))./abs(Mrng(:,1))];

            % Criteria 1-8 (abs_mean replaces abs_median for 1,2,5,6)
            scores(e,1:8) = [ ...
                safeScore(rel_max(:,1), 'abs_mean'), ...   % 1
                safeScore(rel_max(:,2), 'abs_mean'), ...   % 2
                safeScore(rel_max(:,1), 'range'),    ...   % 3
                safeScore(rel_max(:,2), 'range'),    ...   % 4
                safeScore(rel_rng(:,1), 'abs_mean'), ...   % 5
                safeScore(rel_rng(:,2), 'abs_mean'), ...   % 6
                safeScore(rel_rng(:,1), 'range'),    ...   % 7
                safeScore(rel_rng(:,2), 'range')];         % 8

            % Criteria 9-11: mean of per-subject means per visit
            for v = 1:nVisits
                scores(e, 8+v) = safeScore(Mmean(:,v), 'mean');
            end
            % Criteria 12-14: mean of per-subject SDs per visit
            for v = 1:nVisits
                scores(e, 8+nVisits+v) = safeScore(Msd(:,v), 'mean');
            end
        end

        S(m,:,:) = scores;

        % NaN-aware ranking
        ranks = rankIgnoreNaN(scores, nEpochs);
        TR14(m,:) = sum(ranks,        2)';
        TR8(m,:)  = sum(ranks(:,1:8), 2)';
    end

    allScores{g}    = S;
    totalRanks14{g} = TR14;
    totalRanks8{g}  = TR8;
end

%% =========================================================================
%  SUMMARY FIGURES — both groups combined, 2 rows per muscle
%  Two figures: one for criteria 1-8, one for criteria 1-14
%% =========================================================================
nDataRows   = nMuscles * nGroups;
nFooterRows = nGroups + 1;          % per-group totals + combined
nTableRows  = nDataRows + nFooterRows;
nTotalCols  = nEpochs + 2;          % epoch totals | best epoch | best rank

for rankSet = 1:2

    if rankSet == 1
        label   = '1-8';
        TR_g    = totalRanks8;
    else
        label   = '1-14';
        TR_g    = totalRanks14;
    end

    % Per-group and combined totals
    groupTotal = zeros(nGroups, nEpochs);
    for g = 1:nGroups
        groupTotal(g,:) = sum(TR_g{g}, 1);
    end
    combinedTotal = sum(groupTotal, 1);

    tableData = cell(nTableRows, nTotalCols);
    rowLabels = cell(nTableRows, 1);

    % Muscle × group rows
    for m = 1:nMuscles
        for g = 1:nGroups
            row = (m-1)*nGroups + g;
            for e = 1:nEpochs
                tableData{row,e} = TR_g{g}(m,e);
            end
            [bestVal, bestIdx] = min(TR_g{g}(m,:));
            tableData{row, nEpochs+1} = epochNames{bestIdx};
            tableData{row, nEpochs+2} = bestVal;
            rowLabels{row} = sprintf('  %s | %s', commonMuscles{m}, groupNames{g});
        end
    end

    % Group footer rows
    for g = 1:nGroups
        row = nDataRows + g;
        for e = 1:nEpochs
            tableData{row,e} = groupTotal(g,e);
        end
        [bestVal, bestIdx] = min(groupTotal(g,:));
        tableData{row, nEpochs+1} = epochNames{bestIdx};
        tableData{row, nEpochs+2} = bestVal;
        rowLabels{row} = sprintf('▶ TOTAL %s', groupNames{g});
    end

    % Combined footer row
    row = nTableRows;
    for e = 1:nEpochs
        tableData{row,e} = combinedTotal(e);
    end
    [bestVal, bestIdx] = min(combinedTotal);
    tableData{row, nEpochs+1} = epochNames{bestIdx};
    tableData{row, nEpochs+2} = bestVal;
    rowLabels{row} = '★ TOTAL COMBINED';

    colLabels = [epochColLabels, ...
                 {sprintf('Best Epoch (cr.%s)', label), ...
                  sprintf('Best Total (cr.%s)', label)}];

    %% Summary figure
    figH = figure('Color','w', ...
                  'Position', [60,60, min(350+nEpochs*120,1700), ...
                               130+nTableRows*30+170], ...
                  'Name', sprintf('Epoch Ranking — Criteria %s — Both Groups', label));

    annotation(figH,'textbox',[0,0.94,1,0.06], ...
               'String', sprintf('Epoch Ranking  |  Criteria %s  |  All Groups', label), ...
               'FontSize',13,'FontWeight','bold','EdgeColor','none', ...
               'HorizontalAlignment','center','VerticalAlignment','middle');

    annotation(figH,'textbox',[0,0.90,1,0.04], ...
               'String', ['Lower total rank = better epoch  |  ' ...
                          'Two rows per muscle (' groupNames{1} ' / ' groupNames{2} ')'], ...
               'FontSize',9,'EdgeColor','none','Color',[0.4 0.4 0.4], ...
               'HorizontalAlignment','center');

    uitable(figH, ...
            'Data',       tableData, ...
            'ColumnName', colLabels, ...
            'RowName',    rowLabels, ...
            'Units',      'normalized', ...
            'Position',   [0.02, 0.38, 0.96, 0.50], ...
            'FontSize',   9.5, ...
            'ColumnWidth',[repmat({100},1,nEpochs), {165},{125}]);

    %% Criterion score breakdown (lower portion of same figure)
    breakData = cell(nGroups * nMuscles * (nEpochs+1), nCriteria+2);
    bRow = 1;
    for g = 1:nGroups
        for m = 1:nMuscles
            breakData{bRow,1} = sprintf('— %s | %s —', commonMuscles{m}, groupNames{g});
            for col = 2:nCriteria+2, breakData{bRow,col} = ''; end
            bRow = bRow+1;
            for e = 1:nEpochs
                breakData{bRow,1} = epochNames{e};
                breakData{bRow,2} = TR_g{g}(m,e);
                for c = 1:nCriteria
                    breakData{bRow,c+2} = round(allScores{g}(m,e,c), 8);
                end
                bRow = bRow+1;
            end
        end
    end

    annotation(figH,'textbox',[0,0.34,1,0.04], ...
               'String','Criterion Scores (raw values used for ranking)', ...
               'FontSize',9,'EdgeColor','none','Color',[0.4 0.4 0.4], ...
               'HorizontalAlignment','center');

    uitable(figH, ...
            'Data',       breakData(1:bRow-1,:), ...
            'ColumnName', [{'Epoch', 'Total Rank'}, criteriaLabels], ...
            'RowName',    {}, ...
            'Units',      'normalized', ...
            'Position',   [0.02, 0.02, 0.96, 0.31], ...
            'FontSize',   8, ...
            'ColumnWidth',[{120},{90}, repmat({128},1,nCriteria)]);
        
    if saveResAndFigure
        set(gcf,'renderer','painters')
        if rankSet == 1
            saveas(figH,[resDir 'rankTable_similarOverVisits'])
            saveas(figH,[resDir 'rankTable_similarOverVisits'],'png')
        else
            saveas(figH,[resDir 'rankTable_similarOverVisits_AndMaxActivation'])
            saveas(figH,[resDir 'rankTable_similarOverVisits_AndMaxActivation'],'png')
        end
    end

end  % rankSet

%% =========================================================================
%  COMMAND WINDOW SUMMARY — side-by-side best epoch: criteria 1-8 vs 1-14
%% =========================================================================
%% =========================================================================
%  COMMAND WINDOW — Best epoch pick frequency summary
%  Count how many muscles selected each epoch as best, per group and combined
%% =========================================================================

fprintf('\n%s\n', repmat('=',1,95));
fprintf('  BEST EPOCH PICK FREQUENCY  (count of muscles where each epoch ranked best)\n');
fprintf('%s\n', repmat('=',1,95));

for rankSet = 1:2
    if rankSet == 1
        label = '1-8';   TR_g = totalRanks8;
    else
        label = '1-14';  TR_g = totalRanks14;
    end

    fprintf('\n  Criteria %s\n', label);
    fprintf('  %-16s', 'Group \ Epoch');
    for e = 1:nEpochs
        fprintf('  %-12s', epochNames{e});
    end
    fprintf('  (total muscles = %d)\n', nMuscles);
    fprintf('  %s\n', repmat('-',1,16 + nEpochs*14));

    combinedCounts = zeros(1, nEpochs);

    for g = 1:nGroups
        counts = zeros(1, nEpochs);
        for m = 1:nMuscles
            [~, bestIdx] = min(TR_g{g}(m,:));
            counts(bestIdx) = counts(bestIdx) + 1;
        end
        combinedCounts = combinedCounts + counts;

        fprintf('  %-16s', groupNames{g});
        for e = 1:nEpochs
            fprintf('  %-12d', counts(e));
        end
        fprintf('\n');
    end

    % Combined across groups (nMuscles * nGroups total picks)
    fprintf('  %s\n', repmat('-',1,16 + nEpochs*14));
    fprintf('  %-16s', 'COMBINED');
    for e = 1:nEpochs
        fprintf('  %-12d', combinedCounts(e));
    end
    fprintf('  (total picks = %d)\n', nMuscles * nGroups);

    % Percentage row
    totalPicks = nMuscles * nGroups;
    fprintf('  %-16s', '% of picks');
    for e = 1:nEpochs
        fprintf('  %-11.1f%%', 100 * combinedCounts(e) / totalPicks);
    end
    fprintf('\n');

    fprintf('\n  Best epoch overall (most muscles): %s\n', ...
            epochNames{combinedCounts == max(combinedCounts)});
end

fprintf('%s\n\n', repmat('=',1,95));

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

function [mk, ec, msz, lw] = subjStyle(isOut)
    if isOut
        mk  = 's';
        ec  = 'k';
        msz = 8.5;
        lw  = 2.2;
    else
        mk  = 'o';
        ec  = 'w';
        msz = 5.5;
        lw  = 1.3;
    end
end

function s = safeScore(x, type)
% Compute score after stripping NaNs. Returns NaN if fewer than 2 valid values.
    x = x(~isnan(x));
    if numel(x) < 2
        s = NaN; return
    end
    switch type
        case 'abs_mean',   s = abs(mean(x));
        case 'abs_median', s = abs(median(x));
        case 'range',      s = range(x);
        case 'mean',       s = mean(x);
        case 'std',        s = mean(std(x));
    end
end

function ranks = rankIgnoreNaN(scores, nEpochs)
% Rank a [nEpochs x nCriteria] matrix column-wise, ignoring NaN entries.
% rankDir: +1 = ascending (low=best), -1 = descending (high=best)
% NaN epochs receive rank nEpochs (worst).
    rankDir    = [ones(1,8), -ones(1,6)];
    nCriteria  = size(scores, 2);
    ranks      = zeros(nEpochs, nCriteria);
    for c = 1:nCriteria
        col       = scores(:,c);
        validMask = ~isnan(col);
        validVals = col(validMask);
        r         = repmat(nEpochs, nEpochs, 1);   % NaN → worst rank
        if any(validMask)
            if rankDir(c) > 0
                [~, order] = sort(validVals, 'ascend');
            else
                [~, order] = sort(validVals, 'descend');
            end
            validIdx           = find(validMask);
            r(validIdx(order)) = 1:sum(validMask);
        end
        ranks(:,c) = r;
    end
end

% Results:comparing the rank with or without considering the activation
% magnitude and SD, the best overall pick is TMFast, which showed up per
% age group and total. 
%However, if we consider the # of best picks the winner is TMFast with
%OGBase coming very close, especially if we consider the size, OGBase is
%bettern than TMFast for younger adults. 
% I acknowledge this methods have it's own flaws, but is the most
% "automated" and rule based that I can come up with so far. So will use
% that. Plus, in manual inspection, all 3 epochs looked very similar
% (high outliers show the same shape across 3 epochs and 3 visits, general
% mean activaiton profile is similar across epochs and conditions).
% Method: ranked the 3 candidate epochs based on the following criteria,
% each criteria is weighted equally and the specific difference was not
% considered, each criteria is translated into a score of 1-3 (e.g., if
% epoch1 wins in criteria one by 0.01 but epoch2 wins in criteria one by
% 10, that absolute difference was not considered, they will all just
% receive 1 for the best rank criteria).
%the first 8 criteria looked for most stable condition, the next 6
%condition looked for best activating condition (looking for max could also
%find most noisy condition in terms of mean and SD but from manual
%inspection, that doens't seem to be the case, it's rare to have crazy
%activation that are far fetched, but very common to have little to no
%activation
% smallest (mean closest to 0) {'|Mean \DeltaPeak prac/pre|' }
% smallest (mean closest to 0) {'|Mean \DeltaPeak post/pre|' }
% smallest {'Range \DeltaPeak prac/pre'  }
% smallest{'Range \DeltaPeak post/pre'  }
% smallest{'|Mean \DeltaRange prac/pre|'}
% smallest{'|Mean \DeltaRange post/pre|'}
% smallest{'Range \DeltaRange prac/pre' }
% smallest{'Range \DeltaRange post/pre' }
% largest (this is to check for best activation){'Mean Act Pre'               }
% largest (this is to check for best activation){'Mean Act Practice'          }
% largest (this is to check for best activation){'Mean Act Post'              }
% largest (this is to check for best activation){'Mean SD Pre'                }
% largest (this is to check for best activation){'Mean SD Practice'           }
% largest (this is to check for best activation){'Mean SD Post'               }

