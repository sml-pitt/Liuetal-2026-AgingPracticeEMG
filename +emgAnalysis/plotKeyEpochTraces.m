function plotKeyEpochTraces(data, msNames, epochNames, groupNamesFormatted, ...
                            saveResAndFigure, resDir, syncYAxis, ...
                            epochContrast, plotGrpTogether)
% plotKeyEpochTraces  Plot per-stride interval traces for key epochs and contrasts.
%
% For each muscle (rows) and each epoch / epoch-contrast (columns) the
% function draws one panel containing:
%   - one thin colored line per subject,
%   - the group mean (thick black line),
%   - a +/- 1 SD band (gray shaded region),
%   - a red dashed y = 0 reference line on contrast (difference) panels.
%
% Up to 5 muscles are placed in a single figure; if there are more
% muscles, multiple figures are produced per group. By default each group
% is plotted in its own figure(s). When plotGrpTogether is true, all
% groups are placed side-by-side in the same figure (group 1 occupies the
% first nColsPerGroup columns, group 2 the next nColsPerGroup, and so on).
%
% INPUTS
% ------
% data                : cell array {1 x nGroups}, each cell is
%                       [nIntervals x nMuscles x nEpochs x nSubjects].
% msNames             : 1 x nMuscles cell array of muscle name strings.
% epochNames          : 1 x nEpochs cell array of epoch name strings.
% groupNamesFormatted : 1 x nGroups cell array of group name strings used
%                       in titles and saved filenames.
% saveResAndFigure    : logical. If true, each figure is saved (.fig and
%                       .png) into resDir.
% resDir              : char/string. Directory to write saved figures to
%                       (must end with a path separator).
% syncYAxis           : logical. If true, within each muscle row the
%                       trace columns share a y-axis and the contrast
%                       columns share a (separate) y-axis. In combined
%                       mode the linking spans all groups in the figure.
% epochContrast       : (optional) cell array of formula strings, e.g.
%                       {'ep4-ep2','ep5-ep2'}. Each entry must follow the
%                       pattern 'ep#-ep#' and adds one extra column
%                       showing (epoch_a - epoch_b). Default: {} (no
%                       contrast columns).
% plotGrpTogether     : (optional) logical. Default false.
%                         false : each group gets its own figure(s);
%                                 nColsPerGroup columns per figure.
%                         true  : all groups share one figure, laid out
%                                 left-to-right in group order, giving
%                                 nColsPerGroup * nGroups columns.
%                       Recommended only when nColsPerGroup * nGroups
%                       <= 10; beyond that the panels become too narrow
%                       to read. A warning is issued if the limit is
%                       exceeded.

% ------------------------------------------------------------------ %
%  Defaults / argument parsing                                        %
% ------------------------------------------------------------------ %
if nargin < 8 || isempty(epochContrast)
    epochContrast = {};
end
if nargin < 9 || isempty(plotGrpTogether)
    plotGrpTogether = false;
end

% Parse contrast formulas into pairs of epoch indices
nDiffCols     = numel(epochContrast);
contrastPairs = zeros(nDiffCols, 2);   % each row = [ep_a, ep_b]

for c = 1:nDiffCols
    tok = regexp(epochContrast{c}, '^\s*ep(\d+)\s*-\s*ep(\d+)\s*$', ...
                 'tokens', 'once');
    if isempty(tok)
        error('plotKeyEpochTraces:badContrast', ...
              'Invalid epochContrast entry ''%s''. Expected format ''ep#-ep#''.', ...
              epochContrast{c});
    end
    ep_a = str2double(tok{1});
    ep_b = str2double(tok{2});
    if ep_a > numel(epochNames) || ep_b > numel(epochNames) || ep_a < 1 || ep_b < 1
        error('plotKeyEpochTraces:badContrast', ...
              'Contrast ''%s'' references an epoch outside 1..%d.', ...
              epochContrast{c}, numel(epochNames));
    end
    contrastPairs(c, :) = [ep_a, ep_b];
end

% ------------------------------------------------------------------ %
%  Layout                                                             %
% ------------------------------------------------------------------ %
nGroups        = numel(data);
nMuscles       = length(msNames);
nMusclesPerFig = 5;
nFigsPerGroup  = ceil(nMuscles / nMusclesPerFig);

nEpochCols    = numel(epochNames);
nColsPerGroup = nEpochCols + nDiffCols;

% Warn if combined layout will be too cramped
if plotGrpTogether && nColsPerGroup * nGroups > 10
    warning('plotKeyEpochTraces:tooManyCols', ...
        ['plotGrpTogether=true requested with %d total columns ' ...
         '(%d per group x %d groups). Recommended <= 10 for readability.'], ...
         nColsPerGroup * nGroups, nColsPerGroup, nGroups);
end

% Define how groups are batched into figures.
%   plotGrpTogether=false -> one batch per group (original behavior)
%   plotGrpTogether=true  -> single batch containing all groups
if plotGrpTogether
    groupBatches = {1:nGroups};
else
    groupBatches = num2cell(1:nGroups);
end

subjectColors = lines(20);

% ------------------------------------------------------------------ %
%  Main plotting loop                                                 %
% ------------------------------------------------------------------ %
for fb = 1:numel(groupBatches)

    grpsInFig  = groupBatches{fb};
    nGrpInFig  = numel(grpsInFig);
    nTotalCols = nColsPerGroup * nGrpInFig;

    % Skip a batch entirely if every group in it is empty
    if all(cellfun(@isempty, data(grpsInFig)))
        continue;
    end

    for figIdx = 1:nFigsPerGroup

        % Muscle indices for this figure
        mStart = (figIdx - 1) * nMusclesPerFig + 1;
        mEnd   = min(figIdx * nMusclesPerFig, nMuscles);
        mList  = mStart:mEnd;
        nRows  = length(mList);

        if plotGrpTogether
            figName = sprintf('All Groups  |  Muscles %d-%d', mStart, mEnd);
        else
            figName = sprintf('Group %d  |  Muscles %d-%d', grpsInFig(1), mStart, mEnd);
        end

        f = figure('Name', figName, 'Color', 'w', ...
                   'Units', 'normalized', 'OuterPosition', [0 0 1 1]);

        axHandles = gobjects(nRows, nTotalCols);

        for ri = 1:nRows           % row index within figure
            m = mList(ri);         % actual muscle index

            for gi = 1:nGrpInFig
                g = grpsInFig(gi);
                if isempty(data{g}), continue; end

                cellData = data{g};   % [nIntervals x nMuscles x nEpochs x nSubjects]
                [nIntervals, ~, ~, nSubjects] = size(cellData);
                xVals = 1:nIntervals;

                if nSubjects > size(subjectColors, 1)
                    subjectColors = lines(nSubjects);
                end

                for col = 1:nColsPerGroup

                    absCol = (gi - 1) * nColsPerGroup + col;
                    axHandles(ri, absCol) = subplot(nRows, nTotalCols, ...
                                                    (ri - 1) * nTotalCols + absCol);
                    hold on; box on;

                    %--- Determine which data to plot ------------------------
                    if col <= nEpochCols
                        ep       = col;
                        yData    = squeeze(cellData(:, m, ep, :));
                        colTitle = epochNames{ep};
                    else
                        cIdx     = col - nEpochCols;
                        ep_a     = contrastPairs(cIdx, 1);
                        ep_b     = contrastPairs(cIdx, 2);
                        yData    = squeeze(cellData(:, m, ep_a, :)) - ...
                                   squeeze(cellData(:, m, ep_b, :));
                        colTitle = sprintf('%s - %s', epochNames{ep_a}, epochNames{ep_b});
                    end

                    %--- Individual subjects ---------------------------------
                    for s = 1:nSubjects
                        plot(xVals, yData(:, s), ...
                             'Color', [subjectColors(s,:), 0.45], ...
                             'LineWidth', 1);
                    end

                    %--- Group mean +/- SD -----------------------------------
                    groupMean = mean(yData, 2, 'omitnan');
                    groupSD   = std(yData, 0, 2, 'omitnan');

                    xFill = [xVals, fliplr(xVals)];
                    yFill = [groupMean + groupSD; flipud(groupMean - groupSD)]';
                    fill(xFill, yFill, [0.2 0.2 0.2], ...
                         'FaceAlpha', 0.15, 'EdgeColor', 'none');

                    plot(xVals, groupMean, 'k-', 'LineWidth', 2);

                    %--- Labels ----------------------------------------------
                    if absCol == 1
                        ylabel(msNames{m}, 'FontWeight', 'bold', 'FontSize', 10);
                    end
                    if col > nEpochCols
                        yline(0, 'r--');
                    end

                    if ri == nRows
                        xlabel('Intervals within strides', 'FontSize', 9);
                    else
                        set(gca, 'XTickLabel', []);
                    end

                    if ri == 1
                        if plotGrpTogether
                            title({groupNamesFormatted{g}, colTitle}, ...
                                  'FontSize', 9, 'FontWeight', 'bold');
                        else
                            title(colTitle, 'FontSize', 9, 'FontWeight', 'bold');
                        end
                    end

                    xlim([1 nIntervals]);

                end % col loop
            end % group-in-fig loop
        end % muscle row loop

        %--- Super-title ---------------------------------------------------
        if plotGrpTogether
            sgtitle(sprintf('All Groups  -  Muscles %d %s to %d %s', ...
                    mStart, msNames{mStart}, mEnd, msNames{mEnd}), ...
                    'FontSize', 13, 'FontWeight', 'bold');
        else
            g0 = grpsInFig(1);
            sgtitle(sprintf('Group %s  -  Muscles %d %s to %d %s', ...
                    groupNamesFormatted{g0}, mStart, msNames{mStart}, mEnd, msNames{mEnd}), ...
                    'FontSize', 13, 'FontWeight', 'bold');
        end

        %--- Link axes per row across all groups in the figure -------------
        if syncYAxis
            for ri = 1:nRows
                traceCols = [];
                diffCols  = [];
                for gi = 1:nGrpInFig
                    base      = (gi - 1) * nColsPerGroup;
                    traceCols = [traceCols, base + (1:nEpochCols)]; %#ok<AGROW>
                    if nDiffCols > 0
                        diffCols = [diffCols, base + (nEpochCols+1 : nColsPerGroup)]; %#ok<AGROW>
                    end
                end
                % Drop placeholder handles where data{g} was empty
                traceCols = traceCols(arrayfun(@(c) isgraphics(axHandles(ri, c)), traceCols));
                diffCols  = diffCols (arrayfun(@(c) isgraphics(axHandles(ri, c)), diffCols ));

                if numel(traceCols) > 1
                    linkaxes(axHandles(ri, traceCols));
                end
                if numel(diffCols) > 1
                    linkaxes(axHandles(ri, diffCols));
                end
            end
        end

        %--- Save ----------------------------------------------------------
        if saveResAndFigure
            set(gcf, 'renderer', 'painters');
            if plotGrpTogether
                grpTag = 'AllGroups';
            else
                grpTag = groupNamesFormatted{grpsInFig(1)};
            end
            fname = [resDir grpTag '_ms' num2str(mStart) msNames{mStart} ...
                     '_' num2str(mEnd) msNames{mEnd}];
            saveas(f, fname);
            saveas(f, fname, 'png');
        end

    end % figIdx
end % group batch

end