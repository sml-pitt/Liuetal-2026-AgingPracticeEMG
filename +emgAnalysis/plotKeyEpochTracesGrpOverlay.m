function plotKeyEpochTracesGrpOverlay(data, msNames, epochNames, ...
                        groupNamesFormatted, saveResAndFigure, resDir, ...
                        syncYAxis, groupColors)
%PLOTKEYEPOCHTRACESGRPOVERLAY Overlay group mean +/- SE stride-interval traces.
%
% For each muscle (row) and each epoch (column) the function draws ONE panel
% in which every group is overlaid on the SAME axes:
%   - the group mean (solid line, one color per group),
%   - a +/- 1 SE band (shaded region, a lighter tint of the group color).
% Unlike emgAnalysis.plotKeyEpochTraces (which draws one line per subject,
% a group-mean line, and a +/-1 SD band, and can place groups side-by-side),
% this function draws NO individual-subject traces and ALWAYS overlays the
% groups in the same panel so they can be compared directly.
%
% Up to 5 muscles are placed in one figure; with more muscles multiple
% figures are produced (e.g. 20 muscles -> 4 figures), one muscle per row.
%
% [OUTPUT]
%   - none. Figures are drawn and, if requested, written to disk.
% [INPUT]
%   - data: cell array {1 x nGroups}. Each cell is a numeric 4D array of
%        size [nIntervals x nMuscles x nEpochs x nSubjects]. Empty cells
%        are skipped. NaNs are ignored in the mean and SE; the SE uses the
%        per-interval count of non-NaN subjects (so NaN-padded subjects do
%        not inflate n).
%   - msNames: 1 x nMuscles cell array of muscle-name strings.
%   - epochNames: 1 x nEpochs cell array of epoch-name strings; one plotted
%        column per entry, e.g. {'Pre y','Post y','Reactive','Contextual'}.
%   - groupNamesFormatted: 1 x nGroups cell array of group-name strings,
%        used in the legend and in saved filenames.
%   - saveResAndFigure: logical. If true, each figure is saved (.fig + .png)
%        into resDir.
%   - resDir: char/string. Output directory to write saved figures to (must
%        end with a path separator). Only used when saveResAndFigure is true.
%   - syncYAxis: OPTIONAL, DEFAULT true. logical. If true, the epoch columns
%        within each muscle row share a y-axis (linkaxes per row across the
%        columns). y-limits are NOT linked across muscles (rows), because
%        different muscles differ in magnitude.
%   - groupColors: OPTIONAL, DEFAULT lines(nGroups). nGroups x 3 RGB matrix
%        (values in [0 1]); row g is the mean-line color for group g. The
%        SE band uses a lighter tint of the same color. Pass explicit colors
%        to control the group-to-color mapping, e.g. for group1=YA (#D75427)
%        and group2=OA (#0B72B9):
%          [0.8431 0.3294 0.1529;    % #D75427
%           0.0431 0.4471 0.7255];   % #0B72B9
%
% Examples:
%   % group 1 = YA (#D75427), group 2 = OA (#0B72B9)
%   grpColors = [0.8431 0.3294 0.1529; 0.0431 0.4471 0.7255];
%   emgAnalysis.plotKeyEpochTracesGrpOverlay(dataKeyPrePost, msNames, ...
%       epochNamesCurr, groupNamesFormatted, true, resDirCur, true, grpColors);
%
% See also: emgAnalysis.plotKeyEpochTraces

% $Author: Shuqi Liu $	$Date: 2026/07/21 $	$Revision: 0.1 $
% Copyright: Sensorimotor Learning Laboratory 2026

% ------------------------------------------------------------------ %
%  Defaults / argument parsing                                        %
% ------------------------------------------------------------------ %
nGroups = numel(data);
if nargin < 7 || isempty(syncYAxis)
    syncYAxis = true;
end
if nargin < 8 || isempty(groupColors)
    groupColors = lines(nGroups);
end
if size(groupColors, 1) < nGroups
    error('plotKeyEpochTracesGrpOverlay:tooFewColors', ...
          'groupColors has %d row(s) but there are %d group(s).', ...
          size(groupColors, 1), nGroups);
end

firstNonEmpty = find(~cellfun(@isempty, data), 1);
if isempty(firstNonEmpty)
    warning('plotKeyEpochTracesGrpOverlay:emptyData', ...
            'All group cells are empty; nothing to plot.');
    return;
end
nIntervals = size(data{firstNonEmpty}, 1);
xVals      = 1:nIntervals;

% ------------------------------------------------------------------ %
%  Layout                                                             %
% ------------------------------------------------------------------ %
nMuscles       = numel(msNames);
nEpochs        = numel(epochNames);
nMusclesPerFig = 5;
nFigs          = ceil(nMuscles / nMusclesPerFig);

% Lighter tint of each group color for the SE band (blend toward white).
lightenFactor = 0.65;                                   % 0 = original, 1 = white
bandColors    = groupColors + (1 - groupColors) * lightenFactor;

% ------------------------------------------------------------------ %
%  Main plotting loop                                                 %
% ------------------------------------------------------------------ %
for figIdx = 1:nFigs

    % Muscle indices for this figure
    mStart = (figIdx - 1) * nMusclesPerFig + 1;
    mEnd   = min(figIdx * nMusclesPerFig, nMuscles);
    mList  = mStart:mEnd;
    nRows  = numel(mList);

    figName = sprintf('Group overlay  |  Muscles %d-%d', mStart, mEnd);
    f = figure('Name', figName, 'Color', 'w', ...
               'Units', 'normalized', 'OuterPosition', [0 0 1 1]);

    axHandles  = gobjects(nRows, nEpochs);
    legHandles = gobjects(1, nGroups);   % one mean-line proxy per group

    for ri = 1:nRows           % row index within figure
        m = mList(ri);         % actual muscle index

        for col = 1:nEpochs

            ax = subplot(nRows, nEpochs, (ri - 1) * nEpochs + col);
            axHandles(ri, col) = ax;
            hold on; box on;

            for g = 1:nGroups
                if isempty(data{g}), continue; end

                cellData = data{g};   % [nIntervals x nMuscles x nEpochs x nSubjects]
                yData    = squeeze(cellData(:, m, col, :));  % [nIntervals x nSubjects]

                %--- Mean and standard error (ignoring NaN padding) ------
                % SE uses the per-interval count of valid (non-NaN) subjects.
                nValid    = sum(~isnan(yData), 2);
                groupMean = mean(yData, 2, 'omitnan');
                groupSD   = std(yData, 0, 2, 'omitnan');
                groupSE   = groupSD ./ sqrt(nValid);
                groupSE(nValid == 0) = NaN;

                %--- SE band (lighter tint) ------------------------------
                valid = isfinite(groupMean) & isfinite(groupSE);
                if any(valid)
                    xv    = xVals(valid);
                    mu    = groupMean(valid);
                    se    = groupSE(valid);
                    xFill = [xv, fliplr(xv)];
                    yFill = [mu + se; flipud(mu - se)]';
                    fill(xFill, yFill, bandColors(g, :), ...
                         'FaceAlpha', 0.50, 'EdgeColor', 'none');
                end

                %--- Mean line -------------------------------------------
                h = plot(xVals, groupMean, '-', ...
                         'Color', groupColors(g, :), 'LineWidth', 2);
                if ~isgraphics(legHandles(g))
                    legHandles(g) = h;
                end
            end % group loop

            %--- Labels ----------------------------------------------------
            if col == 1
                ylabel(msNames{m}, 'FontWeight', 'bold', 'FontSize', 10);
            end
            if ri == nRows
                xlabel('Intervals within strides', 'FontSize', 9);
            else
                set(gca, 'XTickLabel', []);
            end
            if ri == 1
                title(epochNames{col}, 'FontSize', 9, 'FontWeight', 'bold');
            end

            xlim([1 nIntervals]);

        end % col loop
    end % muscle row loop

    %--- Legend (group -> color) ---------------------------------------
    validLeg = arrayfun(@(hh) isgraphics(hh), legHandles);
    if any(validLeg)
        legend(axHandles(1, nEpochs), legHandles(validLeg), ...
               groupNamesFormatted(validLeg), 'Location', 'best', ...
               'Box', 'off', 'FontSize', 8);
    end

    %--- Super-title ---------------------------------------------------
    sgtitle(sprintf('Group overlay (mean \\pm SE)  -  Muscles %d %s to %d %s', ...
            mStart, msNames{mStart}, mEnd, msNames{mEnd}), ...
            'FontSize', 13, 'FontWeight', 'bold');

    %--- Link y-axis per muscle row across the epoch columns -----------
    if syncYAxis
        for ri = 1:nRows
            rowAx = axHandles(ri, :);
            rowAx = rowAx(arrayfun(@(a) isgraphics(a), rowAx));
            if numel(rowAx) > 1
                linkaxes(rowAx, 'y');
            end
        end
    end

    %--- Save ----------------------------------------------------------
    if saveResAndFigure
        set(gcf, 'renderer', 'painters');
        fname = [resDir 'GrpOverlay_ms' num2str(mStart) msNames{mStart} ...
                 '_' num2str(mEnd) msNames{mEnd}];
        set(gcf,'renderer','painters');
        saveas(f, fname);
        saveas(f, fname, 'png');
        saveas(f, fname, 'epsc');
    end

end % figIdx

end
