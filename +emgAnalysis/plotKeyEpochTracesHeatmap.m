function plotKeyEpochTracesHeatmap(data, msNames, epochNames, ...
                        groupNamesFormatted, saveResAndFigure, resDir, ...
                        groupOrder, phaseBoundaries, phaseLabels, alpha, ...
                        fdrScope, testMode, saveNameSuffix)
%PLOTKEYEPOCHTRACESHEATMAP Row-per-group checkerboard heatmaps of mean traces,
% with a group-difference row and non-parametric significance dots.
%
% LAYOUT (changed from the original single-row version):
% Epochs run left-to-right as columns (one column per epoch). Groups run
% top-to-bottom as rows, in groupOrder. So the figure is nRows x nEpochs.
%   - nGroups == 1 : 1 row (that group's mean).
%   - nGroups == 2 : 2 rows of group means; a 3rd difference row
%                    (mean(row1 group) - mean(row2 group) per epoch) is added
%                    ONLY when testMode is 'betweenGroup'.
%   - nGroups  > 2 : nGroups rows (one mean per group). No difference row.
%
% The test is chosen explicitly via testMode (default 'no'), NOT inferred
% from the number of groups:
%   - 'no'          : means only. No test, no dots, no difference row.
%   - 'withinGroup' : for every group and every (interval, muscle, epoch), a
%                     Wilcoxon signed-rank test of that group's subject values
%                     against 0. Dots are drawn on each group's OWN row. Works
%                     for any nGroups (there is no difference row).
%   - 'betweenGroup': an unpaired Wilcoxon rank-sum / Mann-Whitney U test
%                     between the two groups for every (interval, muscle,
%                     epoch). Requires exactly 2 groups; the difference row is
%                     added and the dots are drawn on it.
%
% Each heatmap has nMuscles rows and nIntervals columns. Row i is muscle
% msNames{i} (msNames{1} at the top); column j is the j-th interval within
% the stride. The mean-heatmap value is the across-subject MEAN (NaNs
% omitted). No individual-subject data is shown.
%
% STATISTICS (non-parametric; require the Statistics & ML Toolbox):
%   - 1 group : for every (interval i, muscle j, epoch ep) a Wilcoxon
%       signed-rank test (signrank) asks whether data{1}(i,j,ep,:) differs
%       from 0 (two-sided, tests the median). Dots are drawn on the group row.
%   - 2 groups: for every (i,j,ep) an unpaired Wilcoxon rank-sum /
%       Mann-Whitney U test (ranksum) compares data{g1}(i,j,ep,:) vs
%       data{g2}(i,j,ep,:), where g1/g2 are the first/second groups in
%       groupOrder (two-sided). Dots are drawn on the difference row (row 3).
%   NaNs are removed per cell before testing. A cell with fewer than 2
%   usable values (per group) is not tested (p = NaN, no dot). Note that with
%   very small n these tests cannot reach p < 0.05 regardless of effect.
%
% SIGNIFICANCE DOTS (drawn only on the stats row described above):
%   - small black dot : uncorrected p < alpha.
%   - big   black dot : p < alpha after Benjamini-Hochberg FDR correction.
%   FDR-significant cells are, by construction, a subset of the uncorrected-
%   significant cells, so each significant cell gets exactly one dot (big if
%   it survives FDR, otherwise small).
%
% VISUAL STYLE follows the lab "checkerboard" EMG figures (e.g. Iturralde &
% Torres-Oviedo, eNeuro 2019, Fig. 1B right panel): diverging blue-white-red
% colormap, symmetric color axis (blue = decrease, red = increase), square
% cells with a thin cell grid, muscle labels down the left, bold vertical
% gait-phase dividers with phase labels, and a bold horizontal divider
% between the two legs at the midpoint row (muscle set assumed symmetric:
% one leg first, the other second). Colors come from
% emgAnalysis.emgRegressionHelper.setupColormap; the group-mean rows get
% their color axis / colorbar from setupCheckerBoardColor. The difference
% row is given its OWN symmetric color axis and colorbar, scaled to the
% observed difference magnitude, because a mean difference is a different
% quantity from a mean and would otherwise saturate the group-mean scale.
%
% [OUTPUT]
%   - none. One figure is drawn and, if requested, written to disk.
% [INPUT]
%   - data: cell array {1 x nGroups}. Each cell is a numeric 4D array of size
%        [nIntervals x nMuscles x nEpochs x nSubjects]. Empty cells produce
%        blank columns. NaNs are omitted from means and removed before tests.
%   - msNames: 1 x nMuscles cell array of muscle-name strings. Defines the
%        heatmap row order (top row = msNames{1}).
%   - epochNames: 1 x nEpochs cell array of epoch-name strings; one column
%        per epoch, e.g. {'Pre y','Post y','Reactive','Contextual'}.
%   - groupNamesFormatted: 1 x nGroups cell array of group-name strings, used
%        in row labels, the difference-row label, and the saved filename.
%   - saveResAndFigure: logical. If true, the figure is saved (.fig + .png)
%        into resDir.
%   - resDir: char/string. Output directory (must end with a path
%        separator). Only used when saveResAndFigure is true.
%   - groupOrder: OPTIONAL, DEFAULT 1:nGroups. Top-to-bottom order in which
%        groups occupy the rows. For 2 groups the difference row is
%        mean(groupOrder(1)) - mean(groupOrder(2)); e.g. data = {YA,OA} with
%        groupOrder [2 1] puts OA on row 1, YA on row 2, and the difference
%        row shows OA - YA.
%   - phaseBoundaries: OPTIONAL. Column indices AFTER which a bold phase
%        divider is drawn. DEFAULT [2 6 8] when nIntervals == 12 (2 DS /
%        4 SINGLE / 2 DS / 4 SWING), otherwise []. Omitting it OR passing []
%        applies this default (so [] can be used as a placeholder to reach
%        later arguments without losing the dividers). To actually suppress
%        the dividers, pass an out-of-range value such as 0.
%   - phaseLabels: OPTIONAL, cell array of one label per phase group (i.e.
%        numel(phaseBoundaries)+1 labels), shown as x-tick labels centered
%        under each group. Omitting it OR passing [] applies the default:
%        {'DS','SINGLE','DS','SWING'} when the default boundaries are in use,
%        otherwise {} (x-ticks fall back to [1 nIntervals]).
%   - alpha: OPTIONAL, DEFAULT 0.05. Significance threshold used both for the
%        uncorrected (small-dot) test and as the FDR level q for the
%        corrected (big-dot) test. Ignored when testMode is 'no'.
%        (Replaces the old sigMask argument, which has been removed because
%        dots are now computed from the tests.)
%   - fdrScope: OPTIONAL, DEFAULT 'all'. Family over which the BH FDR
%        correction is applied: 'all' pools every tested (interval x muscle x
%        epoch) cell into one family; 'epoch' corrects within each epoch
%        separately. For 'withinGroup' the correction is applied per group
%        (each group is its own family), scoped by this setting. Ignored when
%        testMode is 'no'. This is a genuine analysis choice, not cosmetic.
%   - testMode: OPTIONAL, DEFAULT 'no'. One of 'no', 'withinGroup', or
%        'betweenGroup' (case-insensitive), selecting the statistical test as
%        described in the header above. 'betweenGroup' requires exactly two
%        groups.
%   - saveNameSuffix: OPTIONAL, DEFAULT ''. char/string appended verbatim to
%        the saved filename (before the extension), e.g. '_prePost' or
%        '_v2'. Include your own leading separator ('_', '-') if you want one;
%        it is concatenated as-is. Only used when saveResAndFigure is true.
%
% Examples:
%   % means only (default): OA on top, then YA. No tests, no difference row.
%   emgAnalysis.plotKeyEpochTracesHeatmap(dataKeyPrePost, msNames, ...
%       epochNamesCurr, groupNamesFormatted, true, resDirCur, [2 1]);
%
%   % between-group test + OA-YA difference row (testMode is the 12th arg;
%   % pass [] for the intermediate args to keep their defaults), saved with a
%   % filename suffix
%   emgAnalysis.plotKeyEpochTracesHeatmap(dataKeyPrePost, msNames, ...
%       epochNamesCurr, groupNamesFormatted, true, resDirCur, [2 1], ...
%       [], [], [], [], 'betweenGroup', '_prePost');
%
%   % within-group test vs 0 for every group, FDR within each epoch, alpha .01
%   emgAnalysis.plotKeyEpochTracesHeatmap(dataKeyPrePost, msNames, ...
%       epochNamesCurr, groupNamesFormatted, false, '', [], [2 6 8], ...
%       {'DS','SINGLE','DS','SWING'}, 0.01, 'epoch', 'withinGroup');
%
% See also: emgAnalysis.plotKeyEpochTraces, ...
%           emgAnalysis.emgRegressionHelper.setupCheckerBoardColor, ...
%           emgAnalysis.emgRegressionHelper.setupColormap, ...
%           ranksum, signrank

% $Author: Shuqi Liu, Claude $	$Date: 2026/08/17 $	$Revision: 0.3 $
% Copyright: Sensorimotor Learning Laboratory 2026

% ------------------------------------------------------------------ %
%  Defaults / argument parsing                                        %
% ------------------------------------------------------------------ %
nGroups = numel(data);
if nargin < 7 || isempty(groupOrder)
    groupOrder = 1:nGroups;
end
if numel(groupOrder) ~= nGroups || ~isequal(sort(groupOrder(:)'), 1:nGroups)
    error('plotKeyEpochTracesHeatmap:badGroupOrder', ...
          'groupOrder must be a permutation of 1:%d.', nGroups);
end

firstNonEmpty = find(~cellfun(@isempty, data), 1);
if isempty(firstNonEmpty)
    warning('plotKeyEpochTracesHeatmap:emptyData', ...
            'All group cells are empty; nothing to plot.');
    return;
end

nMuscles   = numel(msNames);
nEpochs    = numel(epochNames);
nIntervals = size(data{firstNonEmpty}, 1);

% Phase dividers / labels default to the lab's standard 12-interval layout.
% Empty is treated like "not provided" so [] placeholders keep the defaults.
if nargin < 8 || isempty(phaseBoundaries)
    if nIntervals == 12
        phaseBoundaries = [2 6 8];
    else
        phaseBoundaries = [];
    end
end
if nargin < 9 || isempty(phaseLabels)
    if isequal(phaseBoundaries, [2 6 8])
        phaseLabels = {'DS','SINGLE','DS','SWING'};
    else
        phaseLabels = {};
    end
end
if nargin < 10 || isempty(alpha)
    alpha = 0.05;
end
if ~(isnumeric(alpha) && isscalar(alpha) && alpha > 0 && alpha < 1)
    error('plotKeyEpochTracesHeatmap:badAlpha', ...
          'alpha must be a scalar in (0,1).');
end
if nargin < 11 || isempty(fdrScope)
    fdrScope = 'all';
end
fdrScope = lower(char(fdrScope));
if ~ismember(fdrScope, {'all','epoch'})
    warning('plotKeyEpochTracesHeatmap:badFdrScope', ...
        'fdrScope must be ''all'' or ''epoch''; defaulting to ''all''.');
    fdrScope = 'all';
end
if nargin < 12 || isempty(testMode)
    testMode = 'no';
end
testMode = lower(char(testMode));
switch testMode
    case {'no','withingroup','betweengroup'}
        % ok
    otherwise
        error('plotKeyEpochTracesHeatmap:badTestMode', ...
              'testMode must be ''no'', ''withinGroup'' or ''betweenGroup''.');
end
doWithin  = strcmp(testMode, 'withingroup');
doBetween = strcmp(testMode, 'betweengroup');
if doBetween && nGroups ~= 2
    error('plotKeyEpochTracesHeatmap:betweenNeedsTwoGroups', ...
          'testMode ''betweenGroup'' requires exactly 2 groups (got %d).', ...
          nGroups);
end
if nargin < 13 || isempty(saveNameSuffix)
    saveNameSuffix = '';
end
if ~(ischar(saveNameSuffix) || (isstring(saveNameSuffix) && isscalar(saveNameSuffix)))
    error('plotKeyEpochTracesHeatmap:badSaveNameSuffix', ...
          'saveNameSuffix must be a char row vector or a string scalar.');
end
saveNameSuffix = char(saveNameSuffix);

% Guard the dividers so out-of-range indices are ignored rather than error.
phaseBoundaries = phaseBoundaries(phaseBoundaries >= 1 & phaseBoundaries < nIntervals);
if ~isempty(phaseLabels) && numel(phaseLabels) ~= numel(phaseBoundaries) + 1
    warning('plotKeyEpochTracesHeatmap:phaseLabelMismatch', ...
        'numel(phaseLabels) should be numel(phaseBoundaries)+1; ignoring labels.');
    phaseLabels = {};
end

% Cosmetic constants (checkerboard look)
cellGridColor  = [1 1 1] * 0.80;   % thin separators between cells
cellGridWidth  = 0.25;
phaseLineColor = [0 0 0];          % bold phase-group dividers
phaseLineWidth = 1.25;
axisLineWidth  = 0.5;
smallDotSize   = 6;                % uncorrected p < alpha
bigDotSize     = 18;               % p < alpha after FDR

% ------------------------------------------------------------------ %
%  Layout decisions                                                   %
% ------------------------------------------------------------------ %
hasDiffRow = doBetween && (nGroups == 2);
nGroupRows = nGroups;
nRows      = nGroupRows + double(hasDiffRow);   % +1 row for the difference

% ------------------------------------------------------------------ %
%  Statistics (per interval x muscle x epoch)                         %
% ------------------------------------------------------------------ %
% Significance masks are stored to match where the dots are drawn:
%   withinGroup  -> sigRawByGroup{g}, sigFDRByGroup{g}  (one per group row)
%   betweenGroup -> sigRawDiff, sigFDRDiff              (the difference row)
% Each mask is logical [nIntervals x nMuscles x nEpochs]; NaN p-values (cells
% not tested, e.g. too few subjects) are false in both masks.
sigRawByGroup = cell(1, nGroups);
sigFDRByGroup = cell(1, nGroups);
sigRawDiff    = false(nIntervals, nMuscles, nEpochs);
sigFDRDiff    = false(nIntervals, nMuscles, nEpochs);
statLabel     = '';

if doWithin
    statLabel = 'Wilcoxon signed-rank vs 0 (within group)';
    for g = 1:nGroups
        sigRawByGroup{g} = false(nIntervals, nMuscles, nEpochs);
        sigFDRByGroup{g} = false(nIntervals, nMuscles, nEpochs);
        if isempty(data{g})
            continue;
        end
        pmat = nan(nIntervals, nMuscles, nEpochs);
        for ep = 1:nEpochs
            for i = 1:nIntervals
                for j = 1:nMuscles
                    x = squeeze(data{g}(i, j, ep, :));
                    x = x(~isnan(x));
                    if numel(x) >= 2
                        pmat(i, j, ep) = signrank(x);   % median vs 0
                    end
                end
            end
        end
        sigRawByGroup{g} = pmat < alpha;                % NaN < alpha -> false
        sigFDRByGroup{g} = local_fdrMask(pmat, alpha, fdrScope);
    end

elseif doBetween
    statLabel = 'Wilcoxon rank-sum (unpaired) between groups';
    g1 = groupOrder(1);
    g2 = groupOrder(2);
    if isempty(data{g1}) || isempty(data{g2})
        warning('plotKeyEpochTracesHeatmap:emptyGroupForStats', ...
            ['A group cell is empty; the between-group test cannot be ' ...
             'computed. The difference row is drawn without dots.']);
    else
        pmat = nan(nIntervals, nMuscles, nEpochs);
        for ep = 1:nEpochs
            for i = 1:nIntervals
                for j = 1:nMuscles
                    x = squeeze(data{g1}(i, j, ep, :));
                    y = squeeze(data{g2}(i, j, ep, :));
                    x = x(~isnan(x));
                    y = y(~isnan(y));
                    if numel(x) >= 2 && numel(y) >= 2
                        pmat(i, j, ep) = ranksum(x, y);  % Mann-Whitney U
                    end
                end
            end
        end
        sigRawDiff = pmat < alpha;
        sigFDRDiff = local_fdrMask(pmat, alpha, fdrScope);
    end
end

% ------------------------------------------------------------------ %
%  Figure + shared geometry                                           %
% ------------------------------------------------------------------ %
f = figure('Name', 'Group x epoch heatmaps', 'Color', 'w', ...
           'Units', 'normalized', 'OuterPosition', [0 0 1 1]);

ph = gobjects(nRows, nEpochs);   % axes grid

% x/y positions of the internal cell-grid and the phase-group centers
cellEdgesX = 1.5:1:(nIntervals - 0.5);
cellEdgesY = 1.5:1:(nMuscles - 0.5);
groupEdges = [0.5, phaseBoundaries + 0.5, nIntervals + 0.5];
groupCtr   = (groupEdges(1:end-1) + groupEdges(2:end)) / 2;

% Between-leg divider row (muscle set assumed symmetric: leg1 then leg2).
if mod(nMuscles, 2) == 0
    legSplitRow = nMuscles / 2;
else
    legSplitRow = [];
    warning('plotKeyEpochTracesHeatmap:oddMuscleCount', ...
        ['nMuscles (%d) is odd; cannot split into two equal legs, ' ...
         'so the leg divider is skipped.'], nMuscles);
end

% ------------------------------------------------------------------ %
%  Draw each row x epoch panel                                        %
% ------------------------------------------------------------------ %
for r = 1:nRows
    isDiffRow = hasDiffRow && (r == nRows);

    % Which significance masks (if any) this row draws.
    %   withinGroup  -> each group row uses its own mask
    %   betweenGroup -> only the difference row draws dots
    rowSigRaw = [];
    rowSigFDR = [];
    if isDiffRow
        dotsThisRow = doBetween;
        rowSigRaw   = sigRawDiff;
        rowSigFDR   = sigFDRDiff;
    else
        g = groupOrder(r);
        dotsThisRow = doWithin;
        if doWithin
            rowSigRaw = sigRawByGroup{g};
            rowSigFDR = sigFDRByGroup{g};
        end
    end

    for ep = 1:nEpochs
        ax = subplot(nRows, nEpochs, (r - 1) * nEpochs + ep);
        ph(r, ep) = ax;
        hold(ax, 'on');

        %--- Heatmap values ----------------------------------------------
        heat = [];
        if isDiffRow
            g1 = groupOrder(1);
            g2 = groupOrder(2);
            if ~isempty(data{g1}) && ~isempty(data{g2})
                m1   = squeeze(mean(data{g1}(:, :, ep, :), 4, 'omitnan')); % [int x ms]
                m2   = squeeze(mean(data{g2}(:, :, ep, :), 4, 'omitnan'));
                heat = (m1 - m2).';                                        % [ms x int]
            end
        else
            if ~isempty(data{g})
                meanIM = squeeze(mean(data{g}(:, :, ep, :), 4, 'omitnan')); % [int x ms]
                heat   = meanIM.';                                          % [ms x int]
            end
        end
        if ~isempty(heat)
            him = imagesc(ax, heat);
            set(him, 'AlphaData', ~isnan(heat));   % NaN -> transparent
        end

        %--- Thin cell grid (checkerboard separators) --------------------
        for xg = cellEdgesX
            plot(ax, [xg xg], [0.5, nMuscles + 0.5], '-', ...
                 'Color', cellGridColor, 'LineWidth', cellGridWidth);
        end
        for yg = cellEdgesY
            plot(ax, [0.5, nIntervals + 0.5], [yg yg], '-', ...
                 'Color', cellGridColor, 'LineWidth', cellGridWidth);
        end

        %--- Bold gait-phase dividers ------------------------------------
        for b = phaseBoundaries
            plot(ax, [b + 0.5, b + 0.5], [0.5, nMuscles + 0.5], '-', ...
                 'Color', phaseLineColor, 'LineWidth', phaseLineWidth);
        end

        %--- Bold divider between the two legs ---------------------------
        if ~isempty(legSplitRow)
            plot(ax, [0.5, nIntervals + 0.5], ...
                 [legSplitRow + 0.5, legSplitRow + 0.5], '-', ...
                 'Color', phaseLineColor, 'LineWidth', phaseLineWidth);
        end

        %--- Significance dots -------------------------------------------
        if dotsThisRow
            bigMask   = rowSigFDR(:, :, ep);           % [int x ms]
            smallMask = rowSigRaw(:, :, ep) & ~bigMask; % raw-sig but not FDR-sig
            [xs, ys]  = find(smallMask);               % x = interval, y = muscle
            [xb, yb]  = find(bigMask);
            if ~isempty(xs)
                plot(ax, xs, ys, 'k.', 'MarkerSize', smallDotSize);
            end
            if ~isempty(xb)
                plot(ax, xb, yb, 'k.', 'MarkerSize', bigDotSize);
            end
        end

        %--- Axes styling ------------------------------------------------
        xlim(ax, [0.5 nIntervals + 0.5]);
        ylim(ax, [0.5 nMuscles + 0.5]);
        set(ax, 'YDir', 'reverse');                 % muscle 1 at the top
        set(ax, 'YTick', 1:nMuscles, 'YTickLabel', msNames);  % all panels
        if ~isempty(phaseLabels)
            set(ax, 'XTick', groupCtr, 'XTickLabel', phaseLabels);
        else
            set(ax, 'XTick', [1 nIntervals]);
        end
        set(ax, 'TickLength', [0 0], 'LineWidth', axisLineWidth, ...
                'Layer', 'top', 'Box', 'on');
        pbaspect(ax, [nIntervals nMuscles 1]);      % square cells

        % Row label (left column only): group name, or the difference label.
        if ep == 1
            if isDiffRow
                rowName = sprintf('%s - %s', ...
                    groupNamesFormatted{groupOrder(1)}, ...
                    groupNamesFormatted{groupOrder(2)});
            else
                rowName = groupNamesFormatted{g};
            end
            ylabel(ax, rowName, 'FontWeight', 'bold');
        end

        % Column title (top row only): epoch name.
        if r == 1
            title(ax, epochNames{ep}, 'FontSize', 10, 'FontWeight', 'bold');
        end
    end
end

% ------------------------------------------------------------------ %
%  Color style                                                        %
% ------------------------------------------------------------------ %
colormap(f, emgAnalysis.emgRegressionHelper.setupColormap());   % blue-white-red

% Group-mean rows: lab colorbar / CLim helper (applied to those axes only).
phGroups = ph(1:nGroupRows, :);
emgAnalysis.emgRegressionHelper.setupCheckerBoardColor(phGroups(:).');

% Difference row: its own symmetric CLim + colorbar (mean difference is a
% different quantity and would saturate the group-mean scale otherwise).
if hasDiffRow
    phDiff = ph(nRows, :);
    cl = 0;
    g1 = groupOrder(1);
    g2 = groupOrder(2);
    if ~isempty(data{g1}) && ~isempty(data{g2})
        for ep = 1:nEpochs
            m1 = mean(data{g1}(:, :, ep, :), 4, 'omitnan');
            m2 = mean(data{g2}(:, :, ep, :), 4, 'omitnan');
            cl = max(cl, max(abs(m1(:) - m2(:)), [], 'omitnan'));
        end
    end
    if isempty(cl) || ~isfinite(cl) || cl == 0
        cl = 1;
    end
    set(phDiff, 'CLim', [-cl cl]);
    cbd = colorbar(phDiff(end));
    ylabel(cbd, 'mean difference');
end

% ------------------------------------------------------------------ %
%  Super-title                                                        %
% ------------------------------------------------------------------ %
if strcmp(testMode, 'no')
    sgtitle(sprintf('Group x epoch mean heatmaps  (muscles %s to %s)', ...
            msNames{1}, msNames{end}), 'FontSize', 13, 'FontWeight', 'bold');
else
    sgtitle(sprintf(['Group x epoch mean heatmaps  (muscles %s to %s)\n' ...
            'dots: %s   |   small p<%.3g, big p<%.3g after FDR (%s)'], ...
            msNames{1}, msNames{end}, statLabel, alpha, alpha, fdrScope), ...
            'FontSize', 12, 'FontWeight', 'bold');
end

% ------------------------------------------------------------------ %
%  Save                                                               %
% ------------------------------------------------------------------ %
if saveResAndFigure
    set(gcf, 'renderer', 'painters');
    grpTag = strjoin(groupNamesFormatted(groupOrder), '_');
    fname  = [resDir 'Heatmap_' grpTag saveNameSuffix];
    saveas(f, fname);
    delete(findall(gcf, 'Type', 'Legend'));
    saveas(f, fname, 'png');
    saveas(f, fname, 'epsc');
end

end

% ====================================================================== %
%  Local helpers                                                         %
% ====================================================================== %
function mask = local_fdrMask(pmat, q, fdrScope)
%LOCAL_FDRMASK Apply Benjamini-Hochberg FDR to a p-value cube.
%
% [OUTPUT]
%   - mask: logical [nIntervals x nMuscles x nEpochs]. true where the null is
%        rejected at FDR level q.
% [INPUT]
%   - pmat: p-value cube [nIntervals x nMuscles x nEpochs] (NaN = not tested).
%   - q: target false discovery rate (e.g. 0.05).
%   - fdrScope: 'all' pools every cell into one family; 'epoch' corrects
%        within each epoch separately.
    mask = false(size(pmat));
    if strcmp(fdrScope, 'epoch')
        for ep = 1:size(pmat, 3)
            slice = pmat(:, :, ep);
            mask(:, :, ep) = reshape(local_bhFDR(slice(:), q), ...
                                     size(pmat, 1), size(pmat, 2));
        end
    else  % 'all'
        mask = reshape(local_bhFDR(pmat(:), q), size(pmat));
    end
end

function sig = local_bhFDR(p, q)
%LOCAL_BHFDR Benjamini-Hochberg FDR control.
%
% [OUTPUT]
%   - sig: logical, same size as p. true where the null is rejected at
%        FDR level q. NaN entries are excluded from the family and are false.
% [INPUT]
%   - p: vector of p-values (NaN allowed for untested cells).
%   - q: target false discovery rate (e.g. 0.05).
    sig   = false(size(p));
    valid = ~isnan(p);
    pv    = p(valid);
    m     = numel(pv);
    if m == 0
        return;
    end
    [ps, ord] = sort(pv(:));                 % ascending p-values
    thresh    = ((1:m)') / m * q;            % BH step-up thresholds
    kmax      = find(ps <= thresh, 1, 'last');
    keep      = false(m, 1);
    if ~isempty(kmax)
        keep(1:kmax) = true;                 % reject the kmax smallest p
    end
    sigv       = false(m, 1);
    sigv(ord)  = keep;                        % map ranks back to input order
    sig(valid) = sigv;
end
