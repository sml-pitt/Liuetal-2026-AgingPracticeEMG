classdef aiUtils
    %% ========== HELPER FUNCTIONS ==========
    methods(Static)    

        % ===============New Function Section: plotReactContextMuscles (with helpers below) ========================
        function [figHandles, statsTbl] = plotReactContextMuscles(x1react, x2context, msNames, linkXY)
            %PLOTREACTCONTEXTMUSCLES Pre/post react-vs-context scatter and signed pre-post angle, per muscle.
            %
            % [OUTPUT]
            %   - figHandles: 1 x 2 array of figure handles (5 muscles per figure).
            %   - statsTbl:   table (20 rows), columns muscle, nOA, nYA, p (rank-sum, uncorrected),
            %                 q (Benjamini-Hochberg FDR across all muscles).
            %
            % [INPUT]
            %   - x1react:   table, columns group, subID, visit, then 20 muscle columns
            %                (10 starting with 'f', 10 matched ones starting with 's').
            %                Values plotted on the x-axis.
            %   - x2context: table, same columns/muscles as x1react. Values plotted on
            %                the y-axis. Rows are matched to x1react by subID + visit,
            %                so row order does not need to be identical.
            %   - msNames:   cell array of char, the 20 muscle column names
            %                (10 starting with 'f', 10 matched ones starting with 's').
            %   - linkXY:    OPTIONAL, DEFAULT true, logical scalar.
            %                true  -> x and y share one square range per muscle
            %                         (visual angle = computed angle).
            %                false -> x and y each get their own range per muscle.
            %                In both cases OA and YA of the same muscle/row share limits,
            %                and nothing is shared across rows or muscles.
            %
            % Examples:
            %   figHandles = plotReactContextMuscles(x1react, x2context, msNames);
            %   [figHandles, statsTbl] = plotReactContextMuscles(x1react, x2context, msNames, false);
            %
            % See also: scatter, bar, errorbar, tiledlayout, ranksum
            
            % $Author: Shuqi Liu $	$Date: 2026/10/08 $	$Revision: 0.5 $
            % Copyright: Sensorimotor Learning Laboratory 2026
            
            if nargin < 4 || isempty(linkXY), linkXY = true; end
            
            %% ---- Config (edit if your variable names differ) ----
            grpVar = 'group';   % values 'OA' / 'YA'
            idVar  = 'subID';
            visVar = 'visit';   % values 'Pre' / 'Post'
            % OA = orange, YA = blue
            yaCol  = [0      0.4470 0.7410];
            oaCol  = [0.8500 0.3250 0.0980];
            nRowsPerFig = 5;
            barFillAlpha = 0.3;   % transparency of bar / dot fill in angle panels
            alphaLevel   = 0.05;  % significance threshold (uncorrected p and FDR q)
            % Sign convention: false -> counterclockwise is POSITIVE
            %                          (x-axis toward y-axis, e.g. (1,0) -> (0,1) = +90 deg)
            %                  true  -> clockwise is positive
            posIsClockwise = false;
            
            %% ---- Align x2context to x1react by subID + visit ----
            key1 = string(x1react.(idVar))   + "_" + string(x1react.(visVar));
            key2 = string(x2context.(idVar)) + "_" + string(x2context.(visVar));
            [tf, loc] = ismember(key1, key2);
            if ~all(tf)
                error('Some subID/visit rows in x1react are missing from x2context.');
            end
            x2context = x2context(loc, :);
            
            grp = string(x1react.(grpVar));
            sub = string(x1react.(idVar));
            vis = string(x1react.(visVar));
            
            %% ---- Muscle lists (fast 'f...' and matched slow 's...') ----
            fastVars = msNames(startsWith(msNames, 'f'));
            slowVars = strcat('s', extractAfter(fastVars, 1));
            assert(all(ismember(slowVars, msNames)), 'Not every f-muscle has a matching s-muscle.');
            assert(all(ismember(msNames, x2context.Properties.VariableNames)), ...
                'x2context is missing muscle columns present in x1react.');
            
            nMusc = numel(fastVars);
            nFigs = ceil(nMusc / nRowsPerFig);
            figHandles = gobjects(1, nFigs);
            rng(1);  % reproducible jitter
            signMult = 1 - 2*posIsClockwise;  % atan2d(cross,dot) is CCW-positive; flip if clockwise-positive
            grpNames = {'OA','YA'};
            cols = {oaCol, yaCol};
            
            %% ---- Stats pass: OA vs YA angle per muscle (all muscles plotted), then FDR ----
            plotVars = [fastVars(:); slowVars(:)];
            nAll = numel(plotVars);
            pAll = nan(nAll,1);  nOA = zeros(nAll,1);  nYA = zeros(nAll,1);
            for k = 1:nAll
                xk = x1react.(plotVars{k});
                yk = x2context.(plotVars{k});
                angk = cell(1,2);
                for g = 1:2
                    [pr, po] = emgAnalysis.aiUtils.getPrePost(xk, yk, sub, vis, grp == grpNames{g});
                    a = emgAnalysis.aiUtils.computeAngles(pr, po, signMult);
                    angk{g} = a(~isnan(a));
                end
                nOA(k) = numel(angk{1});  nYA(k) = numel(angk{2});
                if nOA(k) >= 1 && nYA(k) >= 1
                    pAll(k) = ranksum(angk{1}, angk{2});   % two-sided Wilcoxon rank-sum (Mann-Whitney U)
                end
            end
            qAll = emgAnalysis.aiUtils.bhFDR(pAll);
            statsTbl = table(plotVars, nOA, nYA, pAll, qAll, ...
                'VariableNames', {'muscle','nOA','nYA','p','q'});
            
            %% ---- Plotting ----
            for f = 1:nFigs
                figHandles(f) = figure('Color', 'w', 'Position', [50 50 1500 900], ...
                    'Name', sprintf('React vs Context (%d/%d)', f, nFigs));
                tl = tiledlayout(figHandles(f), nRowsPerFig, 6, ...
                    'TileSpacing', 'compact', 'Padding', 'compact');
            
                mIdx = (f-1)*nRowsPerFig + (1:nRowsPerFig);
                mIdx(mIdx > nMusc) = [];
            
                for r = 1:numel(mIdx)
                    for side = 1:2
                        if side == 1, vName = fastVars{mIdx(r)}; else, vName = slowVars{mIdx(r)}; end
                        c0 = (side-1)*3;
                        sIdx = find(strcmp(plotVars, vName), 1);
                        pVal = pAll(sIdx);
                        qVal = qAll(sIdx);
            
                        xAll = x1react.(vName);
                        yAll = x2context.(vName);
            
                        % Axis limits: one set per muscle, shared by OA and YA
                        if linkXY
                            lo = min([xAll; yAll; 0], [], 'omitnan');
                            hi = max([xAll; yAll; 0], [], 'omitnan');
                            pad = 0.05*(hi-lo);
                            xLims = [lo-pad, hi+pad];
                            yLims = xLims;
                        else
                            xLo = min([xAll; 0], [], 'omitnan');  xHi = max([xAll; 0], [], 'omitnan');
                            yLo = min([yAll; 0], [], 'omitnan');  yHi = max([yAll; 0], [], 'omitnan');
                            xPad = 0.05*(xHi-xLo);
                            yPad = 0.05*(yHi-yLo);
                            xLims = [xLo-xPad, xHi+xPad];
                            yLims = [yLo-yPad, yHi+yPad];
                        end
            
                        angles = cell(1,2);
                        shadesG = cell(1,2);
            
                        for g = 1:2
                            mask = grp == grpNames{g};
                            [pre, post] = emgAnalysis.aiUtils.getPrePost(xAll, yAll, sub, vis, mask);
            
                            shadesG{g} = emgAnalysis.aiUtils.makeShades(cols{g}, size(pre,1));
            
                            nexttile(tl, (r-1)*6 + c0 + g);
                            hold on;
                            xline(0, ':', 'Color', [.6 .6 .6]);
                            yline(0, ':', 'Color', [.6 .6 .6]);
            
                            % Connect pre -> post per participant, each in its own shade (NaN rows draw nothing)
                            for i = 1:size(pre,1)
                                plot([pre(i,1) post(i,1)], [pre(i,2) post(i,2)], '-', ...
                                    'Color', [shadesG{g}(i,:) 0.7], 'LineWidth', 0.75);
                            end
                            scatter(pre(:,1),  pre(:,2),  30, shadesG{g}, 'filled');
                            scatter(post(:,1), post(:,2), 30, shadesG{g}, 'LineWidth', 1);   % open markers
            
                            % Legend handles in neutral color (individual shades would be misleading in a legend)
                            hPre  = scatter(nan, nan, 30, 'k', 'filled');
                            hPost = scatter(nan, nan, 30, 'k', 'LineWidth', 1);
            
                            xlim(xLims); ylim(yLims); axis square; box off;
                            title(sprintf('%s - %s', vName, grpNames{g}), 'Interpreter', 'none');
                            if r == numel(mIdx), xlabel('x1react'); end
                            if g == 1 && side == 1, ylabel('x2context'); end
                            if r == 1 && g == 1 && side == 1
                                legend([hPre hPost], {'Pre','Post'}, 'Location', 'best', 'Box', 'off');
                            end
            
                            angles{g} = emgAnalysis.aiUtils.computeAngles(pre, post, signMult);
                        end
            
                        % Bar panel: group mean +/- SD, plus individual participants
                        nexttile(tl, (r-1)*6 + c0 + 3);
                        hold on;
                        yline(0, '-', 'Color', [.4 .4 .4]);
                        dMax = 0;  dMin = 0;   % running data extent (includes zero)
                        for g = 1:2
                            a  = angles{g};
                            mu = mean(a, 'omitnan');
                            sd = std(a, 'omitnan');   % sample SD (N-1); NaN if fewer than 2 valid values
            
                            bar(g, mu, 0.6, 'FaceColor', cols{g}, 'FaceAlpha', barFillAlpha, ...
                                'EdgeColor', cols{g}, 'LineWidth', 1);
                            errorbar(g, mu, sd, 'LineStyle', 'none', 'Color', cols{g}, ...
                                'LineWidth', 1.2, 'CapSize', 8);
            
                            jit = (rand(size(a)) - 0.5) * 0.3;
                            scatter(g + jit, a, 22, 'filled', 'MarkerFaceColor', cols{g}, ...
                                'MarkerFaceAlpha', barFillAlpha, 'MarkerEdgeColor', cols{g}, ...
                                'LineWidth', 0.75);
            
                            dMax = max([dMax; a(:); mu + sd], [], 'omitnan');
                            dMin = min([dMin; a(:); mu - sd], [], 'omitnan');
                        end
            
                        % Significance bracket above the data
                        span  = dMax - dMin;  if span == 0, span = 1; end
                        yLine = dMax + 0.08*span;
                        if isnan(pVal)
                            plot([1 2], [yLine yLine], '--', 'Color', [.4 .4 .4], 'LineWidth', 1);
                            text(1.5, yLine, 'n/a', 'HorizontalAlignment', 'center', ...
                                'VerticalAlignment', 'bottom', 'FontSize', 9, 'Color', [.4 .4 .4]);
                        elseif pVal < alphaLevel
                            if ~isnan(qVal) && qVal < alphaLevel, starCol = 'r'; else, starCol = 'k'; end
                            plot([1 2], [yLine yLine], '-', 'Color', 'k', 'LineWidth', 1.2);
                            text(1.5, yLine, '*', 'HorizontalAlignment', 'center', ...
                                'VerticalAlignment', 'middle', 'FontSize', 18, 'Color', starCol);
                        else
                            plot([1 2], [yLine yLine], '--', 'Color', 'k', 'LineWidth', 1);
                            text(1.5, yLine, 'n.s.', 'HorizontalAlignment', 'center', ...
                                'VerticalAlignment', 'bottom', 'FontSize', 9, 'Color', 'k');
                        end
                        ylim([dMin - 0.05*span, dMax + 0.25*span]);
            
                        xticks([1 2]); xticklabels({'OA','YA'}); xlim([0.4 2.6]);
                        box off;
                        title(sprintf('%s angle', vName), 'Interpreter', 'none');
                        if side == 1, ylabel('Pre-post angle (deg, signed)'); end
                    end
                end
                title(tl, {sprintf('Fast (cols 1-3) | Slow (cols 4-6) - Muscle Set %d/%d', f, nFigs), ...
                    '\color{black}* Wilcoxon rank-sum p < 0.05 (uncorrected)   \color{red}* \color{black}FDR-corrected (Benjamini-Hochberg) p < 0.05   n.s. = not significant'}, ...
                    'FontSize', 10);
            end
        end
        
        function ang = computeAngles(pre, post, signMult)
            % Signed angle from pre to post vector (from origin), range (-180, 180]; NaN if undefined.
            cr  = pre(:,1).*post(:,2) - pre(:,2).*post(:,1);
            dt  = sum(pre.*post, 2);
            ang = signMult * atan2d(cr, dt);
            ang(vecnorm(pre,2,2)==0 | vecnorm(post,2,2)==0) = NaN;
        end
        
        function q = bhFDR(p)
            % Benjamini-Hochberg FDR-adjusted p-values (q). NaN p-values are ignored (q = NaN).
            q = nan(size(p));
            valid = find(~isnan(p));
            m = numel(valid);
            if m == 0, return; end
            [ps, order] = sort(p(valid));
            qs = ps(:) .* m ./ (1:m)';
            qs = flipud(cummin(flipud(qs)));
            qs = min(qs, 1);
            q(valid(order)) = qs;
        end
        
        function [pre, post] = getPrePost(x, y, sub, vis, mask)
            % One row per subject in mask: [x y] at Pre and at Post (NaN if missing).
            subs = unique(sub(mask), 'stable');
            pre  = nan(numel(subs), 2);
            post = nan(numel(subs), 2);
            for i = 1:numel(subs)
                ip = find(mask & sub == subs(i) & vis == "Pre",  1);
                iq = find(mask & sub == subs(i) & vis == "Post", 1);
                if ~isempty(ip), pre(i,:)  = [x(ip), y(ip)]; end
                if ~isempty(iq), post(i,:) = [x(iq), y(iq)]; end
            end
        end
        
        function shades = makeShades(base, n)
            % n shades of 'base', from lighter to darker (n x 3).
            light = base + (1-base)*0.6;
            dark  = base*0.5;
            if n == 1, t = 0.5; else, t = linspace(0,1,n)'; end
            shades = light.*(1-t) + dark.*t;
        end

        % ===============New Function Section: plotMuscleAdaptationSummary (with helpers below) ========================
        function [figHandles, pvalsWithin, betweenPvals, testDone, pvalsFDRadjusted, betweenPvalsFDRadjusted] = ...
                plotMuscleAdaptationSummary(data, ylabels, condLabels, earlyNumStrides,...
                iniStrides2Ignore, lateNumStrides, lastStrides2Ignore, ...
                earlyBoxAvgStartIdx, earlyBoxAvgEndIdx, lateBoxAvgStride2Ignore, ...
                        lateBoxAvgWidth, muscleDpNames, opts)
        %PLOTMUSCLEADAPTATIONSUMMARY  Per-muscle summary of adaptation time courses and early-vs-late boxplots.
        %
        % For every muscle a figure is created with an nRow x 2 layout, where nRow is
        % the number of data elements (1 or 2). For data element r (row r):
        %   (row r, col 1) mean +/- SE time course: early Adaptation, a gap, then late
        %                  AdaptationEnd, overlaid for all 4 group x visit conditions.
        %                  Markers only (no connecting line). Pre (visit 1) SE bands are
        %                  drawn as a colored outline with no fill; Post (visit 2) SE
        %                  bands are drawn as a translucent colored fill with no outline.
        %                  A numeric reference tick (opts.ScaleTick strides, default 100)
        %                  is added alongside the early/late region labels so the stride
        %                  scale of the axis is always visible.
        %   (row r, col 2) early-vs-late boxplots per group x visit, with paired-test
        %                  brackets and individual (jittered) subject data points.
        % The four group x visit conditions are drawn in the fixed order given by
        % CONDLABELS, matching the rows of cellCol / cellFilled (group1visit1,
        % group1visit2, group2visit1, group2visit2).
        %
        % [OUTPUT]
        %   - figHandles: 1 x nMuscle array of figure handles, one per muscle.
        %   - pvalsWithin:  nData x nMuscle x 12 RAW paired-family p-values
        %        (per muscle: 4 early-vs-late + 8 within-group cross-visit; see
        %        plotEarlyLateBox for the exact ordering of the last dimension).
        %   - betweenPvals: nData x nMuscle x 4  RAW between-group (unpaired) p-values.
        %   - testDone: char, the paired test that was run.
        %   - pvalsFDRadjusted:  same size as pvalsWithin, holding the Benjamini-Hochberg
        %        FDR-CORRECTED (adjusted) p-values. Correction is per DATA ROW: for each
        %        row r the family is every non-NaN pvalsWithin(r,:,:) pooled over all
        %        muscles. NaN entries (tests not run) stay NaN.
        %   - betweenPvalsFDRadjusted: same size as betweenPvals, BH FDR-corrected per data row
        %        over every non-NaN betweenPvals(r,:,:). NaN entries stay NaN.
        %        A star is drawn red iff its adjusted p-value is < 0.05.
        %
        % [INPUT]
        %   - data: 1x1 or 1x2 cell array (e.g. {dataReact, dataContext}). Each element
        %        is a 1x4 struct array; element k is the k-th group x visit condition,
        %        in the order group1visit1, group1visit2, group2visit1, group2visit2.
        %        Each condition struct has muscle-named fields; each muscle field is a
        %        struct with fields Adaptation and AdaptationEnd, each of which is a
        %        struct with field trial1 holding an nSub x nStrides double matrix, i.e.
        %        data{i}(k).(muscle).Adaptation.trial1. If only one element is supplied
        %        the figure has a single row.
        %   - ylabels: cell array the SAME size as data. ylabels{i} is the y-axis label
        %        (char or string) applied to row i of every figure.
        %   - condLabels: REQUIRED 1x4 cell of char/string, condition names in the
        %        order above.
        %   - earlyNumStrides: positive integer. Number of early-Adaptation strides to
        %        plot, taken as Adaptation columns (iniStrides2Ignore+1):(iniStrides2Ignore+earlyNumStrides).
        %   - iniStrides2Ignore: nonnegative integer. Number of leading Adaptation strides to skip.
        %   - lateNumStrides: positive integer. Number of late AdaptationEnd strides to
        %        plot, taken as AdaptationEnd columns (end-lastStrides2Ignore-lateNumStrides+1):(end-lastStrides2Ignore).
        %   - lastStrides2Ignore: nonnegative integer. Number of trailing AdaptationEnd strides to skip.
        %   - earlyBoxAvgStartIdx: positive integer. First Adaptation column averaged for
        %        the "early" boxplot value (e.g. 6).
        %   - earlyBoxAvgEndIdx: positive integer. Last Adaptation column averaged for the
        %        "early" boxplot value (e.g. 10).
        %   - lateBoxAvgStride2Ignore: nonnegative integer. Trailing AdaptationEnd strides
        %        skipped for the "late" boxplot value; averaged window is
        %        (end-lateBoxAvgStride2Ignore-lateBoxAvgWidth+1):(end-lateBoxAvgStride2Ignore).
        %   - lateBoxAvgWidth: positive integer. Width of the "late" boxplot averaging window.
        %   - muscleDpNames: cell array of display (nice) names of the muscles; also
        %        determines plot order.
        %   - opts.GapWidth: OPTIONAL positive scalar x-gap between the early and late
        %        segments of the time-course plots. DEFAULT 15.
        %   - opts.PairedTest: OPTIONAL char. Non-parametric paired test to compare
        %        early vs late. Only 'signrank' (Wilcoxon signed-rank) is supported.
        %        DEFAULT 'signrank'.
        %   - opts.TimeCourseMarkerSize: OPTIONAL positive scalar mean-marker size for time course dots. DEFAULT 25.
        %   - opts.boxPltMarkerSize: OPTIONAL positive scalar mean-marker size for data in box plot. DEFAULT 800.
        %   - opts.FontName: OPTIONAL char font family. DEFAULT 'Arial'.
        %   - opts.FontSize: OPTIONAL positive scalar font size. DEFAULT 12.
        %   - opts.ScaleTick: OPTIONAL scalar. Stride value at which a numeric reference
        %        tick is added to the time-course x-axis for scale. DEFAULT 100.
        %   - opts.PointJitterWidth: OPTIONAL positive scalar. Horizontal jitter width of
        %        the individual data points overlaid on the boxplots. DEFAULT 0.3.
        %
        % Notes:
        %   - Requires the Statistics and Machine Learning Toolbox (signrank) and
        %     boxchart  (R2020b+). The arguments block requires R2019b+.
        %   - Means / SE are computed across subjects ignoring NaNs; SE = std/sqrt(n)
        %     with n = number of non-NaN subjects per stride.
        %   - Paired tests use only subjects with non-NaN values in BOTH early and late.
        %   - Significance brackets: thick solid line + '*' if p < 0.05, thin dashed
        %     line + 'n.s.' otherwise. The '*' is coloured red if the comparison
        %     survives Benjamini-Hochberg FDR (q < 0.05), applied per data row across all
        %     muscles of that row after every figure is built (see plotEarlyLateBox).
        %
        % Examples:
        %   fh = plotMuscleAdaptationSummary({dataReact, dataContext}, ...
        %           {'reactive EMG (a.u.)','contextual EMG (a.u.)'}, ...
        %           {'OA v1','OA v2','YA v1','YA v2'}, 5, 5, 5, 5, 6, 10, 5, 5, muscleDpNames);
        %
        % See also: SIGNRANK, BOXCHART, SCATTER, FILL, FIELDNAMES
        
        % $Author: Shuqi Liu $	$Date: 2026/08/10 00:00:00 $	$Revision: 0.4 $
        % Copyright: Sensorimotor Learning Laboratory 2026
        
            arguments
                data cell
                ylabels cell
                condLabels (1,4) cell
                earlyNumStrides (1,1) double {mustBeInteger, mustBePositive}
                iniStrides2Ignore (1,1) double {mustBeInteger, mustBeNonnegative}
                lateNumStrides (1,1) double {mustBeInteger, mustBePositive}
                lastStrides2Ignore (1,1) double {mustBeInteger, mustBeNonnegative}
                earlyBoxAvgStartIdx (1,1) double {mustBeInteger, mustBePositive}
                earlyBoxAvgEndIdx (1,1) double {mustBeInteger, mustBePositive}
                lateBoxAvgStride2Ignore (1,1) double {mustBeInteger, mustBeNonnegative}
                lateBoxAvgWidth (1,1) double {mustBeInteger, mustBePositive}
                muscleDpNames (1,:) cell
                opts.GapWidth (1,1) double {mustBePositive} = 15
                opts.PairedTest (1,:) char = 'signrank'
                opts.UnpairedTest (1,:) char = 'ranksum'
                opts.TimeCourseMarkerSize (1,1) double {mustBePositive} = 10
                opts.boxPltMarkerSize (1,1) double {mustBePositive} = 40
                opts.FontName (1,:) char = 'Arial'
                opts.FontSize (1,1) double {mustBePositive} = 12
                opts.ScaleTick (1,1) double = 100
                opts.PointJitterWidth (1,1) double {mustBePositive} = 0.3
            end
        
            % ---- validate the cell inputs ----
            nData = numel(data);
            if nData < 1 || nData > 2
                error('data must be a cell array with 1 or 2 elements.');
            end
            if numel(ylabels) ~= nData
                error('ylabels must be a cell the same size as data (expected %d, got %d).', ...
                    nData, numel(ylabels));
            end
            for i = 1:nData
                if ~isstruct(data{i}) || numel(data{i}) ~= 4
                    error('data{%d} must be a 1x4 struct array (one struct per group x visit).', i);
                end
            end
        
            % ---- color scheme (fixed 4 group x visit order) ----
            yaCol = [0      0.4470 0.7410];
            oaCol = [0.8500 0.3250 0.0980];
            cellCol    = [oaCol; oaCol; yaCol; yaCol];
            cellFilled = [true;  false; true;  false];  % Pre (visit 1) = filled marker, outline SE band
            nCond = 4;
        
            for r = 1:nData
                musclefidlNames{r} = fieldnames(data{r});
            end
            figHandles = gobjects(1, numel(muscleDpNames));

            % ---- preallocate p-value and star-handle stores (filled in the loop) ----
            % There are two correction FAMILIES, each pooled across ALL muscles and data
            % rows:
            %   within  (paired)  : nCond early-vs-late + 4 cross-visit per group = 12
            %   between (unpaired): 4 between-group comparisons
            % The star text handles are kept so their colour can be set AFTER the whole
            % family of p-values is known: BH-FDR is a family-wise procedure and cannot
            % be decided one muscle/row at a time (see the FDR block after the loop).
            nMuscle      = numel(muscleDpNames);
            nWithinComp  = 12;   % nCond(4) + 4*nGroup(2); condLabels is fixed 1x4
            nBetweenComp = 4;
            pvalsWithin  = nan(nData, nMuscle, nWithinComp);
            betweenPvals = nan(nData, nMuscle, nBetweenComp);
            hWithinAll   = gobjects(nData, nMuscle, nWithinComp);
            hBetweenAll  = gobjects(nData, nMuscle, nBetweenComp);

            for iM = 1:nMuscle
                fh = figure('Name', muscleDpNames{iM}, 'Color', 'w','units','normalized','outerposition',[0 0 1 1]);
                figHandles(iM) = fh;
        
                for r = 1:nData
                    % m is the field name in the struct, i.e. the formatted parameter name.
                    m = musclefidlNames{r}{contains(musclefidlNames{r}, muscleDpNames{iM})};
                    dd = data{r};                 % 1x4 struct array for this data element
        
                    axTC  = subplot(nData, 2, 2*(r-1)+1); hold(axTC, 'on');
                    set(axTC, 'FontName', opts.FontName, 'FontSize', opts.FontSize);
                    emgAnalysis.aiUtils.plotTimeCourse(axTC, dd, m, earlyNumStrides, iniStrides2Ignore, lateNumStrides, lastStrides2Ignore, cellCol, cellFilled, nCond, condLabels, opts);
                    ylabel(axTC, ylabels{r}, 'Interpreter', 'none');
                    if r == 1, title(axTC, 'time course', 'Interpreter', 'none'); end
        
                    axBox = subplot(nData, 2, 2*(r-1)+2); hold(axBox, 'on');
                    set(axBox, 'FontName', opts.FontName, 'FontSize', opts.FontSize);
                    [pvalsWithin(r, iM,:), betweenPvals(r, iM,:), hW, hB] = emgAnalysis.aiUtils.plotEarlyLateBox(axBox, dd, m, earlyBoxAvgStartIdx, earlyBoxAvgEndIdx, lateBoxAvgStride2Ignore, lateBoxAvgWidth, cellCol, cellFilled, nCond, condLabels, opts);
                    hWithinAll(r, iM, :)  = hW;   % star text handles, recoloured after FDR
                    hBetweenAll(r, iM, :) = hB;
                    ylabel(axBox, ylabels{r}, 'Interpreter', 'none');
                    if r == 1
                        title(axBox, { ...
                            'early vs late | *: p<0.05   |   \color{red}*\color{black}: survives BH-FDR (q<0.05)', ...
                            'BH-FDR (Benjamini-Hochberg) per data row, pooled over all muscles of that row;', ...
                            'within-group brackets (top) and between-group brackets (bottom) are separate families'}, ...
                            'Interpreter', 'tex');
                    end
                end
        
                sgtitle(fh, muscleDpNames{iM}, 'Interpreter', 'none', 'FontName', opts.FontName, 'FontSize', opts.FontSize);
            end

            % ================= BH-FDR CORRECTION (family-wise, second pass) =================
            % Benjamini-Hochberg FDR needs the WHOLE family of p-values at once, so it
            % cannot run inside plotEarlyLateBox (which sees one muscle/row at a time).
            % Every p-value was collected during the loop above; we correct here and then
            % walk back over the stored star handles, turning a star red iff its
            % comparison survives FDR.
            %
            % FAMILY DEFINITION: each DATA ROW (r) is corrected on its own. For every row
            % there are two independent families, each pooled over ALL muscles of that
            % row only:
            %   - within  family(r): all non-NaN entries of pvalsWithin(r,:,:)  (paired)
            %   - between family(r): all non-NaN entries of betweenPvals(r,:,:) (unpaired)
            % Data rows are NOT pooled together, so e.g. reactive and contextual EMG are
            % corrected separately. With 20 muscles this is a within family of
            % 20*nWithinComp and a between family of 20*nBetweenComp per row (nWithinComp
            % = 12 = nCond + 4*nGroup; nBetweenComp = 4). The per-row loop makes the
            % behaviour identical whether there is 1 data row or 2.
            % NaN entries are tests that were not run; they are excluded from the family
            % and left uncoloured (their bracket, if any, stays black).
            alphaFDR = 0.05;

            sigWithin       = false(size(pvalsWithin));
            sigBetween      = false(size(betweenPvals));
            pvalsFDRadjusted  = nan(size(pvalsWithin));    % BH-adjusted p-values, same shape
            betweenPvalsFDRadjusted = nan(size(betweenPvals));
            for r = 1:nData
                [sigWithin(r,:,:),  pvalsFDRadjusted(r,:,:)]  = emgAnalysis.aiUtils.fdrSigMask(pvalsWithin(r,:,:),  alphaFDR);
                [sigBetween(r,:,:), betweenPvalsFDRadjusted(r,:,:)] = emgAnalysis.aiUtils.fdrSigMask(betweenPvals(r,:,:), alphaFDR);
            end

            % ---- recolour stars: red = survives FDR, black = p<0.05 only or n.s. ----
            for iM = 1:nMuscle
                for r = 1:nData
                    for t = 1:nWithinComp
                        h = hWithinAll(r, iM, t);
                        if isgraphics(h)
                            if sigWithin(r, iM, t), set(h, 'Color', [1 0 0]);
                            else,                   set(h, 'Color', [0 0 0]); end
                        end
                    end
                    for t = 1:nBetweenComp
                        h = hBetweenAll(r, iM, t);
                        if isgraphics(h)
                            if sigBetween(r, iM, t), set(h, 'Color', [1 0 0]);
                            else,                    set(h, 'Color', [0 0 0]); end
                        end
                    end
                end
            end

            testDone = opts.PairedTest;
        end
        
        
        % helper for plotMuscleAdaptationSummary
        function plotTimeCourse(ax, dd, m, A, B, C, D, cellCol, cellFilled, nCond, condLabels, opts)
        % Mean +/- SE time course: early Adaptation segment, a gap, then late
        % AdaptationEnd segment, overlaid for all 4 group x visit conditions.
            xEarly = 1:A;
            xLate  = A + opts.GapWidth + (1:C);
        
            for k = 1:nCond
                [adapt, adaptEnd] = emgAnalysis.aiUtils.getEpochs(dd, k, m);
        
                % early Adaptation: columns (B+1):(B+A)
                early = emgAnalysis.aiUtils.safeCols(adapt, (B+1):(B+A), sprintf('%s Adaptation cond %d', m, k));
        
                % late AdaptationEnd: columns (end-D-C+1):(end-D)
                nEnd  = size(adaptEnd, 2);
                late  = emgAnalysis.aiUtils.safeCols(adaptEnd, (nEnd-D-C+1):(nEnd-D), sprintf('%s AdaptationEnd cond %d', m, k));
        
                % legend entry only from the early segment to avoid duplicates
                emgAnalysis.aiUtils.plotMeanSE(ax, xEarly, early, cellCol(k,:), cellFilled(k), condLabels{k}, true,  opts);
                emgAnalysis.aiUtils.plotMeanSE(ax, xLate,  late,  cellCol(k,:), cellFilled(k), '',            false, opts);
            end
        
            % region labels plus a numeric scale tick (opts.ScaleTick strides) so the
            % width of the x-axis is always readable. Each x-unit is one stride.
            tp = [mean(xEarly), mean(xLate), opts.ScaleTick];
            tl = {'early Adapt', 'late AdaptEnd', num2str(opts.ScaleTick)};
            [tp, ord] = sort(tp);
            tl = tl(ord);
            xticks(ax, tp);
            xticklabels(ax, tl);
            % keep the scale tick visible even if the plotted strides span less than it
            xlim(ax, [xEarly(1)-0.5, max(xLate(end), opts.ScaleTick)+0.5]);
            legend(ax, 'Location', 'best', 'Box', 'off', 'FontName', opts.FontName, 'FontSize', opts.FontSize);
            box(ax, 'off');
        end
        
        
        % helper for plotMuscleAdaptationSummary
        function plotMeanSE(ax, x, dataMat, col, filled, dispName, showLeg, opts)
        % Markers-only mean (no connecting line) with a standard-error band.
        %   filled == true  (Pre / visit 1): filled marker, SE band = colored outline, no fill
        %   filled == false (Post / visit 2): open marker, SE band = translucent fill, no outline
        % dataMat is nSub x numel(x).
            n  = sum(~isnan(dataMat), 1);
            mu = mean(dataMat, 1, 'omitnan');
            se = std(dataMat, 0, 1, 'omitnan') ./ sqrt(max(n, 1));
        
            valid = ~isnan(mu);
            xx = x(valid); mm = mu(valid); ss = se(valid);
        
            if numel(xx) >= 2
                if filled
                    % colored outline, no fill
                    fill(ax, [xx, fliplr(xx)], [mm+ss, fliplr(mm-ss)], col, ...
                        'FaceColor', 'none', 'EdgeColor', col, 'LineWidth', 1, ...
                        'HandleVisibility', 'off');
                else
                    % translucent fill, no outline
                    fill(ax, [xx, fliplr(xx)], [mm+ss, fliplr(mm-ss)], col, ...
                        'FaceAlpha', 0.2, 'EdgeColor', 'none', 'HandleVisibility', 'off');
                end
            elseif numel(xx) == 1
                errorbar(ax, xx, mm, ss, 'Color', col, 'LineStyle', 'none', 'HandleVisibility', 'off');
            end
        
            if filled
                mfc = col * 0.6; mec = col*0.8;
            else
                mfc = col*1.2; mfc(mfc>1) = 1; %make sure it's bounded to 1.
                mec = col;  
            end   % do darker for pre and lighter for post
            if showLeg, vis = 'on'; else, vis = 'off'; end
        
            %use . and don't do face color bc the o is hard to work with in
            %illustrator, will not be exactly like our final visual but ok
            %for now.
            plot(ax, x, mu, 'o', ...          % markers only, no line
                'MarkerFaceColor', mfc, 'MarkerEdgeColor', mec, ...
                'MarkerSize', opts.TimeCourseMarkerSize, 'LineWidth', 1.2, ...
                'DisplayName', dispName, 'HandleVisibility', vis);
        end

        % helper for plotMuscleAdaptationSummary
        function [pvalsWithin, betweenPvals, hWithin, hBetween] = plotEarlyLateBox(ax, dd, m, earlyStart, earlyEnd, F, G, cellCol, cellFilled, nCond, condLabels, opts)
        % Early-vs-late boxplots per group x visit (8 boxes), with individual jittered
        % subject data points and significance brackets. Nothing is drawn for a
        % comparison with p >= 0.05.
        %
        % Three sets of non-parametric tests are run. They form TWO correction families.
        %
        % FAMILY 1 (paired; brackets drawn ABOVE the boxes):
        %   (a) within each condition (visit): early vs late            -> nCond tests
        %   (b) within each group, across its two visits:               -> 4 tests / group
        %         1) early v1 vs early v2
        %         2) early v1 vs late  v2
        %         3) late  v1 vs late  v2
        %         4) late  v1 vs early v2
        %   These are paired-by-subject (signrank). Correction: Benjamini-Hochberg FDR
        %   at q = 0.05, pooled over every within-family p-value across all muscles of a
        %   single data row (data rows corrected separately; applied by the caller).
        %
        % FAMILY 2 (unpaired; brackets drawn BELOW the boxes):
        %   (c) between the two groups, at matching visit and window:   -> 4 tests
        %         1) group1 vs group2, early v1
        %         2) group1 vs group2, late  v1
        %         3) group1 vs group2, early v2
        %         4) group1 vs group2, late  v2
        %   These are unpaired two-sample (ranksum); the groups may have different n.
        %   Correction: Benjamini-Hochberg FDR at q = 0.05, pooled over every
        %   between-family p-value across all muscles of a single data row (data rows
        %   corrected separately; applied by caller).
        %
        % Star convention (both families): a thick solid bracket with a single '*' is
        % drawn when p < 0.05 (a thin dashed 'n.s.' bracket otherwise). The '*' is drawn
        % BLACK here and later recoloured RED by the caller if the comparison survives
        % that family's Benjamini-Hochberg FDR threshold (q < 0.05).
        %
        % Bracket layout: significant brackets are stacked on evenly spaced tiers, the
        % paired family above the data and the between-group family below. The tier gap
        % is derived from the actual rendered height of a "***" label so lines and stars
        % do not overlap even when many pairs are significant. The within-condition
        % early-vs-late brackets share one tier just above the data; the within-group
        % cross-visit brackets stack above that; each group is compacted independently
        % (only significant comparisons take a tier).
        %
        % Groups are the consecutive condition pairs (1,2) and (3,4), i.e. the documented
        % order group1visit1, group1visit2, group2visit1, group2visit2. So for group g,
        % condition 2g-1 is visit1 and condition 2g is visit2.
        %
        % ASSUMPTIONS:
        %   - Family 1 within-group cross-visit tests are PAIRED BY SUBJECT across visits
        %     (subject i in visit1 matched to subject i in visit2); this needs the two
        %     visit conditions of a group to hold the same subjects in the same row
        %     order. If the two vectors differ in length the test is skipped (warning).
        %   - Family 2 assumes exactly 2 groups (4 conditions). With another number of
        %     conditions the between-group tests are skipped (warning).
        %   - FDR families are built by the caller from the returned p-values, so no
        %     muscle count is assumed here; per data row the family is exactly the
        %     non-NaN p-values pooled across all muscles of that row.
        %
        % [OUTPUT]
        %   - pvalsWithin: 1 x (nCond + 4*nGroup + 4) row vector, nGroup = nCond/2. Ordering:
        %        1 .. nCond           : (a) early-vs-late within condition
        %           1..nCond (the conds are OAPre, OAPost, YAPre, YAPost)
        %           in graph (1,2), (3,4) for OA then YA
        %        nCond+1  .. nCond+4  : (b) group 1 [eV1-eV2, eV1-lV2, lV1-lV2, lV1-eV2]
        %           Here eV1 = early pre, eV2 = early post, lV1 = late visit 1 (pre), lV2 = late visit 2 (post)   
        %           in Graph, (1,3), (1,4), (2,4), (2,3) for OA
        %        nCond+5  .. nCond+8  : (b) group 2 [eV1-eV2, eV1-lV2, lV1-lV2, lV1-eV2]
        %           same as the above but nwo for group 2 (YA),
        %           in Graph, (1,3), (1,4), (2,4), (2,3) for YA
        %       for nCond = 4, this is 1x12 vector. NaN marks a test that was not run
        %        (too few valid values, or skipped due to a size/condition mismatch).
        %   - betweenPvals: 1 x 4 row vector with order: (c) between-group [early v1, late v1, early v2, late v2]
        %       for nCond = 4, this is 1x4 vector. NaN marks a test that was not run
        %        (too few valid values, or skipped due to a size/condition mismatch).
        %   - hWithin : 1 x (nCond + 4*nGroup) graphics handles to the paired-family star
        %        labels, aligned index-for-index with the within part of the p-value
        %        output. Invalid (placeholder) where no bracket was drawn.
        %   - hBetween: 1 x 4 graphics handles to the between-family star labels, aligned
        %        with betweenPvals. Invalid where no bracket was drawn. Both are returned
        %        so the caller can recolour stars after the family-wise FDR decision.
        
            allVals = [];
            tickPos = zeros(1, 2*nCond);
            tickLab = cell(1, 2*nCond);
            pvalsWithin = nan(1, nCond);          % (a) early-vs-late within each condition
        
            earlyVals = cell(1, nCond);           % stored per-condition subject means for (b) and (c)
            lateVals  = cell(1, nCond);
        
            for k = 1:nCond
                [adapt, adaptEnd] = emgAnalysis.aiUtils.getEpochs(dd, k, m);
        
                % early boxplot value: mean over Adaptation columns earlyStart:earlyEnd
                early    = emgAnalysis.aiUtils.safeCols(adapt, earlyStart:earlyEnd, sprintf('%s Adaptation cond %d', m, k));
                earlyVal = mean(early, 2, 'omitnan');   % nSub x 1
        
                % late boxplot value: mean over AdaptationEnd columns (end-F-G+1):(end-F)
                nEnd    = size(adaptEnd, 2);
                late    = emgAnalysis.aiUtils.safeCols(adaptEnd, (nEnd-F-G+1):(nEnd-F), sprintf('%s AdaptationEnd cond %d', m, k));
                lateVal = mean(late, 2, 'omitnan');     % nSub x 1
        
                earlyVals{k} = earlyVal;
                lateVals{k}  = lateVal;
        
                xE = 2*k - 1;
                xL = 2*k;
                af = 0.6 * double(cellFilled(k));       % filled -> 0.6, open -> 0 (transparent)
                fill = double(cellFilled(k));
        
                boxchart(ax, xE*ones(numel(earlyVal),1), earlyVal, ...
                    'BoxFaceColor', cellCol(k,:), 'BoxFaceAlpha', af, ...
                    'MarkerColor', cellCol(k,:), 'WhiskerLineColor', cellCol(k,:), 'BoxWidth', 0.7,...
                    'MarkerStyle','x');
                boxchart(ax, xL*ones(numel(lateVal),1), lateVal, ...
                    'BoxFaceColor', cellCol(k,:), 'BoxFaceAlpha', af, ...
                    'MarkerColor', cellCol(k,:), 'WhiskerLineColor', cellCol(k,:), 'BoxWidth', 0.7,...
                    'MarkerStyle','x');
        
                if fill
                    mfc = cellCol(k,:) * 0.6; mec = cellCol(k,:)*0.8;
                else
                    mfc = cellCol(k,:)*1.2; mfc(mfc>1) = 1; %make sure it's bounded to 1.
                    mec = cellCol(k,:);
                end
        
                % individual subject data points, horizontally jittered off box center
                scatter(ax, xE*ones(numel(earlyVal),1) +  opts.PointJitterWidth, earlyVal, opts.boxPltMarkerSize, ...
                    'MarkerFaceColor', mfc, 'MarkerEdgeColor', mec, ...
                    'HandleVisibility', 'off');
                scatter(ax, xL*ones(numel(lateVal),1) +  opts.PointJitterWidth, lateVal, opts.boxPltMarkerSize, ...
                    'MarkerFaceColor', mfc, 'MarkerEdgeColor', mec, ...
                    'HandleVisibility', 'off');
        
                tickPos(2*k-1) = xE;  tickPos(2*k) = xL;
                tickLab{2*k-1} = sprintf('%s E', condLabels{k});
                tickLab{2*k}   = sprintf('%s L', condLabels{k});
        
                allVals = [allVals; earlyVal; lateVal]; %#ok<AGROW>
        
                % (a) within-condition paired test: early vs late (same subjects)
                pvalsWithin(k) = emgAnalysis.aiUtils.runPairedTest(earlyVal, lateVal, opts.PairedTest);
            end
        
            % ---- data range ----
            v = allVals(~isnan(allVals));
            if isempty(v)
                yr = 1; dataMin = NaN; dataMax = NaN;
            else
                dataMin = min(v); dataMax = max(v);
                yr = dataMax - dataMin;
                if yr == 0, yr = 1; end
            end
        
            % ---- correction families ----
            % Star COLOURING is deferred to the caller. BH-FDR is a family-wise
            % procedure and needs every p-value in a family at once, which is only
            % available in plotMuscleAdaptationSummary once all muscles/rows are done.
            % Here we just run the tests, draw every bracket in provisional BLACK, and
            % return the star text handles so the caller can recolour survivors red.
            % No per-figure Sidak/Bonferroni threshold is computed anymore.
            nGroup       = nCond / 2;
            crossPvals   = nan(nGroup, 4);
            betweenPvals = nan(1, 4);
            hWithin      = gobjects(1, nCond + 4*nGroup);   % 1..nCond early-vs-late, then cross-visit
            hBetween     = gobjects(1, 4);
            maxLineY = NaN;   % highest bracket line (above)
            minLineY = NaN;   % lowest bracket line (below)
            gap      = NaN;
        
            if ~isempty(v)
                % ---- tier gap sized from the actual rendered height of "***" ----
                % Measured at the current (auto) y-limits; since we only ever expand the
                % limits afterwards, this measurement is an upper bound on the true text
                % height in data units, so the spacing stays safe (never too tight).
                htxt = text(ax, mean(xlim(ax)), dataMax, '***', ...
                    'FontName', opts.FontName, 'FontSize', opts.FontSize, 'Visible', 'off');
                drawnow;                          % populate Extent
                ext  = get(htxt, 'Extent');       % [x y w h] in data units
                delete(htxt);
                txtH = ext(4);
                if ~isfinite(txtH) || txtH <= 0
                    gap = 0.14 * yr;              % fallback if Extent unavailable
                else
                    gap = max(1.8 * txtH, 0.12 * yr);
                end
        
                % ===== FAMILY 1 (above) =====
                % (a) within-condition early-vs-late: one shared tier just above the data
                withinTierY = dataMax + gap;
                drewWithin  = false;
                for k = 1:nCond
                    p = pvalsWithin(k);
                    if isnan(p), continue; end
                    hWithin(k) = emgAnalysis.aiUtils.drawSigBracket(ax, 2*k-1, 2*k, withinTierY, gap, p, opts, +1);
                    drewWithin = true;
                end
                if drewWithin
                    maxLineY  = withinTierY;
                    crossBase = withinTierY + gap;
                else
                    crossBase = dataMax + gap;
                end
        
                % (b) within-group cross-visit: stacked above, compacted per group
                for g = 1:nGroup
                    c1 = 2*g - 1;   c2 = 2*g;
                    xE1 = 2*c1 - 1; xL1 = 2*c1;
                    xE2 = 2*c2 - 1; xL2 = 2*c2;
        
                    aData = {earlyVals{c1}, earlyVals{c1}, lateVals{c1},  lateVals{c1}};
                    bData = {earlyVals{c2}, lateVals{c2},  lateVals{c2},  earlyVals{c2}};
                    aX    = [xE1, xE1, xL1, xL1];
                    bX    = [xE2, xL2, xL2, xE2];
        
                    yCur = crossBase;
                    for j = 1:4
                        pj = emgAnalysis.aiUtils.runPairedTest(aData{j}, bData{j}, opts.PairedTest);
                        crossPvals(g, j) = pj;
                        if isnan(pj), continue; end
                        hWithin(nCond + (g-1)*4 + j) = emgAnalysis.aiUtils.drawSigBracket(ax, aX(j), bX(j), yCur, gap, pj, opts, +1);
                        if isnan(maxLineY), maxLineY = yCur; else, maxLineY = max(maxLineY, yCur); end
                        yCur = yCur + gap;
                    end
                end
        
                % ===== FAMILY 2 (below): between-group unpaired, stacked downward =====
                % group1 = conds (1,2); group2 = conds (3,4). Matching visit & window:
                %   early v1: cond1 vs cond3 early;  late v1: cond1 vs cond3 late
                %   early v2: cond2 vs cond4 early;  late v2: cond2 vs cond4 late
                if nCond == 4
                    bA  = {earlyVals{1}, lateVals{1}, earlyVals{2}, lateVals{2}};
                    bB  = {earlyVals{3}, lateVals{3}, earlyVals{4}, lateVals{4}};
                    bX1 = [1, 2, 3, 4];   % xE(1), xL(1), xE(2), xL(2)
                    bX2 = [5, 6, 7, 8];   % xE(3), xL(3), xE(4), xL(4)
        
                    yCur = dataMin - gap;
                    for j = 1:4
                        pj = emgAnalysis.aiUtils.runUnpairedTest(bA{j}, bB{j}, opts.UnpairedTest);
                        betweenPvals(j) = pj;
                        if isnan(pj), continue; end
                        hBetween(j) = emgAnalysis.aiUtils.drawSigBracket(ax, bX1(j), bX2(j), yCur, gap, pj, opts, -1);
                        if isnan(minLineY), minLineY = yCur; else, minLineY = min(minLineY, yCur); end
                        yCur = yCur - gap;
                    end
                else
                    warning('plotEarlyLateBox:betweenGroups', ...
                        'Between-group tests assume 2 groups (4 conditions); got %d - skipped.', nCond);
                end
            end
        
            % ---- assemble output ----
            %Order: top lines from bottom up; then bottom lines from top to
            % pvalsWithin: (1,2), (3,4) EarlyLate (OAPre, OAPost, YAPre,
            %then YAPost)
            %crossPvals: (1,3), (1,4), (2,4), (2,3), OAEarly pre vs post,
            %OA pre early vs post late, OApre late vs post late, OAPre late
            %vs post early; then repeat for group 2 (YA)
            %betweenPvals: pre early (OA vs YA), then for pre late, post
            %early, post late.
            pvalsWithin = [pvalsWithin, reshape(crossPvals.', 1, [])];            
        
            % ---- axes cosmetics ----
            xlim(ax, [0.5, 2*nCond+0.5]);
            xticks(ax, tickPos);
            xticklabels(ax, tickLab);
            xtickangle(ax, 30);
            yl = ylim(ax);
            newTop = yl(2); newBot = yl(1);
            if ~isnan(maxLineY), newTop = max(newTop, maxLineY + gap); end
            if ~isnan(minLineY), newBot = min(newBot, minLineY - gap); end
            ylim(ax, [newBot, newTop]);
            box(ax, 'off');
        end
        
        
        %-- helper for plotEarlyLateBox
        function p = runPairedTest(a, b, testName)
        % Non-parametric PAIRED test on subjects present (non-NaN) in BOTH a and b.
        % Pairs are matched by position. Returns NaN if the vectors differ in length
        % (with a warning) or if fewer than 2 complete pairs remain.
            p = NaN;
            a = a(:); b = b(:);
            if numel(a) ~= numel(b)
                warning('runPairedTest:sizeMismatch', ...
                    'Paired vectors differ in length (%d vs %d); test skipped.', numel(a), numel(b));
                return
            end
            mask = ~isnan(a) & ~isnan(b);
            if nnz(mask) < 2
                return
            end
            switch lower(testName)
                case 'signrank'
                    p = signrank(a(mask), b(mask));
                otherwise
                    error('Unsupported PairedTest "%s". Use ''signrank''.', testName);
            end
        end
        
        %-- helper for plotEarlyLateBox
        function p = runUnpairedTest(a, b, testName)
        % Non-parametric UNPAIRED two-sample test. NaNs are dropped independently from
        % each sample, so the two groups may have different n. Returns NaN if either
        % group has fewer than 2 valid values.
            p = NaN;
            a = a(~isnan(a));
            b = b(~isnan(b));
            if numel(a) < 2 || numel(b) < 2
                return
            end
            switch lower(testName)
                case 'ranksum'
                    p = ranksum(a, b);   % Wilcoxon rank-sum / Mann-Whitney U
                otherwise
                    error('Unsupported UnpairedTest "%s". Use ''ranksum''.', testName);
            end
        end
        
        %-- helper for plotEarlyLateBox
        function hTxt = drawSigBracket(ax, x1, x2, yLine, gap, p, opts, dir) %#ok<INUSD>
        % Horizontal bar from x1 to x2 at height yLine marking a compared pair, plus a
        % centred label. A bar is ALWAYS drawn:
        %   significant (p < 0.05)     : THICK solid  bar, label '*'
        %   not significant (p >= 0.05): THIN  dashed bar, label 'n.s.'
        % The label is drawn in provisional BLACK and its text handle is RETURNED so the
        % caller can turn it red after the family-wise BH-FDR decision is known (a star
        % that survives FDR is recoloured red; everything else stays black). Correction
        % is no longer decided here, so there is no pStar argument. gap and dir are kept
        % for call-site compatibility but do not affect placement.
            if p < 0.05
                lw        = 1.5;                 % thick bar for a significant difference
                lbl       = '*';
                linestyle = '-';
            else
                lw        = 0.5;                 % thin bar for a non-significant difference
                lbl       = 'n.s.';
                linestyle = '--';
            end
            plot(ax, [x1, x2], [yLine, yLine], linestyle, 'Color', 'k', ...
                'LineWidth', lw, 'HandleVisibility', 'off');
            hTxt = text(ax, mean([x1, x2]), yLine, lbl, 'Color', [0 0 0], ...
                'HorizontalAlignment', 'center', 'VerticalAlignment', 'middle', ...
                'FontName', opts.FontName, 'FontSize', opts.FontSize);
        end

        % helper for plotMuscleAdaptationSummary
        function [adapt, adaptEnd] = getEpochs(dd, k, m)
        % Pull the Adaptation and AdaptationEnd nSub x nStrides matrices for condition k
        % and muscle m from a 1x4 struct-array data element.
            if ~isfield(dd(k), m)
                error('Muscle "%s" not found in condition %d.', m, k);
            end
            adapt    = dd(k).(m).Adaptation.trial1;
            adaptEnd = dd(k).(m).AdaptationEnd.trial1;
        end
        
        % helper for plotMuscleAdaptationSummary
        function out = safeCols(mat, idx, tag)
        % Extract columns idx from mat, erroring clearly if the range is invalid.
            nc = size(mat, 2);
            if isempty(idx) || min(idx) < 1 || max(idx) > nc
                error('Requested columns [%d..%d] out of range (matrix has %d columns) for %s.', ...
                    min(idx), max(idx), nc, tag);
            end
            out = mat(:, idx);
        end

       % ============ New Function Section: plotMuscleTimeCourseSummary ============
        function figHandles = plotMuscleTimeCourseSummary(data, ylabels, condLabels, earlyNumStrides,...
                iniStrides2Ignore, lateNumStrides, lastStrides2Ignore, muscleDpNames, opts)
            %PLOTMUSCLETIMECOURSESUMMARY  Time-course-only figures, fast leg vs slow leg.
            %
            % muscleDpNames contains BOTH legs: names starting with 'f' are the fast leg
            % (e.g. 'fGLU') and names starting with 's' are the slow leg (e.g. 'sGLU').
            % Names are paired by the remainder after the first letter ('GLU'), so one
            % muscle = one fast name + one slow name. Muscle order = order of first
            % appearance in muscleDpNames.
            %
            % For each data element r (processed one at a time, in order), figures are
            % generated until every muscle is plotted. Each figure has
            % opts.MusclesPerFigure rows (default 5, one muscle per row) and 2 columns:
            %   column 1 = fast leg, column 2 = slow leg.
            %
            % FIGURE SIZE: every figure is fixed at opts.FigWidthInches x opts.FigHeightInches
            % (default 7.08 x 6.6929 in). Each of the 2 columns is a 3.5 in wide CELL
            % (opts.ColWidthInches) that INCLUDES the space for the y-label and tick labels,
            % so the plotted axes are narrower than 3.5 in (3.5 - AxLeftPad - AxRightPad).
            % Rows divide the remaining height equally, so a last figure with fewer than
            % 5 muscles keeps the same row size and leaves the bottom rows empty.
            %
            % [OUTPUT]
            %   - figHandles: nData x nFig array of figure handles, where
            %        nFig = ceil(nMuscle/opts.MusclesPerFigure), nMuscle = number of
            %        fast/slow pairs. figHandles(r, f) is the f-th figure of data element r.
            %
            % [INPUT]  Same as plotMuscleAdaptationSummary for data, ylabels, condLabels,
            %   earlyNumStrides, iniStrides2Ignore, lateNumStrides, lastStrides2Ignore,
            %   muscleDpNames. Each name must be matched by exactly one field of data{r}
            %   (field name CONTAINS the display name, case-sensitive). Additional options:
            %   - opts.MusclesPerFigure: positive integer. DEFAULT 5.
            %   - opts.FigWidthInches / opts.FigHeightInches: total figure size. DEFAULT 7.08 / 6.6929.
            %   - opts.ColWidthInches: width of each column cell in inches. DEFAULT 3.5.
            %   - opts.AxLeftPad / AxRightPad / AxBottomPad / AxTopPad: space (inches) inside
            %        each cell reserved for y-label+ticks, right edge, x tick labels, and
            %        title. DEFAULT 0.65 / 0.15 / 0.40 / 0.25.
            %   - opts.FigMarginTop / opts.FigMarginBottom: outer vertical margins in inches.
            %        DEFAULT 0.05 / 0.05.
            %   - opts.GapWidth, opts.TimeCourseMarkerSize, opts.FontName, opts.FontSize,
            %     opts.ScaleTick: as in plotMuscleAdaptationSummary (FontSize DEFAULT 9 here).
            %
            % Example:
            %   fh = plotMuscleTimeCourseSummary({dataReact, dataContext}, ...
            %           {'reactive EMG (a.u.)','contextual EMG (a.u.)'}, ...
            %           {'OA v1','OA v2','YA v1','YA v2'}, 5, 5, 5, 5, muscleDpNames);
        
            arguments
                data cell
                ylabels cell
                condLabels (1,4) cell
                earlyNumStrides (1,1) double {mustBeInteger, mustBePositive}
                iniStrides2Ignore (1,1) double {mustBeInteger, mustBeNonnegative}
                lateNumStrides (1,1) double {mustBeInteger, mustBePositive}
                lastStrides2Ignore (1,1) double {mustBeInteger, mustBeNonnegative}
                muscleDpNames (1,:) cell
                opts.MusclesPerFigure (1,1) double {mustBeInteger, mustBePositive} = 5
                opts.FigWidthInches (1,1) double {mustBePositive} = 7.08
                opts.FigHeightInches (1,1) double {mustBePositive} = 6.6929
                opts.ColWidthInches (1,1) double {mustBePositive} = 3.5
                opts.AxLeftPad (1,1) double {mustBeNonnegative} = 0.65
                opts.AxRightPad (1,1) double {mustBeNonnegative} = 0.15
                opts.AxBottomPad (1,1) double {mustBeNonnegative} = 0.40
                opts.AxTopPad (1,1) double {mustBeNonnegative} = 0.25
                opts.FigMarginTop (1,1) double {mustBeNonnegative} = 0.05
                opts.FigMarginBottom (1,1) double {mustBeNonnegative} = 0.05
                opts.GapWidth (1,1) double {mustBePositive} = 15
                opts.TimeCourseMarkerSize (1,1) double {mustBePositive} = 10
                opts.FontName (1,:) char = 'Arial'
                opts.FontSize (1,1) double {mustBePositive} = 9
                opts.ScaleTick (1,1) double = 100
            end
        
            % ---- validate the cell inputs ----
            nData = numel(data);
            if nData < 1 || nData > 2
                error('data must be a cell array with 1 or 2 elements.');
            end
            if numel(ylabels) ~= nData
                error('ylabels must be a cell the same size as data (expected %d, got %d).', ...
                    nData, numel(ylabels));
            end
            for i = 1:nData
                if ~isstruct(data{i}) || numel(data{i}) ~= 4
                    error('data{%d} must be a 1x4 struct array (one struct per group x visit).', i);
                end
            end
        
            % ---- pair fast ('f...') and slow ('s...') names by the text after the first letter ----
            nNames    = numel(muscleDpNames);
            firstChar = repmat(' ', 1, nNames);
            baseNames = cell(1, nNames);
            for i = 1:nNames
                nm = char(muscleDpNames{i});
                if numel(nm) < 2
                    error('muscleDpNames{%d} ("%s") is too short; expected e.g. fGLU or sGLU.', i, nm);
                end
                firstChar(i) = lower(nm(1));
                baseNames{i} = nm(2:end);
            end
            if any(~ismember(firstChar, 'fs'))
                bad = muscleDpNames(~ismember(firstChar, 'fs'));
                error('muscleDpNames must all start with f (fast) or s (slow). Offending: %s', strjoin(bad, ', '));
            end
            muscleBases = unique(baseNames, 'stable');
            nMuscle     = numel(muscleBases);
            legNames    = cell(nMuscle, 2);   % col 1 = fast display name, col 2 = slow display name
            for i = 1:nMuscle
                fi = find(strcmp(baseNames, muscleBases{i}) & firstChar == 'f');
                si = find(strcmp(baseNames, muscleBases{i}) & firstChar == 's');
                if numel(fi) ~= 1 || numel(si) ~= 1
                    error(['Muscle "%s" needs exactly one fast (f) and one slow (s) entry in ' ...
                           'muscleDpNames; found %d fast, %d slow.'], muscleBases{i}, numel(fi), numel(si));
                end
                legNames{i,1} = muscleDpNames{fi};
                legNames{i,2} = muscleDpNames{si};
            end
        
            % ---- colors (same fixed 4 group x visit order as the summary function) ----
            yaCol = [0      0.4470 0.7410];
            oaCol = [0.8500 0.3250 0.0980];
            cellCol    = [oaCol; oaCol; yaCol; yaCol];
            cellFilled = [true;  false; true;  false];
            nCond = 4;
        
            % opts struct handed to plotTimeCourse (it reads these fields)
            tcOpts = struct('GapWidth', opts.GapWidth, ...
                            'TimeCourseMarkerSize', opts.TimeCourseMarkerSize, ...
                            'FontName', opts.FontName, 'FontSize', opts.FontSize, ...
                            'ScaleTick', opts.ScaleTick);
        
            nRowFig = opts.MusclesPerFigure;
            nFig    = ceil(nMuscle / nRowFig);
            figHandles = gobjects(nData, nFig);
        
            % ---- fixed layout in inches ----
            figW  = opts.FigWidthInches;
            figH  = opts.FigHeightInches;
            cellW = opts.ColWidthInches;
            if 2*cellW > figW
                error('Two columns of %.3f in do not fit in a %.3f in wide figure.', cellW, figW);
            end
            x0    = (figW - 2*cellW) / 2;                                   % centre the 2 column cells
            axW   = cellW - opts.AxLeftPad - opts.AxRightPad;
            rowCellH = (figH - opts.FigMarginTop - opts.FigMarginBottom) / nRowFig;
            axH   = rowCellH - opts.AxBottomPad - opts.AxTopPad;
            if axW <= 0 || axH <= 0
                error('Padding leaves no room for axes (axes would be %.3f x %.3f in).', axW, axH);
            end
            legTitles = {'fast leg', 'slow leg'};
        
            for r = 1:nData                       % one data type at a time
                fnames = fieldnames(data{r});
                dd = data{r};
        
                for f = 1:nFig                    % keep generating until all muscles are plotted
                    fh = figure('Color', 'w', 'Units', 'inches', ...
                        'Position', [0.5 0.5 figW figH], 'Resize', 'off', ...
                        'Name', sprintf('data %d, figure %d/%d', r, f, nFig));
                    set(fh, 'PaperUnits', 'inches', 'PaperSize', [figW figH], ...
                        'PaperPosition', [0 0 figW figH]);
                    figHandles(r, f) = fh;
        
                    muscleIdx = (f-1)*nRowFig + (1:nRowFig);
                    muscleIdx = muscleIdx(muscleIdx <= nMuscle);
        
                    for row = 1:numel(muscleIdx)
                        iM = muscleIdx(row);
                        cellBottom = figH - opts.FigMarginTop - row*rowCellH;
                        yBottom    = cellBottom + opts.AxBottomPad;
        
                        for c = 1:2               % 1 = fast, 2 = slow
                            m = emgAnalysis.aiUtils.findMuscleField(fnames, legNames{iM,c});
                            xLeft = x0 + (c-1)*cellW + opts.AxLeftPad;
        
                            ax = axes('Parent', fh, 'Units', 'inches', ...
                                'Position', [xLeft yBottom axW axH]);
                            hold(ax, 'on');
                            set(ax, 'FontName', opts.FontName, 'FontSize', opts.FontSize);
        
                            emgAnalysis.aiUtils.plotTimeCourse(ax, dd, m, earlyNumStrides, ...
                                iniStrides2Ignore, lateNumStrides, lastStrides2Ignore, ...
                                cellCol, cellFilled, nCond, condLabels, tcOpts);
        
                            ylabel(ax, ylabels{r}, 'Interpreter', 'none', ...
                                'FontName', opts.FontName, 'FontSize', opts.FontSize);
                            title(ax, sprintf('%s | %s', muscleBases{iM}, legTitles{c}), ...
                                'Interpreter', 'none', 'FontWeight', 'normal', ...
                                'FontName', opts.FontName, 'FontSize', opts.FontSize);
        
                            % one legend per figure (top-left axes only) to save space
                            if ~(row == 1 && c == 1)
                                legend(ax, 'off');
                            end
                        end
                    end
                end
            end
        end
        
        % helper for plotMuscleTimeCourseSummary
        function m = findMuscleField(fnames, dpName)
        % Select the single data field whose name contains the display name
        % (case-sensitive, same matching rule as plotMuscleAdaptationSummary).
        % Errors if 0 or >1 fields match.
            idx = find(contains(fnames, dpName));
            if numel(idx) ~= 1
                error('findMuscleField:noUniqueMatch', ...
                    'Expected exactly 1 field containing "%s", found %d.', dpName, numel(idx));
            end
            m = fnames{idx};
        end

        % ===============New Function Group: Write a table to CSV with numeric columns formatted========================
        function [Tout] = writeTable2dpCSV(T, outFile, pvalCols)
            %WRITETABLE2DPCSV Write a table to CSV with numeric columns formatted via
            %fmtGeneral (2 dp when the value rounds to a nonzero 2-dp figure, otherwise
            %extended to the first nonzero decimal, e.g. 0.00049 -> "0.0005"). p-value
            %columns use fmtPValue: 2 dp for p >= 0.01, 3 dp for 0.001 <= p < 0.01, and
            %"< .001" for p < 0.001 (APA no-leading-zero style). If pvalCols is not
            %passed, the function prints the column list and prompts for the p-value
            %columns. Column 1 (muscle names) and other non-numeric columns pass through
            %unchanged. Returns the formatted (string-valued) table written.
            %
            % [OUTPUT]
            %   - Tout: table written to disk. Same size/variable names as T; numeric
            %        columns replaced by formatted string columns, others unchanged.
            % [INPUT]
            %   - T: table. Column 1 assumed to be muscle names; columns 2..end may be
            %        numeric or text.
            %   - outFile:  Output CSV path.
            %   - pvalCols: OPTIONAL. Vector of column INDICES (into T) to treat as
            %        p-values (fmtPValue rule). If OMITTED, the function lists the columns
            %        and PROMPTS for these indices (press Enter for none). Pass the
            %        argument (including []) to skip the prompt. Non-p numeric columns use
            %        fmtGeneral.
            %
            % Examples:
            %   writeTable2dpCSV(T);
            %   writeTable2dpCSV(T, 'stats_2dp.csv', [4 7 10]);   % cols 4,7,10 are p-values
            %
            % See also: WRITETABLE, SPRINTF
            
            % $Author: Shuqi Liu $	$Date: 2026/07/20 $	$Revision: 0.2 $
            % Copyright: Sensorimotor Learning Laboratory 2026
            
            if nargin < 3,  pvalCols = [];  askP = true;
            else,           askP = false;   end

            nCols    = width(T);
            varNames = T.Properties.VariableNames;

            % --- ask the user which columns are p-values (only if not supplied) ---
            if askP
                fprintf('\nColumns in T (indices):\n');
                for c = 1:nCols
                    fprintf('  %2d: %s\n', c, varNames{c});
                end
                resp = input(['Enter the p-value column indices as a numeric vector ' ...
                              '(e.g. [4 7 10]); press Enter for none: ']);
                if isempty(resp)
                    pvalCols = [];
                else
                    assert(isnumeric(resp), ...
                        'p-value columns must be entered as a numeric vector, e.g. [4 7 10].');
                    pvalCols = resp(:).';
                end
            end
        
            if ~isempty(pvalCols)
                assert(all(ismember(pvalCols, 1:width(T))), ...
                    'pvalCols contains indices outside 1..%d.', width(T));
            end
        
            Tout = T;
            for c = 1:width(T)
                col = T{:, c};
                if ~isnumeric(col)
                    continue;                       % muscle names / text pass through
                end
                col = double(col(:));
                isP = ismember(c, pvalCols);
                s = strings(numel(col), 1);
                for r = 1:numel(col)
                    if isP
                        s(r) = emgAnalysis.aiUtils.fmtPValue(col(r));
                    else
                        s(r) = emgAnalysis.aiUtils.fmtGeneral(col(r));
                    end
                end
                Tout.(T.Properties.VariableNames{c}) = s;
            end
        
            writetable(Tout, outFile);
        end
            
            
        function s = fmtGeneral(v)
            %FMTGENERAL Format a scalar. Rule 1: if the value rounded to 2 dp is not
            %0.00, print 2 dp. Rule 2: if it rounds to 0.00, extend the precision to the
            %first decimal place whose rounded value is nonzero (e.g. 0.00049 ->
            %"0.0005"). Exact 0 -> "0.00"; NaN -> "NaN". Leading zero is kept.
            % [OUTPUT]
            %   - s: string scalar.
            % [INPUT]
            %   - v: scalar double.
            % See also: emgAnalysis.aiUtils.fmtPValue

            if isnan(v),  s = "NaN";  return; end
            if v == 0,    s = "0.00"; return; end
            if round(v,2) ~= 0                          % rule 1: 2 dp when it shows
                s = string(sprintf('%.2f', v));
                return;
            end
            d = 3;                                      % rule 2: rounds to 0.00
            while round(v,d) == 0 && d < 15             % cap guards pathological tinies
                d = d + 1;
            end
            s = string(sprintf('%.*f', d, v));          % %.*f: precision from d
        end
            
            
        function s = fmtPValue(v)
            %FMTPVALUE Format a p-value.
            %Rule 1: p >= 0.01           -> 2 dp   (e.g. .03)
            %Rule 2: 0.001 <= p < 0.01   -> 3 dp   (e.g. .006)
            %Rule 3: p < 0.001           -> "< .001"
            %NaN -> "NaN". If STRIP_LEADING_ZERO is true (default), the leading 0 is
            %dropped for APA style (0.03 -> .03); set it false for "0.03"/"< 0.001".
            % [OUTPUT]
            %   - s: string scalar.
            % [INPUT]
            %   - v: scalar double p-value.
            % See also: emgAnalysis.aiUtils.fmtGeneral

            STRIP_LEADING_ZERO = true;                  % APA style: p without leading 0

            if isnan(v), s = "NaN"; return; end

            if v < 0.001                                % rule 3
                if STRIP_LEADING_ZERO, s = "< .001"; else, s = "< 0.001"; end
                return;
            elseif v < 0.01                             % rule 2: 3 dp for [0.001, 0.01)
                str = sprintf('%.3f', v);
            else                                        % rule 1: 2 dp for p >= 0.01
                str = sprintf('%.2f', v);
            end

            if STRIP_LEADING_ZERO && startsWith(str, '0.')
                str = extractAfter(str, '0');           % '0.006' -> '.006'
            end
            s = string(str);
        end
            
       function s = fmtScientific(v)
            %FMTSCIENTIFIC Format a nonzero finite scalar as 'm.mm * 10^e' (mantissa to
            %2 dp). Handles the mantissa-carry case (rounded |mantissa| == 10 -> bump e).
            % [OUTPUT]
            %   - s: string scalar, e.g. -0.003 -> "-3.00 * 10^-3".
            % [INPUT]
            %   - v: scalar double, assumed nonzero and finite.
            % See also: LOG10
        
            e = floor(log10(abs(v)));
            m = round(v / 10^e, 2);
            if abs(m) >= 10                             % e.g. 9.999e-3 -> 10.00
                m = round(m / 10, 2);
                e = e + 1;
            end
            s = string(sprintf('%.2f * 10^%d', m, e));
        end 

        function s = fmtGeneralWord(v)
            %FMTGENERALWORD General-column formatter for the Word writer. Identical to
            %fmtGeneral (2 dp, or extended precision to the first nonzero decimal when
            %the value rounds to 0.00); kept as a named alias so writeTableForWord's
            %formatting intent is explicit at its call sites.
            % [OUTPUT]
            %   - s: string scalar.
            % [INPUT]
            %   - v: scalar double.
            % See also: emgAnalysis.aiUtils.fmtGeneral, emgAnalysis.aiUtils.fmtPValueWord

            s = emgAnalysis.aiUtils.fmtGeneral(v);
        end


        function s = fmtPValueWord(v)
            %FMTPVALUEWORD Format a p-value for the Word writer (writeTableForWord).
            %Rule 1: p > 0.01            -> 2 dp   (e.g. .03)
            %Rule 2: 0.001 <= p <= 0.01  -> 3 dp   (e.g. .006)
            %Rule 3: p < 0.001           -> "< .001"
            %NaN -> "NaN". If STRIP_LEADING_ZERO is true (default), the leading 0 is
            %dropped for APA style (0.03 -> .03); set it false for "0.03"/"< 0.001".
            % [OUTPUT]
            %   - s: string scalar.
            % [INPUT]
            %   - v: scalar double p-value.
            % See also: emgAnalysis.aiUtils.fmtGeneralWord

            STRIP_LEADING_ZERO = true;                  % APA style: p without leading 0

            if isnan(v), s = "NaN"; return; end

            if v < 0.001                                % rule 3
                if STRIP_LEADING_ZERO, s = "< .001"; else, s = "< 0.001"; end
                return;
            elseif v <= 0.01                            % rule 2: 3 dp
                str = sprintf('%.3f', v);
            else                                        % rule 1: 2 dp
                str = sprintf('%.2f', v);
            end

            if STRIP_LEADING_ZERO && startsWith(str, '0.')
                str = extractAfter(str, '0');           % '0.006' -> '.006'
            end
            s = string(str);
        end

        function [out] = writeTableForWord(T, outFile, groupSpans, triplets, toClipboard, pvalCols)
            %WRITETABLEFORWORD Write a table to a Word-friendly two-header-row layout,
            %collapsing each group's effect-size/CI triplet into one 'eff [low, high]'
            %column. Non-p-value numerics use fmtGeneralWord: 2 dp when the value
            %rounds to a nonzero 2-dp figure, otherwise as many decimals as needed to
            %reach the first nonzero digit (e.g. 0.00049 -> "0.0005"). p-value columns
            %use fmtPValueWord: 2 dp for p > 0.01, 3 dp for 0.001 <= p <= 0.01, and
            %"< .001" for p < 0.001 (APA no-leading-zero style). If pvalCols is not
            %passed, the function prints the column list and prompts for the p-value
            %columns. Row 1 = group subtitles positioned at each collapsed span's
            %start, row 2 = column names, rows 3+ = data. Column 1 is a row-label
            %column kept as-is. Writes an .xlsx and optionally copies a tab-delimited
            %string to the clipboard.
            %
            % [OUTPUT]
            %   - out: cell array, (nDataRows+2) x nNewCols. All entries are formatted
            %        strings: numerics via fmtGeneralWord (2 dp, or extended precision
            %        to the first nonzero digit), the collapsed column as
            %        '<eff> [<low>, <high>]', p-value columns via fmtPValueWord,
            %        headers/labels as text. Row 1 holds a span label only at each span's
            %        first (collapsed) column, blank elsewhere.
            % [INPUT]
            %   - T: table. Column 1 is the row-label column (its row-1 header is left
            %        blank; its name appears on row 2). Columns 2..end are partitioned
            %        into the spans described by groupSpans.
            %   - outFile: path to write the .xlsx.
            %   - groupSpans: OPTIONAL, DEFAULT {'Interaction',2,6;'Visit',7,11;
            %        'Group',12,16}. K x 3 cell {label, firstCol, lastCol} giving each
            %        span's label and its ORIGINAL column range in T.
            %   - triplets: OPTIONAL, DEFAULT first 3 columns of each span. K x 3 double;
            %        row k = [effCol loCol hiCol] as ORIGINAL indices, all within span k.
            %        These three collapse into one column at effCol's position; loCol and
            %        hiCol are removed. Any other span columns pass through.
            %   - toClipboard: OPTIONAL, DEFAULT true. Copy tab-delimited string to
            %        clipboard for direct paste into Word.
            %   - pvalCols: OPTIONAL. Vector of ORIGINAL column indices in T to treat as
            %        p-values (fmtPValueWord rule). If OMITTED, the function lists the
            %        columns and PROMPTS for these indices (press Enter for none). Pass
            %        the argument (including []) to skip the prompt. These should be
            %        passthrough columns, NOT triplet members; overlap is warned.
            %
            % Examples:
            %   writeTableForWord(T, 'stats.xlsx');
            %   writeTableForWord(T, 'stats.xlsx', ...
            %       {'Interaction',2,5;'Visit',6,9;'Group',10,13}, ...
            %       [2 3 4; 6 7 8; 10 11 12], true, [5 9 13]);   % col 5,9,13 are p-values
            %
            % See also: WRITECELL, TABLE2CELL, CLIPBOARD
            
            % $Author: Shuqi Liu $	$Date: 2026/07/20 $	$Revision: 0.4 $
            % Copyright: Sensorimotor Learning Laboratory 2026

            if nargin < 3 || isempty(groupSpans)
                groupSpans = {'Interaction',2,6; 'Visit',7,11; 'Group',12,16};
            end
            K = size(groupSpans,1);
            if nargin < 4 || isempty(triplets)
                triplets = zeros(K,3);
                for i = 1:K
                    f = groupSpans{i,2};
                    triplets(i,:) = [f, f+1, f+2];   % first three cols of each span
                end
            end
            if nargin < 5 || isempty(toClipboard), toClipboard = true; end
            if nargin < 6,                         pvalCols    = [];   askP = true;
            else,                                  askP = false;       end
        
            nCols    = width(T);
            varNames = T.Properties.VariableNames;
        
            % --- ask the user which columns are p-values (only if not supplied) ---
            if askP
                fprintf('\nColumns in T (original indices):\n');
                for c = 1:nCols
                    fprintf('  %2d: %s\n', c, varNames{c});
                end
                resp = input(['Enter the p-value column indices as a numeric vector ' ...
                              '(e.g. [5 9 13]); press Enter for none: ']);
                if isempty(resp)
                    pvalCols = [];
                else
                    assert(isnumeric(resp), ...
                        'p-value columns must be entered as a numeric vector, e.g. [5 9 13].');
                    pvalCols = resp(:).';
                end
            end
        
            % --- validate spans / triplets ---
            % assert(size(triplets,1) == K && size(triplets,2) == 3, ...
            %     'triplets must be %d x 3 (one [eff lo hi] row per span).', K);
            % for i = 1:K
            %     f = groupSpans{i,2}; l = groupSpans{i,3};
            %     assert(f >= 2 && l <= nCols && f <= l, ...
            %         'Span %d range [%d %d] invalid for a %d-column table (col 1 is the label).', ...
            %         i, f, l, nCols);
            %     assert(all(triplets(i,:) >= f & triplets(i,:) <= l), ...
            %         'Span %d triplet [%d %d %d] must lie within its range [%d %d].', ...
            %         i, triplets(i,1), triplets(i,2), triplets(i,3), f, l);
            %     assert(numel(unique(triplets(i,:))) == 3, ...
            %         'Span %d triplet columns must be distinct.', i);
            % end
        
            % p-value columns should be passthrough, not folded-away triplet members
            if ~isempty(pvalCols)
                assert(all(ismember(pvalCols, 1:nCols)), ...
                    'pvalCols contains indices outside 1..%d.', nCols);
                if any(ismember(pvalCols, triplets(:)))
                    warning(['pvalCols overlaps triplet (eff/lo/hi) columns; those ' ...
                             'are collapsed into the effect string and will NOT get ' ...
                             'p-value formatting.']);
                end
            end
        
            % --- build the new column layout, span by span ---
            newHeaderNames = varNames(1);                              % row-2 label name
            newData        = { emgAnalysis.aiUtils.fmtCol(T{:,1}) };   % label column data
            spanStartNew   = zeros(K,1);                               % first NEW col / span
            spanEndNew     = zeros(K,1);                               % last  NEW col / span
            curCol         = 1;                                        % running NEW col idx
        
            for i = 1:K
                f = groupSpans{i,2}; l = groupSpans{i,3};
                eff = triplets(i,1); lo = triplets(i,2); hi = triplets(i,3);
        
                spanStartNew(i) = curCol + 1;
        
                for c = f:l
                    if c == lo || c == hi
                        continue;                  % dropped (folded into eff)
                    elseif c == eff
                        newHeaderNames{end+1} = varNames{eff};              %#ok<AGROW>
                        newData{end+1} = emgAnalysis.aiUtils.combineTriplet( ...
                            T{:,eff}, T{:,lo}, T{:,hi});                    %#ok<AGROW>
                        curCol = curCol + 1;
                    else
                        newHeaderNames{end+1} = varNames{c};                %#ok<AGROW>
                        if ismember(c, pvalCols)
                            newData{end+1} = emgAnalysis.aiUtils.fmtColAsPValue(T{:,c});        %#ok<AGROW>
                        else
                            newData{end+1} = emgAnalysis.aiUtils.fmtCol(T{:,c}); %#ok<AGROW>
                        end
                        curCol = curCol + 1;
                    end
                end
        
                spanEndNew(i) = curCol;
            end
        
            nNew = curCol;
        
            % --- row 1: span subtitles at each collapsed span start ---
            topHeader = repmat({''}, 1, nNew);
            for i = 1:K
                topHeader{spanStartNew(i)} = groupSpans{i,1};
            end
        
            % --- assemble the full cell array ---
            dataCell = [newData{:}];               % (nDataRows) x nNew string matrix
            out = [ topHeader; newHeaderNames; cellstr(dataCell) ];
        
            writecell(out, outFile);
        
            if toClipboard
                dq    = '"';
                tabCh = sprintf('\t');
                lines = strings(size(out,1),1);
                for r = 1:size(out,1)
                    cells = string(out(r,:));
                    for k = 1:numel(cells)
                        % A cell holding a line break (e.g. the 'value\n[lo, hi]'
                        % triplet) must be quoted, else Excel/Word treat the embedded
                        % newline as a new row on paste. Escape internal quotes by
                        % doubling, per TSV/CSV convention.
                        if contains(cells(k), newline) || ...
                           contains(cells(k), tabCh)   || ...
                           contains(cells(k), dq)
                            cells(k) = string([dq, ...
                                char(replace(cells(k), dq, [dq dq])), dq]);
                        end
                    end
                    lines(r) = strjoin(cells, tabCh);
                end
                clipboard('copy', char(strjoin(lines, newline)));
            end
        end


        function s = fmtColAsPValue(col)
            %FMTCOLASPVALUE Format a table column of p-values as strings (fmtPValueWord
            %each: 2 dp for p>0.01, 3 dp for 0.001<=p<=0.01, "< .001" for p<0.001).
            % [OUTPUT]
            %   - s: string column vector, height(col) x 1.
            % [INPUT]
            %   - col: numeric table column of p-values (non-numeric passed through as
            %        string, since a non-numeric p-column would be a data error upstream).
            % See also: emgAnalysis.aiUtils.fmtPValueWord
        
            if isnumeric(col)
                col = double(col(:));
                s = strings(numel(col),1);
                for r = 1:numel(col)
                    s(r) = emgAnalysis.aiUtils.fmtPValueWord(col(r));
                end
            else
                s = string(col(:));
            end
        end
        
        function s = combineTriplet(eff, lo, hi)
            %COMBINETRIPLET Format effect/CI columns into two-line 'eff\n[low, high]'
            %strings (a newline between the effect and its CI, so each cell shows the
            %value on one line and '[low, high]' on the next in Excel). Each of the three
            %values is formatted via fmtGeneralWord (2 dp, or extended precision to the
            %first nonzero digit when it would round to 0.00), so a tiny nonzero
            %effect/bound is not shown as a flat 0.00. NOTE: enable "Wrap Text" on these
            %cells in Excel to see the second line.
            % [OUTPUT]
            %   - s: string column vector, one 'e\n[l, h]' per row.
            % [INPUT]
            %   - eff, lo, hi: numeric column vectors of equal height.
            % See also: emgAnalysis.aiUtils.fmtGeneralWord, SPRINTF
        
            eff = double(eff(:)); lo = double(lo(:)); hi = double(hi(:));
            n = numel(eff);
            s = strings(n,1);
            for r = 1:n
                s(r) = sprintf('%s\n[%s, %s]\t', ...
                    emgAnalysis.aiUtils.fmtGeneralWord(eff(r)), ...
                    emgAnalysis.aiUtils.fmtGeneralWord(lo(r)),  ...
                    emgAnalysis.aiUtils.fmtGeneralWord(hi(r)));
            end
        end
        
        function s = fmtCol(col)
            %FMTCOL Format a table column as strings: numerics via fmtGeneralWord (2 dp,
            %or extended precision to the first nonzero digit when it would round to
            %0.00), text kept as-is.
            % [OUTPUT]
            %   - s: string column vector, height(col) x 1.
            % [INPUT]
            %   - col: a table column (numeric, string, char, or categorical).
            % See also: emgAnalysis.aiUtils.fmtGeneralWord, STRING
        
            if isnumeric(col)
                col = double(col(:));
                s = strings(numel(col),1);
                for r = 1:numel(col)
                    s(r) = emgAnalysis.aiUtils.fmtGeneralWord(col(r));
                end
            else
                s = string(col(:));   % string / categorical / cellstr -> string
            end
        end
                
        function [out, bannerRows] = stackTablesForWord(Tint, Tvis, Tgrp, outFile, toClipboard)
            %STACKTABLESFORWORD Stack three same-structure tables into one Word-friendly
            %layout with a single column-header row and section banner rows between them.
            %Layout: row 1 = column headers; row 2 = 'Interaction' banner; Tint data;
            %'Visit' banner; Tvis data; 'Group' banner; Tgrp data. Writes an .xlsx and
            %(optionally) copies a tab-delimited version to the clipboard. Banner cells
            %are placed in column 1 with the rest of the row blank (merge in Word/Excel).
            %
            % [OUTPUT]
            %   - out: cell array, (3 + nInt + nVis + nGrp) x nCols. Row 1 = column
            %        names, banner rows hold the section label in column 1 (rest blank),
            %        data rows hold values with numeric scalars rounded to 2 dp.
            %   - bannerRows: 1 x 3 double, the row indices in 'out' of the Interaction,
            %        Visit and Group banners (used by the optional Excel-COM merge).
            % [INPUT]
            %   - Tint: table, the Interaction block. Defines the expected column count
            %        (7) and the column names used for row 1.
            %   - Tvis: table, the Visit block. Must have the same width as Tint.
            %   - Tgrp: table, the Group block. Must have the same width as Tint.
            %   - outFile: OPTIONAL, DEFAULT 'stacked_for_word.xlsx'. Output path. No
            %        cell merging is applied unless the Excel-COM add-on is used.
            %   - toClipboard: OPTIONAL, DEFAULT true. If true, copy a tab-delimited
            %        string to the clipboard for direct paste into Word.
            %
            % Examples:
            %   stackTablesForWord(Tint, Tvis, Tgrp);
            %   out = stackTablesForWord(Tint, Tvis, Tgrp, 'stats.xlsx', false);
            %
            % See also: WRITECELL, TABLE2CELL, VERTCAT, CLIPBOARD
            
            % $Author: Claude Opus 4.8 $	$Date: 2026/07/20 $	$Revision: 0.1 $
            % Copyright: Sensorimotor Learning Laboratory 2026
        
            if nargin < 4 || isempty(outFile),     outFile = 'stacked_for_word.xlsx'; end
            if nargin < 5 || isempty(toClipboard), toClipboard = true; end
        
            nCols = width(Tint);
            assert(width(Tvis) == nCols && width(Tgrp) == nCols, ...
                'All three tables must have the same number of columns (Tint has %d).', nCols);
            if nCols ~= 7
                warning('Expected 7 columns; got %d. Proceeding anyway.', nCols);
            end
        
            colNames = Tint.Properties.VariableNames;
        
            % Optional: warn if column names differ across tables (only Tint's are shown).
            if ~isequal(colNames, Tvis.Properties.VariableNames) || ...
               ~isequal(colNames, Tgrp.Properties.VariableNames)
                warning(['Column names differ across the three tables; row 1 uses ' ...
                         'Tint''s names. Confirm the columns are aligned.']);
            end
        
            blankRow = repmat({''}, 1, nCols);
            banner   = @(label) [ {label}, repmat({''}, 1, nCols-1) ];
        
            Cint = roundCellNumerics(table2cell(Tint));
            Cvis = roundCellNumerics(table2cell(Tvis));
            Cgrp = roundCellNumerics(table2cell(Tgrp));
        
            out = [ colNames;              % row 1: column headers
                    banner('Interaction'); % row 2: banner
                    Cint;
                    banner('Visit');
                    Cvis;
                    banner('Group');
                    Cgrp ];                                                      %#ok<NBRAK>
        
            % Row indices of the three banners (for the optional COM merge).
            bannerRows = [ 2, ...
                           2 + size(Cint,1) + 1, ...
                           2 + size(Cint,1) + 1 + size(Cvis,1) + 1 ];
        
            writecell(out, outFile);
        
            if toClipboard
                clipboard('copy', cellToTabString(out));
            end
        end


        function C = roundCellNumerics(C)
        %ROUNDCELLNUMERICS Round each scalar-numeric cell entry to 2 decimals.
        % [OUTPUT]
        %   - C: cell array with numeric scalars rounded to 2 dp; other entries
        %        unchanged.
        % [INPUT]
        %   - C: cell array (typically from TABLE2CELL).
        % See also: ROUND
        
            for k = 1:numel(C)
                if isnumeric(C{k}) && isscalar(C{k})
                    C{k} = round(C{k}, 2);
                end
            end
        end
        
        
        function s = cellToTabString(C)
            %CELLTOTABSTRING Convert a cell array to a tab-delimited, newline-separated
            %string, formatting scalar numerics as %.2f so trailing zeros show.
            % [OUTPUT]
            %   - s: char row vector suitable for CLIPBOARD('copy', s).
            % [INPUT]
            %   - C: cell array of mixed char/string/categorical/numeric-scalar entries.
            % See also: CLIPBOARD, SPRINTF, STRJOIN
        
            S = C;
            for k = 1:numel(S)
                v = S{k};
                if isnumeric(v) && isscalar(v)
                    S{k} = sprintf('%.2f', v);
                else
                    S{k} = char(string(v));   % char/string/categorical -> char
                end
            end
            lines = strings(size(S,1), 1);
            for r = 1:size(S,1)
                lines(r) = strjoin(string(S(r,:)), sprintf('\t'));
            end
            s = char(strjoin(lines, newline));
        end

        function result = subset_fdr(full_fdr, idx)
            result.p_adj = full_fdr.p_adj(idx);
            result.p_raw = full_fdr.p_raw(idx);
            result.sig   = full_fdr.sig(idx);
        end

        function result = bh_fdr(p_vals, alpha)
            m = length(p_vals);
            [p_sorted, sort_idx] = sort(p_vals);
            p_adj = nan(m, 1);
            p_adj(m) = p_sorted(m);
            for i = (m-1):-1:1
                p_adj(i) = min(p_adj(i+1), p_sorted(i) * m / i);
            end
            p_adj = min(p_adj, 1);
            result.p_adj = nan(m, 1);
            result.p_adj(sort_idx) = p_adj;
            result.p_raw = p_vals;
            result.sig = result.p_adj < alpha;
        end

        function [sigMask, pAdj] = fdrSigMask(pArray, alpha)
        % Benjamini-Hochberg FDR over ALL non-NaN entries of pArray (any shape),
        % treated as ONE family. Outputs (both the same size as pArray):
        %   - sigMask: logical, true where the comparison survives FDR (adjusted p <
        %              alpha). NaN entries (tests not run) are excluded and returned false.
        %   - pAdj   : the BH-adjusted (corrected) p-values. NaN entries stay NaN.
        % Core BH computation is delegated to aiUtils.bh_fdr.
            sigMask = false(size(pArray));
            pAdj    = nan(size(pArray));
            flat    = pArray(:);
            ok      = ~isnan(flat);
            if ~any(ok)
                return
            end
            res         = emgAnalysis.aiUtils.bh_fdr(flat(ok), alpha);
            sigFlat     = false(numel(flat), 1);
            sigFlat(ok) = res.sig;
            sigMask     = reshape(sigFlat, size(pArray));
            adjFlat     = nan(numel(flat), 1);
            adjFlat(ok) = res.p_adj;
            pAdj        = reshape(adjFlat, size(pArray));
        end

        function [betas, effect_sizes, perm_pvals, boot_results, followups, posthoc] = getEMGNormStats_fromR(...
                muscle_name, dataType, RfileDir, biased, plotPooled, crossCorrectedOutcome,...
                n_boot, n_perm, printRes, plotRes)
            %% ============================================================
            %  getEMGNormStats_fromR.m  (READ-ONLY version, updated for the
            %  run_2wayMixedAnova_pipeline.R output layout)
            %
            %  Reads precomputed outputs produced by
            %      run_2wayMixedAnova_pipeline.R
            %  (via logR2wayMixedAnovaOutput.r) and packages them into the
            %  same struct format as the original system()-based function.
            %  This script does NOT call R -- run the R pipeline first,
            %  then call this for each muscle inside MATLAB.
            %
            %  Pipeline output layout (per case):
            %     <out_root>/<biasSubdir>/<caseSubdir>/ResultGeneratedData/ROutput/
            %         allMs/        pooled (Q1) stage outputs
            %         perMs/        per-muscle (Q2) stage outputs <-- THIS FUNCTION READS HERE
            %  where biasSubdir is one of:
            %     anova_RmBiasTMBase_Adaptation6_10   (unbiased, default)
            %     anova_biasedData_Adaptation6_10     (biased -- sensitivity)
            %  The new `biased` flag selects between them. If RfileDir
            %  already contains one of the bias subdir names, the function
            %  swaps to the requested one. Otherwise RfileDir is used as-is
            %  (handy when the caller has already resolved the full path).
            %
            %  Per-muscle CSV files this function loads (output_tag =
            %  "per_muscle_2way" in the new pipeline):
            %    r_per_muscle_2way_betas_<dataType>_<muscle>.csv      [required]
            %    r_per_muscle_2way_effects_<dataType>_<muscle>.csv    [required]
            %    r_per_muscle_2way_boot_betas_<dataType>_<muscle>.csv [optional]
            %    r_per_muscle_2way_boot_effects_<dataType>_<muscle>.csv [optional]
            %    r_per_muscle_2way_perm_<dataType>_<muscle>.csv       [optional]
            %
            %  Follow-up CSV files this function also loads when available:
            %    Aggregated (one file per dataType, in perMs/):
            %      r_followup_2_1_spec_per_muscle_perm_fdr_<dataType>.csv  (A vs B FDR roll-up)
            %      r_followup_2_1_tost_per_muscle_<dataType>.csv           (A vs B TOST roll-up)
            %      r_followup_2_2_spec_per_muscle_perm_fdr_<dataType>.csv  (A vs C FDR roll-up)
            %      r_followup_2_2_tost_per_muscle_<dataType>.csv           (A vs C TOST roll-up)
            %    Per-muscle (only if this muscle was followed up):
            %      r_followup_2_1_spec_per_muscle_betas_<dataType>_<muscle>.csv
            %      r_followup_2_1_spec_per_muscle_effects_<dataType>_<muscle>.csv
            %      r_followup_2_1_spec_per_muscle_perm_<dataType>_<muscle>.csv
            %      r_followup_2_1_spec_per_muscle_tost_<dataType>_<muscle>.csv
            %      (same set for followup_2_2)
            %  When a stage's aggregated files are missing entirely, the
            %  returned struct flags that follow-up as ran = false.
            %
            %  NA handling:
            %  All CSVs are loaded via the local read_r_table helper
            %  (bottom of file). R writes missing values as the literal
            %  string "NA"; the helper recognises that and the usual
            %  variants ("N/A", "#N/A", "NaN", "NULL", "<NA>") as missing,
            %  and converts the affected column to a double vector with
            %  NaN in the missing slots. The upshot is that numeric
            %  columns never silently arrive as cellstr because a single
            %  NA contaminated the type-detection sample.
            %
            %  Typical usage:
            %      muscleNames = setdiff(dataTable.Properties.VariableNames, ...
            %                            {'group','visit','subID'}, 'stable');
            %      for m = 1:numel(muscleNames)
            %          [betas(m), effect_sizes(m), perm_pvals(m), ...
            %           boot_results(m), followups(m)] = ...
            %              emgAnalysis.aiUtils.getEMGNormStats_fromR( ...
            %                  muscleNames{m}, 'emgnorm', RfileDir, ...
            %                  false, n_boot, n_perm, printRes, plotRes);
            %      end
            %
            %  Inputs:
            %    muscle_name  string of muscle name to load from R output
            %    dataType     string of the dataType identifier (part of the
            %                 R output file name, e.g., 'emgnorm', which
            %                 expands to r_per_muscle_2way_betas_emgnorm_<muscle>.csv
            %    RfileDir     directory where R output files live. Can be
            %                 either the perMs/ folder directly, or a parent
            %                 (the function appends 'perMs' when needed).
            %    biased       logical. true  -> read from anova_biasedData_Adaptation6_10
            %                          false -> read from anova_RmBiasTMBase_Adaptation6_10 (default)
            %                 If RfileDir contains the "other" bias subdir,
            %                 the function swaps to match `biased`.
            %    n_boot       bootstrap iterations used in R (display only)
            %    n_perm       permutations used in R         (display only)
            %    printRes     print results to console       (default true)
            %    plotRes      plot effect sizes per muscle   (default false)
            %
            %  Outputs (struct fields):
            %    betas.muscle, .term, .estimate, .se, .df, .t_val, .p_val,
            %         .wald_ci, .boot_mean, .boot_se, .boot_ci
            %    effect_sizes.muscle, .terms,
            %         .eta_sq,    .eta_sq_ci,    .eta_sq_boot,    .eta_sq_boot_ci,
            %         .omega_sq,  .omega_sq_ci,  .omega_sq_boot,  .omega_sq_boot_ci,
            %         .cohens_f,  .cohens_f_ci,  .cohens_f_boot,  .cohens_f_boot_ci,
            %         .eta_sq_gen (generalized eta^2, new in pipeline; if present)
            %         .eta_sq_gen_boot, .eta_sq_gen_boot_ci (if present)
            %    perm_pvals.muscle, .terms, .table, .p_perm
            %         .mc_tbl   table from r_mc_* files (within-var or crossOutcome_MC)
            %         .p_fdr_bh BH-corrected p-values from STAGE MC (when available)
            %    boot_results.muscle, .beta_summary, .eff_summary
            %    posthoc  within-visit between-group Brunner-Munzel post-hoc
            %         (NEW). Read-only from R; no test is computed in MATLAB.
            %         .available            logical (any post-hoc file found)
            %         .corrected_available  logical (p_fdr_bh present)
            %         .scope                'perMs' | 'allMs'
            %         .muscle, .outcome     identifiers
            %         .visit                K x 1 string (visits, K=2)
            %         .p_raw, .p_fdr        K x 1 uncorrected / BH-FDR p-values
            %         .bm_stat, .df         K x 1 Brunner-Munzel statistic + df
            %         .cliffs_delta         K x 1 Cliff's delta (>0: group2>group1)
            %         .delta_ci             K x 2 [lo hi] CI for Cliff's delta
            %         .n1, .n2              K x 1 per-group sample sizes
            %         .group1, .group2      K x 1 compared group labels
            %         .status               K x 1 'ok' / degeneracy flag
            %         .table                the filtered source table
            %         Source files (in perMs/ or allMs/):
            %           r_posthoc_within_visit_bg_<dataType>.csv           (raw)
            %           r_mc_posthoc_within_visit_<perMs|allMs>.csv  (BH-corrected)
            %         The allMs post-hoc exists ONLY for the emgnorm/bothLeg
            %         single-composite case.
            %    followups.followup_2_1 / followups.followup_2_2 each contains:
            %         .ran                  logical (aggregated R outputs present)
            %         .ran_for_this_muscle  logical (per-muscle R outputs present)
            %         .spec_fdr_tbl         aggregated perm/FDR table  (or [])
            %         .tost_agg_tbl         aggregated TOST table      (or [])
            %         .betas                per-muscle betas struct    (or [])
            %         .effects              per-muscle effects struct  (or [])
            %         .perm                 per-muscle perm struct     (or [])
            %         .tost                 per-muscle TOST struct     (or [])

            if nargin < 4 || isempty(biased),   biased   = false; end
            if nargin < 5 || isempty(plotPooled),   plotPooled   = false; end %default per m
            if nargin < 6 || isempty(crossCorrectedOutcome),    crossCorrectedOutcome = {}; end
            if nargin < 7 || isempty(n_boot),   n_boot   = NaN;   end
            if nargin < 8 || isempty(n_perm),   n_perm   = NaN;   end
            if nargin < 9 || isempty(printRes), printRes = true;  end
            if nargin < 10 || isempty(plotRes),  plotRes  = false; end
            biased = logical(biased);

            %% --- 1. Resolve biased / unbiased path -------------------------
            UNBIASED_SUBDIR = 'anova_RmBiasTMBase_Adaptation6_10';
            BIASED_SUBDIR   = 'anova_biasedData_Adaptation6_10';
            if biased
                targetSubdir = BIASED_SUBDIR;
                otherSubdir  = UNBIASED_SUBDIR;
            else
                targetSubdir = UNBIASED_SUBDIR;
                otherSubdir  = BIASED_SUBDIR;
            end
            % Swap the bias subdir if the caller's RfileDir was originally
            % set up against the opposite bias. If RfileDir already matches
            % the requested bias (or contains neither subdir name), leave
            % it alone.
            if contains(RfileDir, otherSubdir)
                RfileDir = strrep(RfileDir, otherSubdir, targetSubdir);
            end

            % Resolve crossOutcome_MC directory (sits at <biasSubdir>/crossOutcome_MC/)
            crossOutcomeMCDir = '';
            if contains(RfileDir, targetSubdir)
                idx = strfind(RfileDir, targetSubdir);
                biasRoot = RfileDir(1 : idx(end) + length(targetSubdir) - 1);
                cand = fullfile(biasRoot, 'crossOutcome_MC');
                if isfolder(cand)
                    crossOutcomeMCDir = cand;
                end
            end

            % Per-muscle files live under perMs/; pooled (bothMs) files under allMs/.
            % Accept either the exact subfolder or one level up (append subfolder).
            % If neither path contains the expected files, the locate-files step
            % below will surface a clear error.
            if plotPooled
                endingFolder = 'allMs';
            else
                endingFolder = 'perMs';
            end
            if  endsWith(RfileDir, [filesep endingFolder]) ...
                    || endsWith(RfileDir, [filesep endingFolder filesep])
                rOutputDir = RfileDir;
            elseif isfolder(fullfile(RfileDir, endingFolder))
                rOutputDir = fullfile(RfileDir, endingFolder);
            else
                % Fall back to using RfileDir directly; caller may already
                % be pointing at the per-muscle output directory.
                rOutputDir = RfileDir;
            end

            %% --- 2. Locate main per-muscle R output files -----------------
            % output_tag = "per_muscle_2way" for the main 2-way per-muscle
            % analysis in Condition A.
            if plotPooled
                MAIN_TAG = 'q1_pooled';
                base = @(loadFileType) fullfile(rOutputDir, ...
                    sprintf('r_%s_%s_%s.csv', MAIN_TAG, loadFileType, dataType));
            else
                MAIN_TAG = 'per_muscle_2way';
                            base = @(loadFileType) fullfile(rOutputDir, ...
                sprintf('r_%s_%s_%s_%s.csv', MAIN_TAG, loadFileType, dataType, muscle_name));
            end


            files = struct( ...
                'beta',     base('betas'), ...
                'eff',      base('effects'), ...
                'bootBeta', base('boot_betas'), ...
                'bootEff',  base('boot_effects'), ...
                'perm',     base('perm'));

            skipOptional = false;
            f = fieldnames(files);
            for k = 1:numel(f)
                if ~isfile(files.(f{k}))
                    if k <= 2 % those are required files (always generated as long as there is observed data)
                        error(['R output not found for muscle "%s":\n  %s\n\n' ...
                           'Did the R call complete successfully\n' ...
                           'and write to the directory MATLAB is searching?\n' ...
                           '(Searched in: %s)'], muscle_name, files.(f{k}), rOutputDir);
                    else
                        skipOptional = true;
                        fprintf('\n')
                        warning('R output not found for muscle "%s" under %s.\n Will proceed without boot and perm data',...
                             muscle_name, files.(f{k}))
                    end
                end
            end

            beta_obs_tbl  = emgAnalysis.aiUtils.read_r_table(files.beta);
            eff_obs_tbl   = emgAnalysis.aiUtils.read_r_table(files.eff);
            if ~skipOptional
                beta_boot_tbl = emgAnalysis.aiUtils.read_r_table(files.bootBeta);
                eff_boot_tbl  = emgAnalysis.aiUtils.read_r_table(files.bootEff);
                perm_tbl      = emgAnalysis.aiUtils.read_r_table(files.perm);
            end
            
            %% --- 3. Pack betas --------------------------------------------
            betas.muscle    = muscle_name;
            betas.term      = beta_obs_tbl.Term;
            betas.estimate  = beta_obs_tbl.Estimate;
            betas.se        = beta_obs_tbl.SE;
            betas.df        = beta_obs_tbl.df;
            betas.t_val     = beta_obs_tbl.t_value;
            betas.p_val     = beta_obs_tbl.p_value;
            betas.wald_ci   = [beta_obs_tbl.CI_low, beta_obs_tbl.CI_high];
            if ~skipOptional
                betas.boot_mean = beta_boot_tbl.Boot_mean;
                betas.boot_se   = beta_boot_tbl.Boot_SE;
                betas.boot_ci   = [beta_boot_tbl.Boot_CI_low, beta_boot_tbl.Boot_CI_high];
            end
            %% --- 4. Pack effect sizes -------------------------------------
            effect_sizes.muscle             = muscle_name;
            effect_sizes.terms              = eff_obs_tbl.Term;

            effect_sizes.eta_sq             = eff_obs_tbl.Eta2_partial;
            effect_sizes.eta_sq_ci          = [eff_obs_tbl.Eta2_CI_low,    eff_obs_tbl.Eta2_CI_high];
            effect_sizes.omega_sq           = eff_obs_tbl.Omega2_partial;
            effect_sizes.omega_sq_ci        = [eff_obs_tbl.Omega2_CI_low,  eff_obs_tbl.Omega2_CI_high];
            effect_sizes.cohens_f           = eff_obs_tbl.Cohens_f;
            effect_sizes.cohens_f_ci        = [eff_obs_tbl.Cohens_f_CI_low,eff_obs_tbl.Cohens_f_CI_high];
            % Generalized eta^2 is new in the updated pipeline; expose it
            % when present, leave field absent otherwise (back-compat).
            if ismember('Eta2_generalized', eff_obs_tbl.Properties.VariableNames)
                effect_sizes.eta_sq_gen     = eff_obs_tbl.Eta2_generalized;
            end
            if ~skipOptional
                effect_sizes.eta_sq_boot        = eff_boot_tbl.Eta2_boot_mean;
                effect_sizes.eta_sq_boot_ci     = [eff_boot_tbl.Eta2_boot_CI_low,    eff_boot_tbl.Eta2_boot_CI_high];
                effect_sizes.omega_sq_boot      = eff_boot_tbl.Omega2_boot_mean;
                effect_sizes.omega_sq_boot_ci   = [eff_boot_tbl.Omega2_boot_CI_low,  eff_boot_tbl.Omega2_boot_CI_high];
                effect_sizes.cohens_f_boot      = eff_boot_tbl.Cohens_f_boot_mean;
                effect_sizes.cohens_f_boot_ci   = [eff_boot_tbl.Cohens_f_boot_CI_low,eff_boot_tbl.Cohens_f_boot_CI_high];
                if ismember('Eta2G_boot_mean', eff_boot_tbl.Properties.VariableNames)
                    effect_sizes.eta_sq_gen_boot    = eff_boot_tbl.Eta2G_boot_mean;
                    effect_sizes.eta_sq_gen_boot_ci = [eff_boot_tbl.Eta2G_boot_CI_low, eff_boot_tbl.Eta2G_boot_CI_high];
                end
            end
            %% --- 5. Pack permutation results ------------------------------
            if ~skipOptional
                perm_pvals.muscle = muscle_name;
                perm_pvals.terms  = perm_tbl.Term;
                perm_pvals.table  = perm_tbl;

                % The new pipeline writes a `p_primary` column that picks
                % aovperm P(>F) when available and falls back to manual_FL
                % P(>F). Prefer it; otherwise auto-detect.
                pvn  = perm_tbl.Properties.VariableNames;
                if ismember('p_primary', pvn)
                    perm_pvals.p_perm = perm_tbl.p_primary;
                else
                    cand = pvn(contains(lower(pvn), 'resampled')     | ...
                               contains(lower(pvn), 'permutation_p') | ...
                               contains(lower(pvn), 'p_primary')     | ...
                               contains(lower(pvn), 'manual_fl')     | ...
                               contains(lower(pvn), 'aovperm'));
                    if ~isempty(cand)
                        perm_pvals.p_perm = perm_tbl.(cand{1});
                    else
                        perm_pvals.p_perm = NaN(height(perm_tbl), 1);
                        warning(['Could not auto-detect permutation p-value column for "%s". ' ...
                                 'Inspect perm_pvals.table directly. Columns: %s'], ...
                                 muscle_name, strjoin(pvn, ', '));
                    end
                end
            else
                perm_pvals = struct();
            end

            %% --- 5b. Augment perm_pvals with BH-corrected MC p-values --------
            % r_mc_* files are written by STAGE MC:
            %   within-variable case → rOutputDir (perMs/ or allMs/)
            %   cross-outcome case   → crossOutcome_MC/
            % For the 3 trio dataTypes, prefer crossOutcome_MC/ when available;
            % otherwise fall back to rOutputDir.
            
            if plotPooled
                mcIntName = 'r_mc_main_interaction.csv';
                mcMainEffName = 'r_mc_main_effects.csv';
            else
                mcIntName = 'r_mc_per_muscle_main_interaction.csv';
                mcMainEffName = 'r_mc_per_muscle_main_effects.csv';
            end

            if ismember(dataType, crossCorrectedOutcome) && ~isempty(crossOutcomeMCDir)
                mcIntFile = fullfile(crossOutcomeMCDir, mcIntName);
                mcMainEffFile = fullfile(crossOutcomeMCDir, mcMainEffName);
            else
                mcIntFile = fullfile(rOutputDir, mcIntName);
                mcMainEffFile = fullfile(rOutputDir, mcMainEffName);
            end

            mcTables = {};
            for mcFPath = {mcIntFile, mcMainEffFile}
                if isfile(mcFPath{1})
                    t = emgAnalysis.aiUtils.read_r_table(mcFPath{1});
                    if ismember('outcome', t.Properties.VariableNames)
                        t = t(strcmp(t.outcome, dataType), :);
                    end
                    if ~plotPooled && ismember('muscle', t.Properties.VariableNames)
                        t = t(strcmp(t.muscle, muscle_name), :);
                    end
                    if height(t) > 0
                        mcTables{end+1} = t; %#ok<AGROW>
                    end
                end
            end

            if ~isempty(mcTables)
                mc_combined = vertcat(mcTables{:});
                if ~isfield(perm_pvals, 'terms')
                    % raw perm was unavailable; populate basic fields from MC table
                    perm_pvals.muscle = muscle_name;
                    perm_pvals.terms  = mc_combined.Term;
                    perm_pvals.table  = mc_combined;
                    perm_pvals.p_perm = mc_combined.p_primary;
                end
                perm_pvals.mc_tbl   = mc_combined;
                perm_pvals.p_fdr_bh = mc_combined.p_fdr_bh;
            end

            %% --- 6. Pack raw bootstrap summaries --------------------------
            if ~skipOptional
                boot_results.muscle       = muscle_name;
                boot_results.beta_summary = beta_boot_tbl;
                boot_results.eff_summary  = eff_boot_tbl;
            else
                boot_results = struct();
            end

            %% --- 6b. Load per-muscle follow-ups (2.1 vs B, 2.2 vs C) ------
            % Each follow-up stage may or may not have been run. The R
            % pipeline gates per muscle on the per-muscle 2-way FDR test;
            % muscles with no significant term are not followed up. We
            % flag both "did the stage run at all" (any aggregated R
            % output present) and "did it run for THIS muscle" (per-muscle
            % CSVs present).
            if plotPooled
                % r_followup_1_pooled_spec_within_betas_coef_lowvif_x1react
                stage = '1_pooled';
            else
                % r_followup_2_spec_within_betas_coef_lowvif_x1react_fGLU
                % r_followup_2_spec_within_effects_coef_lowvif_x1react_fBF
                stage = '2';
            end
            followups = emgAnalysis.aiUtils.local_load_followup( ...
                rOutputDir, dataType, muscle_name, stage, plotPooled, crossOutcomeMCDir, crossCorrectedOutcome);

            %% --- 6c. Within-visit between-group post-hoc (Brunner-Munzel) --
            % Reads the post-hoc tables produced by the R pipeline:
            %   RAW (STAGE FIT, per outcome, in perMs/ or allMs/):
            %       r_posthoc_within_visit_bg_<dataType>.csv
            %   CORRECTED (STAGE MC, BH within outcome):
            %       r_mc_posthoc_within_visit_perMs.csv   (perMs; outcome+muscle cols)
            %       r_mc_posthoc_within_visit_allMs.csv   (allMs; outcome col)
            % The corrected file is a SUPERSET (it carries p_raw AND p_fdr_bh
            % plus the Cliff's-delta effect size), so it is preferred; the raw
            % file is only a fallback (p_fdr left NaN). NO test is ever run in
            % MATLAB here -- the p-values/effect sizes come straight from R.
            % The allMs (pooled) post-hoc exists ONLY for the single-composite
            % emgnorm/bothLeg case; for the standard multi-muscle pooled model
            % the R pipeline intentionally does not produce one.
            posthoc = struct( ...
                'available', false, 'corrected_available', false, ...
                'scope', '', 'muscle', muscle_name, 'outcome', dataType, ...
                'visit', strings(0,1), 'p_raw', [], 'p_fdr', [], ...
                'bm_stat', [], 'df', [], 'cliffs_delta', [], ...
                'delta_ci', zeros(0,2), 'n1', [], 'n2', [], ...
                'group1', strings(0,1), 'group2', strings(0,1), ...
                'status', strings(0,1), 'table', table());
            if plotPooled
                posthoc.scope = 'allMs';
                mcName = 'r_mc_posthoc_within_visit_allMs.csv';
            else
                posthoc.scope = 'perMs';
                mcName = 'r_mc_posthoc_within_visit_perMs.csv';
            end
            rawName = sprintf('r_posthoc_within_visit_bg_%s.csv', dataType);

            % Corrected file: look in the outcome's own perMs/allMs first,
            % then crossOutcome_MC (mirrors the main MC-file lookup above).
            mcCands = {fullfile(rOutputDir, mcName)};
            if ~isempty(crossOutcomeMCDir)
                mcCands{end+1} = fullfile(crossOutcomeMCDir, mcName); %#ok<AGROW>
            end

            ph_tbl = table(); ph_corrected = false;
            for c = 1:numel(mcCands)
                if isfile(mcCands{c})
                    t = emgAnalysis.aiUtils.read_r_table(mcCands{c});
                    if ismember('outcome', t.Properties.VariableNames)
                        t = t(strcmp(string(t.outcome), string(dataType)), :);
                    end
                    if ~plotPooled && ismember('muscle', t.Properties.VariableNames)
                        t = t(strcmp(string(t.muscle), string(muscle_name)), :);
                    end
                    if height(t) > 0
                        ph_tbl = t; ph_corrected = true; break;
                    end
                end
            end

            if isempty(ph_tbl) || height(ph_tbl) == 0
                % Fallback: raw (uncorrected) post-hoc file.
                rawPath = fullfile(rOutputDir, rawName);
                if isfile(rawPath)
                    t = emgAnalysis.aiUtils.read_r_table(rawPath);
                    if ~plotPooled && ismember('muscle', t.Properties.VariableNames)
                        t = t(strcmp(string(t.muscle), string(muscle_name)), :);
                    end
                    if height(t) > 0
                        ph_tbl = t; ph_corrected = false;
                    end
                end
            end

            if ~isempty(ph_tbl) && height(ph_tbl) > 0
                vn = ph_tbl.Properties.VariableNames;
                posthoc.available           = true;
                posthoc.corrected_available = ph_corrected && ismember('p_fdr_bh', vn);
                posthoc.table = ph_tbl;
                if ismember('visit', vn),  posthoc.visit = string(ph_tbl.visit); end
                if ismember('p_raw', vn),  posthoc.p_raw = double(ph_tbl.p_raw); end
                if ismember('p_fdr_bh', vn)
                    posthoc.p_fdr = double(ph_tbl.p_fdr_bh);
                else
                    posthoc.p_fdr = nan(height(ph_tbl), 1);
                end
                if ismember('bm_stat', vn),      posthoc.bm_stat      = double(ph_tbl.bm_stat); end
                if ismember('df', vn),           posthoc.df           = double(ph_tbl.df); end
                if ismember('cliffs_delta', vn), posthoc.cliffs_delta = double(ph_tbl.cliffs_delta); end
                if all(ismember({'delta_CI_low','delta_CI_high'}, vn))
                    posthoc.delta_ci = [double(ph_tbl.delta_CI_low), double(ph_tbl.delta_CI_high)];
                end
                if ismember('n1', vn),     posthoc.n1     = double(ph_tbl.n1); end
                if ismember('n2', vn),     posthoc.n2     = double(ph_tbl.n2); end
                if ismember('group1', vn), posthoc.group1 = string(ph_tbl.group1); end
                if ismember('group2', vn), posthoc.group2 = string(ph_tbl.group2); end
                if ismember('status', vn), posthoc.status = string(ph_tbl.status); end
            end

            if printRes
                fprintf('\n=== [%s] Within-visit between-group post-hoc (Brunner-Munzel) ===\n', ...
                    muscle_name);
                if ~posthoc.available
                    fprintf('  NOT AVAILABLE (no r_posthoc / r_mc_posthoc file found in %s).\n', ...
                        rOutputDir);
                else
                    if posthoc.corrected_available
                        fprintf('  Source: BH-corrected (%s). p_raw + p_fdr available.\n', mcName);
                    else
                        fprintf('  Source: RAW only (%s). p_fdr not available (run STAGE MC).\n', rawName);
                    end
                    for i = 1:numel(posthoc.visit)
                        pf = NaN; if ~isempty(posthoc.p_fdr), pf = posthoc.p_fdr(i); end
                        bs = NaN; if ~isempty(posthoc.bm_stat), bs = posthoc.bm_stat(i); end
                        cd = NaN; if ~isempty(posthoc.cliffs_delta), cd = posthoc.cliffs_delta(i); end
                        fprintf('  visit=%-6s  BM=%7.3f  p_raw=%7.4f  p_fdr=%7.4f  delta=%6.3f\n', ...
                            posthoc.visit(i), bs, posthoc.p_raw(i), pf, cd);
                    end
                end
            end

            %% --- 7. Print -------------------------------------------------
            if printRes
                fprintf('\n=== [%s] Observed Fixed Effects ===\n', muscle_name);
                fprintf('%-22s  %9s  %7s  %9s  %7s  %8s  %10s  %10s\n', ...
                    'Term','Estimate','SE','df','t','p','WaldLo','WaldHi');
                fprintf('%s\n', repmat('-',1,98));
                for i = 1:numel(betas.term)
                    fprintf('%-22s  %9.4f  %7.4f  %9.2f  %7.3f  %8.4f  %10.4f  %10.4f\n', ...
                        betas.term{i}, betas.estimate(i), betas.se(i), betas.df(i), ...
                        betas.t_val(i), betas.p_val(i), ...
                        betas.wald_ci(i,1), betas.wald_ci(i,2));
                end

                if ~skipOptional
                    if isnan(n_boot)
                        fprintf('\n=== [%s] Bootstrap Beta Summary ===\n', muscle_name);
                    else
                        fprintf('\n=== [%s] Bootstrap Beta Summary (%d iters) ===\n', ...
                            muscle_name, n_boot);
                    end
                    fprintf('%-22s  %10s  %10s  %10s  %10s\n', ...
                            'Term','BootMean','BootSE','BootLo','BootHi');
                    fprintf('%s\n', repmat('-',1,75));
                    for i = 1:numel(betas.term)
                        fprintf('%-22s  %10.4f  %10.4f  %10.4f  %10.4f\n', ...
                            betas.term{i}, betas.boot_mean(i), betas.boot_se(i), ...
                            betas.boot_ci(i,1), betas.boot_ci(i,2));
                    end
                end

                fprintf('\n=== [%s] Observed Effect Sizes ===\n', muscle_name);
                fprintf('%-18s  %8s  %8s  %10s\n','Term','eta2_p','omega2_p','Cohens_f');
                fprintf('%s\n', repmat('-',1,52));
                for i = 1:numel(effect_sizes.terms)
                    fprintf('%-18s  %8.4f  %8.4f  %10.4f\n', ...
                        effect_sizes.terms{i}, ...
                        effect_sizes.eta_sq(i), ...
                        effect_sizes.omega_sq(i), ...
                        effect_sizes.cohens_f(i));
                end

                if ~skipOptional
                    fprintf('\n=== [%s] Bootstrap Effect-Size 95%% CIs ===\n', muscle_name);
                    fprintf('%-18s  %18s  %18s  %18s\n', ...
                            'Term','eta2 [lo, hi]','omega2 [lo, hi]','f [lo, hi]');
                    fprintf('%s\n', repmat('-',1,80));
                    for i = 1:numel(effect_sizes.terms)
                        fprintf('%-18s  [%6.3f,%6.3f]  [%6.3f,%6.3f]  [%6.3f,%6.3f]\n', ...
                            effect_sizes.terms{i}, ...
                            effect_sizes.eta_sq_boot_ci(i,1),    effect_sizes.eta_sq_boot_ci(i,2), ...
                            effect_sizes.omega_sq_boot_ci(i,1),  effect_sizes.omega_sq_boot_ci(i,2), ...
                            effect_sizes.cohens_f_boot_ci(i,1),  effect_sizes.cohens_f_boot_ci(i,2));
                    end

                    if isnan(n_perm)
                        fprintf('\n=== [%s] Permutation Results ===\n', muscle_name);
                    else
                        fprintf('\n=== [%s] Permutation Results (%d perms) ===\n', ...
                            muscle_name, n_perm);
                    end
                    disp(perm_tbl);
                end

                % --- Follow-up summary -------------------------------------
                stageDpName = {'vsBase','vsSpeedSpecificBase'};
                for s = 1:numel(stageDpName)
                    fu   = followups.(sprintf('%s', stageDpName{s}));
                    fprintf('\n=== [%s] Follow-up %s (A %s) ===\n', ...
                        muscle_name, strrep( stageDpName{s},'_','.'),  stageDpName{s});
                    if ~fu.ran
                        fprintf('  NOT RUN (aggregated follow-up output not found).\n');
                    else
                        fprintf('  Aggregated outputs found.\n');
                        if ~fu.ran_for_this_muscle
                            fprintf('  This muscle was not in the follow-up family.\n');
                        else
                            if isstruct(fu.condSpec) && isfield(fu.condSpec,'terms') && ~isempty(fu.condSpec.terms)
                                fprintf('  Per-muscle perm p (terms): ');
                                for i = 1:numel(fu.condSpec.terms)
                                    fprintf('%s=%.4f  ', fu.condSpec.terms{i}, fu.condSpec.p(i));
                                end
                                fprintf('\n');
                            end
                            if isstruct(fu.tost_agg_tbl) && isfield(fu.tost_agg_tbl,'table') && ~isempty(fu.tost_agg_tbl.table)
                                fprintf('  Per-muscle TOST equivalence rows:\n');
                                disp(fu.tost_agg_tbl.table);
                            end
                        end
                    end
                end
            end

            %% --- 8. Plot --------------------------------------------------
            if plotRes
                figure('Color','w','Name',sprintf('Effect sizes — %s', muscle_name));
                tiledlayout(1, 3, 'TileSpacing','compact','Padding','compact');
                terms_short = strrep(effect_sizes.terms, ':', ' \times ');

                % --- eta^2 ---
                nexttile;
                bar(effect_sizes.eta_sq, 'FaceColor',[0.35 0.60 0.85], 'EdgeColor','none'); hold on;
                lo = effect_sizes.eta_sq    - effect_sizes.eta_sq_boot_ci(:,1);
                hi = effect_sizes.eta_sq_boot_ci(:,2) - effect_sizes.eta_sq;
                errorbar(1:numel(terms_short), effect_sizes.eta_sq, lo, hi, ...
                    'k','LineStyle','none','LineWidth',1.5,'CapSize',8);
                xticks(1:numel(terms_short)); xticklabels(terms_short);
                ylabel('Partial \eta^2'); title('Partial \eta^2 (boot CI)');
                ylim([0, max(effect_sizes.eta_sq_boot_ci(:,2))*1.2 + 0.01]);
                box off; grid on; grid minor;

                % --- omega^2 ---
                nexttile;
                bar(effect_sizes.omega_sq, 'FaceColor',[0.50 0.75 0.50], 'EdgeColor','none'); hold on;
                lo = effect_sizes.omega_sq - effect_sizes.omega_sq_boot_ci(:,1);
                hi = effect_sizes.omega_sq_boot_ci(:,2) - effect_sizes.omega_sq;
                errorbar(1:numel(terms_short), effect_sizes.omega_sq, lo, hi, ...
                    'k','LineStyle','none','LineWidth',1.5,'CapSize',8);
                xticks(1:numel(terms_short)); xticklabels(terms_short);
                ylabel('Partial \omega^2'); title('Partial \omega^2 (boot CI)');
                ylim([min(0, min(effect_sizes.omega_sq_boot_ci(:,1))*1.2), ...
                      max(effect_sizes.omega_sq_boot_ci(:,2))*1.2 + 0.01]);
                box off; grid on; grid minor;

                % --- Cohen's f ---
                nexttile;
                bar(effect_sizes.cohens_f, 'FaceColor',[0.95 0.55 0.35], 'EdgeColor','none'); hold on;
                lo = effect_sizes.cohens_f - effect_sizes.cohens_f_boot_ci(:,1);
                hi = effect_sizes.cohens_f_boot_ci(:,2) - effect_sizes.cohens_f;
                errorbar(1:numel(terms_short), effect_sizes.cohens_f, lo, hi, ...
                    'k','LineStyle','none','LineWidth',1.5,'CapSize',8);
                xticks(1:numel(terms_short)); xticklabels(terms_short);
                ylabel("Cohen's f"); title("Cohen's f (boot CI)");
                %TODO: bug fix, cohen's f might be inf.
                ylim([0, max(effect_sizes.cohens_f_boot_ci(:,2))*1.2 + 0.01]);
                box off; grid on; grid minor;

                sgtitle(sprintf('Effect sizes — %s   (data ~ group*visit + (1|subID))', ...
                                muscle_name), 'FontWeight','bold','Interpreter','none');
            end

        end


        % ====================================================================
        % Local helper: load one follow-up stage ('2_1' or '2_2') for one muscle.
        % --------------------------------------------------------------------
        % Returns a struct with fields:
        %   ran                : logical. True if EITHER aggregated R output for
        %                        the stage was found (i.e., the stage ran at all).
        %   ran_for_this_muscle: logical. True if any per-muscle CSV for the stage
        %                        and this muscle was found (i.e., this muscle was
        %                        in the follow-up family).
        %   spec_fdr_tbl       : aggregated perm/FDR table (or []).
        %                        Source: r_followup_<sl>_spec_per_muscle_perm_fdr_<dataType>.csv
        %   tost_agg_tbl       : aggregated TOST table (or []).
        %                        Source: r_followup_<sl>_tost_per_muscle_<dataType>.csv
        %   betas              : per-muscle betas struct (or []).
        %                        Source: r_followup_<sl>_spec_per_muscle_betas_<dataType>_<muscle>.csv
        %   effects            : per-muscle effects struct (or []).
        %                        Source: r_followup_<sl>_spec_per_muscle_effects_<dataType>_<muscle>.csv
        %   perm               : per-muscle perm struct (or []).
        %                        Source: r_followup_<sl>_spec_per_muscle_perm_<dataType>_<muscle>.csv
        %   tost               : per-muscle TOST struct (or []).
        %                        Source: r_followup_<sl>_spec_per_muscle_tost_<dataType>_<muscle>.csv
        % --------------------------------------------------------------------
        function fu = local_load_followup(rOutputDir, dataType, muscle_name, ...
                stage_label, plotPooled, crossOutcomeMCDir, crossCorrectedOutcome)
        
            stageDpName = {'vsBase','vsSpeedSpecificBase'};
            conds = {'B','C'};
            fu = struct();
            for condIdx = 1:numel(conds)
                fu.(stageDpName{condIdx}) = struct( ...
                    'ran',                false, ...
                    'ran_for_this_muscle',false, ...
                    'spec_fdr_inter_tbl',       [], ...
                    'spec_fdr_maineff_tbl',       [], ...
                    'tost_agg_tbl',       [], ...
                    'withinBetas',              [], ...
                    'withinEffects',            [], ...
                    'condSpec',           [],...
                    'tost_cur_m',         [], ...
                    'passedGate',         [], ...
                    'passedGateTerm',      []);
            end
        
            % --- per-muscle files for this stage ------------------------------
            if plotPooled 
                %here stage label is 1_pooled
                %format: r_followup_1_pooled_spec_within_betas_coef_lowvif_x1react
                % r_followup_1_tost_pooled_coef_lowvif_x1react
                pmBase = @(kind) fullfile(rOutputDir, ...
                    sprintf('r_followup_%s_spec_within_%s_%s.csv', stage_label, kind, dataType));
                % r_followup_1_tost_pooled_coef_lowvif_x1react, special
                % handling bc the file format didn't match the others
                stage_label_tost = strrep(stage_label,'_pooled','');
                tostPath = fullfile(rOutputDir, ...
                    sprintf('r_followup_%s_tost_pooled_%s.csv', stage_label_tost, dataType));
                % r_followup_1_pooled_spec_contrast_coef_lowvif_x1react
                condSpecPvalPath = fullfile(rOutputDir, ...
                    sprintf('r_followup_%s_pooled_spec_contrast_%s.csv', stage_label, dataType));
            else
                %format: % r_followup_2_spec_within_betas_coef_lowvif_x1react_fGLU
                pmBase = @(kind) fullfile(rOutputDir, ...
                    sprintf('r_followup_%s_spec_within_%s_%s_%s.csv', stage_label, kind, dataType, muscle_name));
                % r_followup_2_tost_per_muscle_coef_lowvif_x1react
                tostPath = fullfile(rOutputDir, ...
                    sprintf('r_followup_%s_tost_per_muscle_%s.csv', stage_label, dataType));
                % r_followup_2_spec_contrast_coef_lowvif_x1react_fBF
                condSpecPvalPath = fullfile(rOutputDir, ...
                    sprintf('r_followup_%s_spec_contrast_%s_%s.csv', stage_label, dataType, muscle_name));
            end
        
            betaPath = pmBase('betas');
            effPath  = pmBase('effects');
        
            haveBeta = isfile(betaPath);
            haveEff  = isfile(effPath);
            haveTost = isfile(tostPath);
            haveCondSpecPval = isfile(condSpecPvalPath);
        
            if haveBeta
                bt = emgAnalysis.aiUtils.read_r_table(betaPath);
                for condIdx = 1:numel(conds)
                    bt_cur = bt(ismember(bt.within, conds{condIdx}),:);
                    if ~isempty(bt_cur)
                        fu.(stageDpName{condIdx}).ran_for_this_muscle = true;
                        fu.(stageDpName{condIdx}).ran = true;
                        fu.(stageDpName{condIdx}).withinBetas.muscle   = muscle_name;
                        fu.(stageDpName{condIdx}).withinBetas.term     = bt_cur.Term;
                        fu.(stageDpName{condIdx}).withinBetas.estimate = bt_cur.Estimate;
                        fu.(stageDpName{condIdx}).withinBetas.se       = bt_cur.SE;
                        fu.(stageDpName{condIdx}).withinBetas.df       = bt_cur.df;
                        fu.(stageDpName{condIdx}).withinBetas.t_val    = bt_cur.t_value;
                        fu.(stageDpName{condIdx}).withinBetas.p_val    = bt_cur.p_value; %this is the within model p-value
                        fu.(stageDpName{condIdx}).withinBetas.wald_ci  = [bt_cur.CI_low, bt_cur.CI_high];
                        fu.(stageDpName{condIdx}).withinBetas.table    = bt_cur;
                    end
                end
            end
        
            if haveEff
                et = emgAnalysis.aiUtils.read_r_table(effPath);
                for condIdx = 1:numel(conds)
                    et_cur = et(ismember(et.within, conds{condIdx}),:);
                    if ~isempty(bt_cur)
                        fu.(stageDpName{condIdx}).withinEffects.muscle      = muscle_name;
                        fu.(stageDpName{condIdx}).withinEffects.terms       = et_cur.Term;
                        fu.(stageDpName{condIdx}).withinEffects.eta_sq      = et_cur.Eta2_partial;
                        fu.(stageDpName{condIdx}).withinEffects.eta_sq_ci   = [et_cur.Eta2_CI_low,     et_cur.Eta2_CI_high];
                        fu.(stageDpName{condIdx}).withinEffects.omega_sq    = et_cur.Omega2_partial;
                        fu.(stageDpName{condIdx}).withinEffects.omega_sq_ci = [et_cur.Omega2_CI_low,   et_cur.Omega2_CI_high];
                        fu.(stageDpName{condIdx}).withinEffects.cohens_f    = et_cur.Cohens_f;
                        fu.(stageDpName{condIdx}).withinEffects.cohens_f_ci = [et_cur.Cohens_f_CI_low, et_cur.Cohens_f_CI_high];
                        if ismember('Eta2_generalized', et_cur.Properties.VariableNames)
                            fu.(stageDpName{condIdx}).withinEffects.eta_sq_gen = et_cur.Eta2_generalized;
                        end
                        fu.(stageDpName{condIdx}).withinEffects.table = et_cur;
                    end
                end
            end
        
            if haveCondSpecPval
                pt = emgAnalysis.aiUtils.read_r_table(condSpecPvalPath);
                for condIdx = 1:numel(conds)
                    pt_cur = pt(ismember(pt.comparator, conds{condIdx}),:);
                    if ~isempty(pt_cur)
                        fu.(stageDpName{condIdx}).condSpec.muscle = muscle_name;
                        fu.(stageDpName{condIdx}).condSpec.terms  = pt_cur.Term;
                        fu.(stageDpName{condIdx}).condSpec.table  = pt_cur;
                        pvn = pt_cur.Properties.VariableNames;
                        if ismember('p_onetailed', pvn)
                            fu.(stageDpName{condIdx}).condSpec.p = pt_cur.p_onetailed;
                        end
                    end
                end
            end
        
            if haveTost
                tt = emgAnalysis.aiUtils.read_r_table(tostPath);
                for condIdx = 1:numel(conds)
                    tt_cur = tt(ismember(tt.comparator, conds{condIdx}),:);
                    if ~isempty(tt_cur)
                        fu.(stageDpName{condIdx}).tost_agg_tbl.muscle = muscle_name;
                        if ismember('Term', tt_cur.Properties.VariableNames)
                            fu.(stageDpName{condIdx}).tost_agg_tbl.terms = tt_cur.Term;
                        end
                        % Column schema (from .run_per_muscle / .tost_equivalence_multi_terms):
                        %   Term, eta2P_obs, eta2P_upper_90, sesoi_eta2P, equivalent, muscle
                        if ismember('eta2P_obs',      tt_cur.Properties.VariableNames), fu.(stageDpName{condIdx}).tost_agg_tbl.eta2P_obs      = tt_cur.eta2P_obs;      end
                        if ismember('eta2P_upper_90', tt_cur.Properties.VariableNames), fu.(stageDpName{condIdx}).tost_agg_tbl.eta2P_upper_90 = tt_cur.eta2P_upper_90; end
                        if ismember('sesoi_eta2P',    tt_cur.Properties.VariableNames), fu.(stageDpName{condIdx}).tost_agg_tbl.sesoi_eta2P    = tt_cur.sesoi_eta2P;    end
                        if ismember('equivalent',     tt_cur.Properties.VariableNames), fu.(stageDpName{condIdx}).tost_agg_tbl.equivalent     = tt_cur.equivalent;     end
                        fu.(stageDpName{condIdx}).tost_agg_tbl.table = tt_cur;
                        
                        %if permuscle, get tost for current muscle
                        if ~plotPooled
                            tt_cur = tt_cur(ismember(tt_cur.muscle,muscle_name),:);
                        end
                        fu.(stageDpName{condIdx}).tost_cur_m.table = tt_cur;
                        fu.(stageDpName{condIdx}).tost_cur_m.term = tt_cur.Term;
                    end
                end
            end

            if plotPooled
                % r_mc_spec_main_effect
                mcIntName = 'r_mc_spec_interaction.csv';
                mcMainEffName = 'r_mc_spec_main_effect.csv';
            else
                % r_mc_per_muscle_spec_interaction
                mcIntName = 'r_mc_per_muscle_spec_interaction.csv';
                mcMainEffName = 'r_mc_per_muscle_spec_main_effect.csv';
            end

            if ismember(dataType, crossCorrectedOutcome) && ~isempty(crossOutcomeMCDir)
                mcIntFile = fullfile(crossOutcomeMCDir, mcIntName);
                mcMainEffFile = fullfile(crossOutcomeMCDir, mcMainEffName);
            else
                mcIntFile = fullfile(rOutputDir, mcIntName);
                mcMainEffFile = fullfile(rOutputDir, mcMainEffName);
            end

            haveAggFdrInter  = isfile(mcIntFile);
            haveAggFdrMain = isfile(mcMainEffFile);
        
            if haveAggFdrInter
                fdrinter = emgAnalysis.aiUtils.read_r_table(mcIntFile); 
                for condIdx = 1:numel(conds)
                    if plotPooled
                        %no filter by muscle if pooled
                        fdr_inter_cur = fdrinter(ismember(fdrinter.comparator, conds{condIdx}) & ...
                            ismember(fdrinter.outcome, dataType),:);
                    else
                        fdr_inter_cur = fdrinter(ismember(fdrinter.comparator, conds{condIdx}) & ...
                            ismember(fdrinter.outcome, dataType) & ismember(fdrinter.muscle,muscle_name),:);
                    end
                    if ~isempty(fdr_inter_cur)
                        fu.(stageDpName{condIdx}).spec_fdr_inter_tbl = fdr_inter_cur;
                    end
                end
            end

            if haveAggFdrMain
                fdrmain = emgAnalysis.aiUtils.read_r_table(mcMainEffFile); 
                for condIdx = 1:numel(conds)
                    if plotPooled
                        %no filter by muscle if pooled
                        fdrmain_cur = fdrmain(ismember(fdrmain.comparator, conds{condIdx}) & ...
                            ismember(fdrmain.outcome, dataType),:);
                    else
                        fdrmain_cur = fdrmain(ismember(fdrmain.comparator, conds{condIdx}) & ...
                            ismember(fdrmain.outcome, dataType) & ismember(fdrmain.muscle,muscle_name),:);
                    end
                    
                    if ~isempty(fdrmain_cur)
                        fu.(stageDpName{condIdx}).spec_fdr_maineff_tbl = fdrmain_cur;
                    end
                end
            end

            for condIdx = 1:numel(conds)
                %sig = equivalent and passed gate (main interaction
                %significant to follow up with interaction, main
                %interaction not significant and main effect significant to
                %follow up with main effect)
                if ~isempty(fu.(stageDpName{condIdx}).tost_cur_m)
                    %default false.
                    fu.(stageDpName{condIdx}).tost_cur_m.sigAndPassGate = nan(size(fu.(stageDpName{condIdx}).tost_cur_m.term));
                    for tIdx = 1:numel(fu.(stageDpName{condIdx}).tost_cur_m.term)
                        if strcmpi(fu.(stageDpName{condIdx}).tost_cur_m.term{tIdx},'group:visit')
                            if ~isempty(fu.(stageDpName{condIdx}).spec_fdr_inter_tbl) %if table empty = follow up not performed, this means gate was not passed.
                                fu.(stageDpName{condIdx}).passedGate(tIdx) = ismember(fu.(stageDpName{condIdx}).spec_fdr_inter_tbl.passedGate,'TRUE');
                                fu.(stageDpName{condIdx}).tost_cur_m.sigAndPassGate(tIdx) =  fu.(stageDpName{condIdx}).passedGate(tIdx) & ...
                                    ismember(fu.(stageDpName{condIdx}).tost_cur_m.table.equivalent(tIdx),'TRUE');
                            else
                                fu.(stageDpName{condIdx}).tost_cur_m.sigAndPassGate(tIdx) = false;
                            end
                        else
                            if ~isempty(fu.(stageDpName{condIdx}).spec_fdr_maineff_tbl) %if table empty = follow up not performed, this means gate was not passed.
                                gateRow = contains(fu.(stageDpName{condIdx}).spec_fdr_maineff_tbl.Term, fu.(stageDpName{condIdx}).tost_cur_m.term{tIdx});
                                fu.(stageDpName{condIdx}).passedGate(tIdx) = ismember(fu.(stageDpName{condIdx}).spec_fdr_maineff_tbl.passedGate(gateRow),'TRUE');
                                fu.(stageDpName{condIdx}).tost_cur_m.sigAndPassGate(tIdx) = fu.(stageDpName{condIdx}).passedGate(tIdx) && ...
                                    ismember(fu.(stageDpName{condIdx}).tost_cur_m.table.equivalent(tIdx),'TRUE');
                            else
                                fu.(stageDpName{condIdx}).tost_cur_m.sigAndPassGate(tIdx) = false;
                            end
                        end
                        fu.(stageDpName{condIdx}).passedGateTerm{tIdx} = fu.(stageDpName{condIdx}).tost_cur_m.term{tIdx};
                    end
                end
            end

            %now add tost for this muscle only with gate pass flag.
        end
        
        % =====================================================================
        %  local_helper:  emgAnalysis.aiUtils.read_r_table
        %  Drop-in replacement for `readtable` tuned to CSVs written by R.
        %
        %  R writes missing values as the literal string "NA" (and friends).
        %  When such a token appears in a column that's otherwise numeric,
        %  MATLAB's default readtable can demote the column to cellstr / char,
        %  which then breaks every downstream call that assumes a double vector.
        %
        %  This helper does two things:
        %    1. Tells the importer to treat the usual R missing tokens
        %       ("NA", "N/A", "#N/A", "NaN", "NULL", etc.) as missing during
        %       parsing so numeric columns stay numeric (with NaN for NA).
        %    2. Post-pass: scans every column that still came in as text and,
        %       if every non-missing entry parses cleanly as a number, converts
        %       it to a double vector with NaN in the missing slots. Columns
        %       that are genuinely textual (e.g. Term, muscle) are left alone.
        %
        %  Net effect: any value that was NA in the R output ends up as NaN
        %  in a double column, exactly as if it had been NaN to begin with.
        % =====================================================================
        function T = read_r_table(filename)
        
            NA_TOKENS = {'NA','N/A','#N/A','#NA','NaN','nan','na','NULL','null','<NA>'};
        
            % --- Primary read: configure import options so R's missing tokens
            %     are recognised at parse time for every variable.
            try
                opts = detectImportOptions(filename, ...
                    'TextType', 'char', ...
                    'PreserveVariableNames', false);
                if ~isempty(opts.VariableNames)
                    opts = setvaropts(opts, opts.VariableNames, ...
                        'TreatAsMissing', NA_TOKENS);
                end
                T = readtable(filename, opts);
            catch
                % Fall back to plain readtable if detectImportOptions chokes
                % (e.g. unusual encoding); the post-pass below still cleans
                % up NA strings in any text-typed numeric columns.
                T = readtable(filename);
            end
        
            % --- Post-pass: rescue any numeric column that still arrived as
            %     text because of NA contamination during type detection.
            naLower = lower(NA_TOKENS);
            for k = 1:width(T)
                vn  = T.Properties.VariableNames{k};
                col = T{:, k};
                if ~(iscell(col) || isstring(col) || ischar(col))
                    continue;
                end
                % Normalise to a string column for inspection.
                if ischar(col)
                    strs = string(cellstr(col));
                else
                    strs = string(col);
                end
                strsTrim   = strtrim(strs);
                isMissing  = strlength(strsTrim) == 0 | ismissing(strsTrim) | ...
                             ismember(lower(strsTrim), naLower);
                numCol = str2double(strsTrim);
                numCol(isMissing) = NaN;
                % Treat as numeric only if every non-missing entry parsed
                % cleanly (str2double returns NaN on failure, so survivors of
                % the non-missing mask must all be finite-or-NaN-with-reason).
                % nonMissingParsedOK = isMissing | ~isnan(numCol);
                % if all(nonMissingParsedOK) && any(~isMissing)
                if any(isMissing)
                    T.(vn) = numCol;
                end
                % end
            end
        end

        function fig = plotEffectSizeBars(dataName, msPerLeg, ...
                mainFdr, followupFdr, ...
                effect_size_mean_grp, effect_size_mean_visit, effect_size_mean_interaction, ...
                effect_size_ci_grp, effect_size_ci_visit, effect_size_ci_interaction, ...
                msNames, n_per_ms, esThresh, esThreshLbl, esLabel, grpLabels, n_boot,...
                useBootPermData, horizontal, figTitlePrefix, followupCorrected,...
                skipMainWhenSigInt, gateSpecificityByP)
            %PLOTEFFECTSIZEBARS  3x2 dot-and-line plot of 2-way ANOVA effect sizes.
            %
            %   fig = plotEffectSizeBars(dataName, msPerLeg, ...
            %               mainFdr, followupFdr, ...
            %               effect_size_mean_grp, effect_size_mean_visit, effect_size_mean_interaction, ...
            %               effect_size_ci_grp,   effect_size_ci_visit,   effect_size_ci_interaction, ...
            %               msNames, n_per_ms, esThresh, esThreshLbl, esLabel, grpLabels, n_boot, ...
            %               useBootPermData, horizontal, figTitlePrefix)
            %
            %   Layout (3 rows x 2 cols).  Within each subplot, muscles are stacked
            %   along one axis (vertical when horizontal=true, horizontal when
            %   horizontal=false).
            %       Row 1: Group x Visit interaction effect
            %       Row 2: Group main effect       (only where interaction is n.s.)
            %       Row 3: Visit main effect       (only where interaction is n.s.)
            %       Col 1: Fast-side muscles  (indices 1            : msPerLeg)
            %       Col 2: Slow-side muscles  (indices msPerLeg+1   : 2*msPerLeg)
            %
            %   Visual encoding (per muscle, within a subplot row):
            %       *  Asterisk drawn next to (horizontal) or above (vertical) the
            %          CI segment when the MAIN 2-way ANOVA FDR is significant
            %          (mainFdr.fdr_interaction / .fdr_grp / .fdr_visit, depending
            %          on row).
            %       *  CI line + dot drawn in the row-specific COLOR when
            %          followupFdr.vsBase is significant for that muscle/row,
            %          otherwise drawn in gray (or in gray everywhere if vsBase
            %          was not provided).
            %       *  Dot is FILLED when followupFdr.vsSpeedSpecificBase is
            %          significant for that muscle/row, otherwise open
            %          (outline only).  All open if vsSpeedSpecificBase was not
            %          provided.
            %   In rows 2 and 3, muscles where mainFdr.fdr_interaction.sig is true
            %   do NOT receive a dot/line/asterisk; the text "sig inter" is written
            %   at that row instead.
            %
            %   Tick labels combine the muscle name with per-cell sample sizes:
            %       "<muscleName>  (n_OAPre, n_OAPost, n_YAPre, n_YAPost)"
            %
            %   Inputs
            %   ------
            %   dataName                       : string used in title to indicate
            %                                    what data is plotted.
            %   msPerLeg                       : scalar int, muscles per leg, OR
            %                                    the reserved string 'both' to
            %                                    plot a single column (assumes
            %                                    nMuscle = 1).
            %   mainFdr                        : struct with fields
            %                                       .fdr_interaction
            %                                       .fdr_grp
            %                                       .fdr_visit
            %                                    Each is a struct with a
            %                                    1 x nMuscles logical .sig field
            %                                    (same format as the previous
            %                                    individual fdr_* inputs).
            %   followupFdr                    : struct (possibly empty) with up to
            %                                    two fields:
            %                                       .vsBase                — vs baseline
            %                                       .vsSpeedSpecificBase  — vs speed-
            %                                                                specific baseline
            %                                    Each present field follows the
            %                                    same nested layout as mainFdr
            %                                    (.fdr_interaction / .fdr_grp /
            %                                    .fdr_visit each with a .sig
            %                                    logical vector).  Missing fields
            %                                    disable the corresponding
            %                                    visual encoding (coloring or
            %                                    filling, respectively) and add a
            %                                    note to the super-title.
            %   effect_size_mean_*             : 1 x nMuscles double, point estimate per muscle.
            %   effect_size_ci_*               : 2 x nMuscles double, [lower; upper] CI bounds.
            %   msNames                        : 1 x nMuscles string/cell of muscle labels.
            %   n_per_ms                       : 4 x nMuscles integer, sample size per
            %                                    cell, rows ordered as
            %                                    [OAPre; OAPost; YAPre; YAPost].
            %   esThresh                       : 1 x >=3 numeric, effect-size thresholds
            %                                    (esThresh(2) -> dotted, esThresh(3) -> dashed).
            %   esThreshLbl                    : cell of strings labelling esThresh entries.
            %   esLabel                        : string/char, name of the effect-size measure.
            %   grpLabels                      : 2-element cell with group names {ref, comp};
            %                                    sign convention: Interaction (+) = grpLabels{2}\Delta > grpLabels{1}\Delta;
            %                                    Group main (+)  = grpLabels{2}     > grpLabels{1}.
            %   n_boot                         : scalar int, bootstrap iterations.
            %   useBootPermData                : logical, controls legend/title labels.
            %   horizontal (optional)          : logical, default true.
            %                                      true  -> muscles on Y-axis, effect size on X-axis.
            %                                      false -> muscles on X-axis (as x-tick labels),
            %                                               effect size on Y-axis.
            %   figTitlePrefix (optional)      : string, default ''.  Prepended to
            %                                    the figure name and super-title.
            %   followupCorrected (optional)   : use corrected or
            %                                   uncorrected p-values to determine specificity significance
            %                                   default false, use
            %                                   uncorrected p-value for
            %                                   specificity becuase it's a
            %                                   follow up analysis and main
            %                                   multiple comparison problem
            %                                   is absorbed in the 1st
            %                                   level. 
            %   skipMainWhenSigInt (optional)  : should the plot skip the
            %           main effect if there is significant interaction. This is
            %           following the convention that when there is interaction, we
            %           shouldn't interpret main effect. For now for simplicity in
            %           visualization will always plot main effect regardless of
            %           interaction results. The multiple comparison always
            %           corrects for 20, 40 or 60 comparisons regardless of
            %   interaciton significance.
            %  gateSpecificityByP (optional)   : whether not the
            %       specificity test should only be performed on effects that
            %       are significant to begin with (gated), default true. If
            %       false, will show specificity results for all effects >=
            %       medium regardless of the original effect' significance.
            %       The latter approach is more effect size focused than
            %       p-value focused (we are kind of ignoring the p-value)
            %
            %   Output
            %   ------
            %   fig : handle to the created figure (full-screen).
            %
            % ---------------------------------------------------------------------
            % Defaults & validation
            % ---------------------------------------------------------------------

            if nargin < 19 || isempty(horizontal)
                horizontal = true;              % preserve previous default
            end
            if nargin < 20 || isempty(figTitlePrefix)
                figTitlePrefix = '';
            end
            if nargin < 21 || isempty(followupCorrected)
                followupCorrected = false; %default use uncorrected p-values for the follow-up since correction was already absorted in the 1st level.
            end
            if nargin < 22 || isempty(skipMainWhenSigInt)
                %if interaction is significant, should we skip main effect?
                %(conventionally this should be true, when there is
                %interaction don't interpret the main effect, for
                %simplicity here, will set to false to always plot all main
                %effect).
                skipMainWhenSigInt = false;
            end
            if nargin < 23 || isempty(gateSpecificityByP)
                % gateSpecificityByP = true; %default gate specificity to only show the resutls if the primary effect is signifiant
                %the significance of the primary effect could be altered by
                %different multiple comparison schemes, therefore, an
                %alternative is to do specificity for all >=medium effect.
                gateSpecificityByP = false;
            end

            % --- Unpack mainFdr into the variables the body uses ---
            fdr_interaction = mainFdr.fdr_interaction;
            fdr_grp         = mainFdr.fdr_grp;
            fdr_visit       = mainFdr.fdr_vis;

            % --- Detect which followup tests are available ---
            hasVsBase = isstruct(followupFdr) ...
                && isfield(followupFdr,'vsBase') ...
                && ~isempty(followupFdr.vsBase);
            hasVsSSB  = isstruct(followupFdr) ...
                && isfield(followupFdr,'vsSpeedSpecificBase') ...
                && ~isempty(followupFdr.vsSpeedSpecificBase);

            if gateSpecificityByP
                if followupCorrected
                    followup_sig_field = 'sig_correctedPassedGate';
                else
                    followup_sig_field = 'sig_rawPassedGate';
                end
            else
                if followupCorrected
                    followup_sig_field = 'p_adj';
                else
                    followup_sig_field = 'p_raw';
                end
                midEfThre = esThresh(2); %esThresh is in small, med, large
            end

            if ischar(msPerLeg) && strcmpi(msPerLeg,'both')
                % reserved character to indicate plotting both legs together
                totalLegs = 1;
                msPerLeg  = 1;
                nMuscles  = 1;
                legNames  = {'Both'};
            else
                totalLegs = 2;
                nMuscles  = 2 * msPerLeg;
                legNames  = {'Fast', 'Slow'};
            end

            assert(numel(msNames) == nMuscles, ...
                'msNames must have 2*msPerLeg = %d elements.', nMuscles);
            assert(isequal(size(n_per_ms), [4 nMuscles]), ...
                'n_per_ms must be 4x%d (rows = OAPre, OAPost, YAPre, YAPost).', nMuscles);
            assert(numel(effect_size_mean_interaction) == nMuscles && ...
                   numel(effect_size_mean_grp)         == nMuscles && ...
                   numel(effect_size_mean_visit)       == nMuscles, ...
                'All effect_size_mean_* arrays must have %d elements.', nMuscles);
            assert(isequal(size(effect_size_ci_interaction), [2 nMuscles]) && ...
                   isequal(size(effect_size_ci_grp),         [2 nMuscles]) && ...
                   isequal(size(effect_size_ci_visit),       [2 nMuscles]), ...
                'All effect_size_ci_* arrays must be 2x%d.', nMuscles);

            rowNames = {'Interaction (Group x Visit)', ...
                        'Group main effect', ...
                        'Visit main effect'};

            largEfColor = [0.85 0.15 0.15];
            medEfColor = [0.55 0.20 0.65];

            ciLineColor    = [0.25 0.25 0.25];
            nonSigEdgeCol  = [0.30 0.30 0.30];
            markerSize     = 9;

            % Centralized font sizes -- always Arial 12
            fs.tick     = 12;
            fs.axlbl    = 12;
            fs.title    = 12;
            fs.thresh   = 12;
            fs.siginter = 12;
            fs.legend   = 12;
            fs.sgtitle  = 12;
            fs.asterisk = 12;
            fs.fontName = 'Arial';

            % Pack per-row data so we can loop cleanly, for main effect
            % always use corrected
            R(1).mean    = effect_size_mean_interaction(:).';
            R(1).ci      = effect_size_ci_interaction;
            R(1).gateInt = false;                    % row 1 IS the interaction (always not gated)
            %for interaction, the 2 lines below should give the same
            %results, bc gate always passes.
            % R(1).mainSig = fdr_interaction.sig_correctedPassedGate(:).' == true;
            R(1).mainSig = fdr_interaction.p_adj(:).'  < utils.autoStudyConst.alpha_val;
            
            R(2).mean    = effect_size_mean_grp(:).';
            R(2).ci      = effect_size_ci_grp;
            if skipMainWhenSigInt
                %flag set to skip main when interaction is significant, set this variable to be gated on interaction
                R(2).gateInt = true;
                %check significance by using the gate passing and
                %significance value
                R(2).mainSig = fdr_grp.sig_correctedPassedGate(:).'  == true;
            else
                R(2).gateInt = false;
                %check significance using the corrected p-value only
                R(2).mainSig = fdr_grp.p_adj(:).'  < utils.autoStudyConst.alpha_val;
            end

            R(3).mean    = effect_size_mean_visit(:).';
            R(3).ci      = effect_size_ci_visit;
            if skipMainWhenSigInt
                R(3).gateInt = true;
                R(3).mainSig = fdr_visit.sig_correctedPassedGate(:).' == true;
            else
                R(3).gateInt = false;
                R(3).mainSig = fdr_visit.p_adj(:).'  < utils.autoStudyConst.alpha_val;
            end

            % specificity vsBase sig per row (add a diamond if sig)
            if hasVsBase %there is nan, handle it by first coindg == to true which converts results to logical with0/1 only
                %OPT1. only check specificity if the effect was significant
                %(gated on significance).
                if gateSpecificityByP
                    R(1).vsBaseSig = followupFdr.vsBase.fdr_interaction.(followup_sig_field)(:).' == true;
                    R(2).vsBaseSig = followupFdr.vsBase.fdr_grp.(followup_sig_field)(:).' == true;
                    R(3).vsBaseSig = followupFdr.vsBase.fdr_vis.(followup_sig_field)(:).' == true;
                else
                    %OPT2. no gating, check specifity (find p < 0.05) for everything that has
                    %>=medium effect size
                    R(1).vsBaseSig = followupFdr.vsBase.fdr_interaction.(followup_sig_field)(:).' < utils.autoStudyConst.alpha_val ...
                        & abs(R(1).mean) >= midEfThre;
                    R(2).vsBaseSig = followupFdr.vsBase.fdr_grp.(followup_sig_field)(:).' < utils.autoStudyConst.alpha_val ...
                        & abs(R(2).mean) >= midEfThre;
                    R(3).vsBaseSig = followupFdr.vsBase.fdr_vis.(followup_sig_field)(:).' < utils.autoStudyConst.alpha_val ...
                        & abs(R(3).mean) >= midEfThre;
                end
                
            else
                for r = 1:3
                    R(r).vsBaseSig = false(1, nMuscles);
                end
            end

            % specificityvsSpeedSpecificBase sig per row (add a * if sig),
            % this is the key specificity we care about
            if hasVsSSB
                if gateSpecificityByP
                    %OPT1. only check specificity if the effect was significant
                    %(gated on significance).
                    R(1).vsSSBSig = followupFdr.vsSpeedSpecificBase.fdr_interaction.(followup_sig_field)(:).' == true;
                    R(2).vsSSBSig = followupFdr.vsSpeedSpecificBase.fdr_grp.(followup_sig_field)(:).' == true;
                    R(3).vsSSBSig = followupFdr.vsSpeedSpecificBase.fdr_vis.(followup_sig_field)(:).' == true;
                else
                    %OPT2. no gating, check specifity (find p < 0.05) for everything that has
                    %>=medium effect size
                    R(1).vsSSBSig = followupFdr.vsSpeedSpecificBase.fdr_interaction.(followup_sig_field)(:).' < utils.autoStudyConst.alpha_val ...
                        & abs(R(1).mean) >= midEfThre;
                    R(2).vsSSBSig = followupFdr.vsSpeedSpecificBase.fdr_grp.(followup_sig_field)(:).' < utils.autoStudyConst.alpha_val ...
                        & abs(R(2).mean) >= midEfThre;
                    R(3).vsSSBSig = followupFdr.vsSpeedSpecificBase.fdr_vis.(followup_sig_field)(:).' < utils.autoStudyConst.alpha_val ...
                        & abs(R(3).mean) >= midEfThre;
                end
            else
                for r = 1:3
                    R(r).vsSSBSig = false(1, nMuscles);
                end
            end

            interactionSig = R(1).mainSig;    % used to gate rows 2 & 3

            % ---------------------------------------------------------------------
            % Figure (full screen)
            % ---------------------------------------------------------------------
            fig = figure('Name',[figTitlePrefix ' ' dataName ' 2-way ANOVA Effect Sizes'], 'Color','w');

            % Threshold handles captured from the real plots (for legend)
            hThresh1 = [];
            hThresh2 = [];
            hThresh3 = [];

            % Collect axes handles for post-hoc sizing, linking, and limit popup
            axHandles = gobjects(3, totalLegs);

            for r = 1:3
                for legs = 1:totalLegs
                    mIdx = (1:msPerLeg) + (legs-1)*msPerLeg;

                    ax = subplot(3, totalLegs, (r-1)*totalLegs + legs);
                    axHandles(r, legs) = ax;
                    hold(ax,'on');

                    esMean    = R(r).mean(mIdx);
                    esLo      = R(r).ci(1, mIdx);
                    esHi      = R(r).ci(2, mIdx);
                    mainSig   = R(r).mainSig(mIdx);
                    vsBaseSig = R(r).vsBaseSig(mIdx);
                    vsSSBSig  = R(r).vsSSBSig(mIdx);
                    intMsk    = interactionSig(mIdx);

                    % Which muscles to draw?
                    if R(r).gateInt %if this variable is gated on interaction result, will only draw it if there is no interaction. 
                        drawMask = ~intMsk;          % skip where interaction is sig
                    else %otherwise (flag set to false no skip, or not gate int, draw all)
                        drawMask = true(1, msPerLeg);
                    end

                    % --- Draw CI line + dot per muscle ---
                    for k = find(drawMask)
                        %color based on effect size observed, red for big,
                        %purple for medrium to large.
                        if abs(esMean(k)) >= esThresh(3) %>= large
                            lineCol = largEfColor;
                            edgeCol = largEfColor * 0.6;
                            faceCol = largEfColor;
                        elseif abs(esMean(k)) >= esThresh(2) % >= medium but < large
                            lineCol = medEfColor;
                            edgeCol = medEfColor * 0.6;
                            faceCol = medEfColor;
                        else %others, use black
                            lineCol = ciLineColor;
                            edgeCol = nonSigEdgeCol;
                            faceCol = nonSigEdgeCol;
                        end

                        %Fill if p significant
                        if mainSig(k)
                            markerFace = faceCol;
                        else
                            markerFace = 'none';
                        end

                        % CI line
                        if horizontal
                            plot(ax, [esLo(k) esHi(k)], [k k], '-', ...
                                'Color', lineCol, 'LineWidth', 1.6);
                        else
                            plot(ax, [k k], [esLo(k) esHi(k)], '-', ...
                                'Color', lineCol, 'LineWidth', 1.6);
                        end

                        % Dot
                        if horizontal
                            xD = esMean(k); yD = k;
                        else
                            xD = k;         yD = esMean(k);
                        end
                        plot(ax, xD, yD, 'o', ...
                            'MarkerSize', markerSize, ...
                            'MarkerFaceColor', markerFace, ...
                            'MarkerEdgeColor', edgeCol, ...
                            'LineStyle','none', 'LineWidth', 1.0);
                    end

                    % --- "sig inter" placeholders for gated rows ---
                    if R(r).gateInt && any(intMsk)
                        if horizontal
                            sigInterTxt = 'sig inter';
                        else
                            sigInterTxt = {'sig'; 'inter'};   % two lines in vertical mode
                        end
                        for k = find(intMsk)
                            if horizontal
                                tx = 0; ty = k;
                            else
                                tx = k; ty = 0;
                            end
                            text(ax, tx, ty, sigInterTxt, ...
                                'HorizontalAlignment','center', ...
                                'VerticalAlignment','middle', ...
                                'FontSize', fs.siginter, ...
                                'FontName', fs.fontName, ...
                                'FontWeight','bold', 'FontAngle','italic', ...
                                'Color',[0.35 0.35 0.35]);
                        end
                    end

                    % --- Reference lines (effect-size thresholds) ---
                    if horizontal
                        xline(ax, 0, 'k-', 'LineWidth',0.8);
                        if numel(esThresh) >= 1
                            h1 = xline(ax,  esThresh(1), 'k-.',  'LineWidth',1.1);
                                  xline(ax, -esThresh(1), 'k-.',  'LineWidth',1.1);
                            if r == 1 && legs == 1 && isempty(hThresh1)
                                hThresh1 = h1;
                            end
                        end
                        if numel(esThresh) >= 2
                            h2 = xline(ax,  esThresh(2), 'k:',  'LineWidth',1.1);
                                  xline(ax, -esThresh(2), 'k:',  'LineWidth',1.1);
                            if r == 1 && legs == 1 && isempty(hThresh2)
                                hThresh2 = h2;
                            end
                        end
                        if numel(esThresh) >= 3
                            h3 = xline(ax,  esThresh(3), 'k--', 'LineWidth',1.1);
                                  xline(ax, -esThresh(3), 'k--', 'LineWidth',1.1);
                            if r == 1 && legs == 1 && isempty(hThresh3)
                                hThresh3 = h3;
                            end
                        end
                    else
                        yline(ax, 0, 'k-', 'LineWidth',0.8);
                        if numel(esThresh) >= 1
                            h1 = yline(ax,  esThresh(1), 'k-.',  'LineWidth',1.1);
                                  yline(ax, -esThresh(1), 'k-.',  'LineWidth',1.1);
                            if r == 1 && legs == 1 && isempty(hThresh1)
                                hThresh1 = h1;
                            end
                        end
                        if numel(esThresh) >= 2
                            h2 = yline(ax,  esThresh(2), 'k:',  'LineWidth',1.1);
                                  yline(ax, -esThresh(2), 'k:',  'LineWidth',1.1);
                            if r == 1 && legs == 1 && isempty(hThresh2)
                                hThresh2 = h2;
                            end
                        end
                        if numel(esThresh) >= 3
                            h3 = yline(ax,  esThresh(3), 'k--', 'LineWidth',1.1);
                                  yline(ax, -esThresh(3), 'k--', 'LineWidth',1.1);
                            if r == 1 && legs == 1 && isempty(hThresh3)
                                hThresh3 = h3;
                            end
                        end
                    end

                    % --- Tick labels: "muscleName (n_OAPre, n_OAPost, n_YAPre, n_YAPost)" ---
                    tickLbls = cell(1, msPerLeg);
                    for k = 1:msPerLeg
                        m = mIdx(k);
                        tickLbls{k} = sprintf('%s  (%d, %d, %d, %d)', ...
                            char(string(msNames(m))), ...
                            n_per_ms(1,m), n_per_ms(2,m), n_per_ms(3,m), n_per_ms(4,m));
                    end

                    % --- Axis cosmetics ---
                    if horizontal
                        ylim(ax, [0.5, msPerLeg + 0.5]);
                        yticks(ax, 1:msPerLeg);
                        yticklabels(ax, tickLbls);
                        ax.YDir = 'reverse';
                        xlabel(ax, char(esLabel), 'FontSize', fs.axlbl, 'FontName', fs.fontName);
                    else
                        xlim(ax, [0.5, msPerLeg + 0.5]);
                        xticks(ax, 1:msPerLeg);
                        xticklabels(ax, tickLbls);
                        xtickangle(ax, 30);
                        ylabel(ax, char(esLabel), 'FontSize', fs.axlbl, 'FontName', fs.fontName);
                    end
                    ax.FontSize = fs.tick;
                    ax.FontName = fs.fontName;
                    title(ax, sprintf('%s leg \x2014 %s', legNames{legs}, rowNames{r}), ...
                          'FontSize', fs.title, 'FontWeight','bold', 'FontName', fs.fontName);
                    box(ax,'on');

                    % --- Asterisks at axis edge (deferred: limits are stable here) ---
                    %do all the muscles per leg at the same time
                    %* = SSbase signfiicant; diamond = vsBase significant
                    % Horizontal: * aligned to right edge of x-axis, y = muscle row.
                    % Vertical:   * aligned to top  edge of y-axis, x = muscle col.
                        if horizontal
                            axEdge = ax.XLim(2);
                            for k = find(drawMask & vsSSBSig)
                                text(ax, axEdge, k, '<', ...
                                    'FontSize', fs.asterisk, 'FontWeight','bold', ...
                                    'FontName', fs.fontName, ...
                                    'HorizontalAlignment','left', ...
                                    'VerticalAlignment','middle', ...
                                    'Color','k', 'Clipping','off');
                            end
                            for k = find(drawMask & vsBaseSig)
                                text(ax, axEdge*1.05, k, '+', ...
                                    'FontSize', fs.asterisk, 'FontWeight','bold', ...
                                    'FontName', fs.fontName, ...
                                    'HorizontalAlignment','left', ...
                                    'VerticalAlignment','middle', ...
                                    'Color','k', 'Clipping','off');
                            end
                        else
                            axEdge = ax.YLim(2);
                            for k = find(drawMask & vsSSBSig)
                                text(ax, k, axEdge, '<', ...
                                    'FontSize', fs.asterisk, 'FontWeight','bold', ...
                                    'FontName', fs.fontName, ...
                                    'HorizontalAlignment','center', ...
                                    'VerticalAlignment','bottom', ...
                                    'Color','k', 'Clipping','off');
                            end
                            for k = find(drawMask & vsBaseSig)
                                text(ax, k, axEdge*1.05, '+', ...
                                    'FontSize', fs.asterisk, 'FontWeight','bold', ...
                                    'FontName', fs.fontName, ...
                                    'HorizontalAlignment','center', ...
                                    'VerticalAlignment','bottom', ...
                                    'Color','k', 'Clipping','off');
                            end
                        end

                    hold(ax,'off');
                end
            end

            % ---------------------------------------------------------------------
            % Legend (single, on the row-1 col-1 subplot, built from proxy handles
            % so all four dot styles are shown regardless of what appears in data)
            % ---------------------------------------------------------------------
            legAx = subplot(3, totalLegs, 1);
            hold(legAx, 'on');

            % Four dot-style proxies (NaN data => no visible point, but legend uses style)
            hLegOpenGray  = plot(legAx, NaN, NaN, 'o', 'MarkerSize', markerSize, ...
                'MarkerFaceColor','none', 'MarkerEdgeColor', nonSigEdgeCol, ...
                'LineStyle','none', 'LineWidth', 1.0);
            hLegFillGray  = plot(legAx, NaN, NaN, 'o', 'MarkerSize', markerSize, ...
                'MarkerFaceColor', nonSigEdgeCol, 'MarkerEdgeColor', nonSigEdgeCol, ...
                'LineStyle','none', 'LineWidth', 1.0);
            hLargeEffFillColor = plot(legAx, NaN, NaN, 'o', 'MarkerSize', markerSize, ...
                'MarkerFaceColor', largEfColor, 'MarkerEdgeColor', largEfColor*0.6, ...
                'LineStyle','none', 'LineWidth', 1.0);
            hMidEffFillColor = plot(legAx, NaN, NaN, 'o', 'MarkerSize', markerSize, ...
                'MarkerFaceColor', medEfColor, 'MarkerEdgeColor', medEfColor*0.6, ...
                'LineStyle','none', 'LineWidth', 1.0);
            
            % Asterisk proxy
            hLegAst = plot(legAx, NaN, NaN, 'k<', ...
                'MarkerSize', 12, 'LineStyle','none', 'LineWidth', 1.5);
            hLegDiam = plot(legAx, NaN, NaN, 'k+', ...
                'MarkerSize', 12, 'LineStyle','none', 'LineWidth', 1.5);

            % CI line proxy (gray; colored variant is implied by the colored dot)
            hLegLine = plot(legAx, NaN, NaN, '-', 'Color', ciLineColor, 'LineWidth', 1.6);

            if useBootPermData
                ciLabel = sprintf('95%% bootstrap CI (n_{boot} = %d)', n_boot);
            else
                ciLabel = '95% observed CI';
            end

            % Build legend entries.  Adapt labels if a followup test wasn't run.
            if hasVsBase
                diamLabel = 'Sig specificity vs base';
            else
                diamLabel = '(specificity vs base not tested)';
            end
            if hasVsSSB
                astLabel  = 'Sig specificity vs speed-spec base';
            else
                astLabel  = '(specificity vs speed-spec base not tested)';
            end
            %TODO: update accordingly to show med, large, small effect,
            %solid = sig, s = sig vs speed-specific base
            legHandles = [hLegOpenGray, hLegFillGray, hLargeEffFillColor,...
                hMidEffFillColor, ...
                          hLegAst, hLegDiam, hLegLine];
            legLabels  = {'n.s. (both followups)', ...
                          'Sig in main test', ...
                          'Large Effect', ...
                          'Mid to Large Effect', ...
                          astLabel, diamLabel, ...
                          ciLabel};

            % Threshold lines (use real handles captured earlier)
            if ~isempty(hThresh1) && numel(esThreshLbl) >= 1 && ~isempty(esThreshLbl{1})
                legHandles(end+1) = hThresh1;
                legLabels{end+1}  = char(string(esThreshLbl{1}));
            end
            if ~isempty(hThresh2) && numel(esThreshLbl) >= 2 && ~isempty(esThreshLbl{2})
                legHandles(end+1) = hThresh2;
                legLabels{end+1}  = char(string(esThreshLbl{2}));
            end
            if ~isempty(hThresh3) && numel(esThreshLbl) >= 3 && ~isempty(esThreshLbl{3})
                legHandles(end+1) = hThresh3;
                legLabels{end+1}  = char(string(esThreshLbl{3}));
            end

            legend(legAx, legHandles, legLabels, ...
                'Location','best', 'FontSize', fs.legend, 'Box','on', ...
                'FontName', fs.fontName, 'NumColumns', 5);

            % ---------------------------------------------------------------------
            % Super-title (sign conventions + encoding key + missing-followup notes)
            % ---------------------------------------------------------------------
            if useBootPermData
                permLabel = sprintf('permutation p (n_{boot} = %d)', n_boot);
            else
                permLabel = 'observed p';
            end

            if ~hasVsBase
                extraNotes = 'specificity vs baseline not performed';
            else
                extraNotes = '+ = sig vs baseline';
            end
            if ~hasVsSSB
                extraNotes = [extraNotes, '   |   specificity vs speed specific baseline not performed'];
            else
                extraNotes = [extraNotes, '   |   < is sig vs speed-specific baseline'];
            end

            sgtitle(sprintf([ ...
                '2-way ANOVA Effect Sizes (%s %s %s)\n' ...
                'Sign convention:  Interaction (+) = %s\\Delta > %s\\Delta   |   ' ...
                'Group (+) = %s > %s   |   Visit (+) = Post > Pre\n' ...
                'Filled = sig in main test (FDR %s)   |   ' ...
                '%s\n' ...
                'Main effects shown only where interaction is n.s.   |   ' ...
                'Tick labels: muscle (n_{OAPre}, n_{OAPost}, n_{YAPre}, n_{YAPost})'], ...
                figTitlePrefix, dataName, char(esLabel), ...
                grpLabels{2}, grpLabels{1}, grpLabels{2}, grpLabels{1}, ...
                permLabel, extraNotes), ...
                'FontSize', fs.sgtitle, 'FontWeight','bold', 'FontName', fs.fontName);

            % -----------------------------------------------------------------
            % Link axes: per row when horizontal (share xlim), per column when
            % vertical (share ylim).  linkaxes needs >=2 axes.
            % -----------------------------------------------------------------
            if horizontal && totalLegs > 1
                for r = 1:3
                    linkaxes(axHandles(r, :), 'x');
                end
            elseif ~horizontal
                for c = 1:totalLegs
                    linkaxes(axHandles(:, c), 'y');
                end
            end

            % -----------------------------------------------------------------
            % Set exact subplot sizes: each subplot exactly 3 inches wide,
            % all subplots the same height.
            % -----------------------------------------------------------------
            subW_in  = 3.0;          % exact subplot width (inches)
            subH_in  = 2.4;          % exact subplot height (inches) — same for all subplots
            leftMarg = 2.0;          % left margin — generous for muscle-name tick labels
            rightMarg = 0.7;
            hGap     = 0.6;          % horizontal gap between columns
            vGap     = 0.5;          % vertical gap between rows
            if horizontal
                topMarg = 1.5;       % space for sgtitle
                botMarg = 0.6;
            else
                topMarg = 1.5;
                botMarg = 1.6;       % extra height for rotated x-tick labels
            end
            figW = leftMarg  + totalLegs * subW_in + (totalLegs - 1) * hGap + rightMarg;
            figH = topMarg   + 3 * subH_in         + 2 * vGap               + botMarg;

            set(fig, 'Units','inches', 'Position',[1 1 figW figH]);
            for r = 1:3
                for c = 1:totalLegs
                    xLeft = leftMarg + (c - 1) * (subW_in + hGap);
                    yBot  = figH - topMarg - r * subH_in - (r - 1) * vGap;
                    set(axHandles(r, c), 'Units','inches', ...
                        'Position',[xLeft, yBot, subW_in, subH_in]);
                end
            end

            % -----------------------------------------------------------------
            % Popup: let user specify axis limits.
            %   horizontal = true  → xlim per row    (3 prompts)
            %   horizontal = false → ylim per column (totalLegs prompts)
            % Enter two numbers separated by a space, e.g.  -0.5  1.2
            % -----------------------------------------------------------------
            drawnow;
            if horizontal
                prompts = cell(3, 1);
                defVals = cell(3, 1);
                for r = 1:3
                    xl = xlim(axHandles(r, 1));
                    prompts{r} = sprintf('Row %d  —  %s\nxlim  [min  max]  (space-separated):', ...
                                         r, rowNames{r});
                    defVals{r} = sprintf('%.4f  %.4f', xl(1), xl(2));
                end
                % answer = inputdlg(prompts, 'Set x-axis limits per row', [1 65], defVals);
                % if ~isempty(answer)
                    for r = 1:3
                        vals = str2num(defVals{r});%answer{r}); %#ok<ST2NM>
                        if numel(vals) == 2
                            % linkaxes propagates the change to all columns in this row
                            xlim(axHandles(r, 1), vals);
                        end
                    end
                % end
            else
                prompts = cell(totalLegs, 1);
                defVals = cell(totalLegs, 1);
                for c = 1:totalLegs
                    yl = ylim(axHandles(1, c));
                    prompts{c} = sprintf('Column %d  —  %s leg\nylim  [min  max]  (space-separated):', ...
                                          c, legNames{c});
                    defVals{c} = sprintf('%.4f  %.4f', yl(1), yl(2));
                end
                % answer = inputdlg(prompts, 'Set y-axis limits per column', [1 65], defVals);
                % if ~isempty(answer)
                    for c = 1:totalLegs
                        vals = str2num(defVals{r}); %answer{c}); %#ok<ST2NM>
                        if numel(vals) == 2
                            % linkaxes propagates the change to all rows in this column
                            ylim(axHandles(1, c), vals);
                        end
                    end
                % end
            end
        end

        function fig = plotBetaBars(dataName, msPerLeg, ...
                mainFdr, followupFdr, ...
                beta_mean_grp, beta_mean_visit, beta_mean_interaction, ...
                beta_ci_grp, beta_ci_visit, beta_ci_interaction, ...
                msNames, n_per_ms, valueLabel, grpLabels, n_boot, ...
                useBootPermData, horizontal, figTitlePrefix, followupCorrected, ...
                skipMainWhenSigInt, gateSpecificityByP)
            %PLOTBETABARS  3x2 dot-and-line plot of 2-way mixed-ANOVA fixed-effect
            %coefficients (betas) with confidence intervals. This is the beta
            %analog of PLOTEFFECTSIZEBARS: it reuses the same 3x2 layout,
            %significance encoding, specificity markers, interaction gating, and
            %sizing, but plots the raw fixed-effect coefficient (which is signed
            %and response-scale dependent) instead of a partial effect size, and
            %therefore draws NO small/medium/large reference lines and does NOT
            %colour markers by magnitude tier (a fixed magnitude threshold is not
            %meaningful across response scales).
            %
            %   Layout (3 rows x 2 cols). Within each subplot, muscles are stacked
            %   along one axis (vertical when horizontal=true, horizontal when
            %   horizontal=false).
            %       Row 1: Group x Visit interaction beta
            %       Row 2: Group main-effect beta   (gated by interaction only if
            %                                         skipMainWhenSigInt=true)
            %       Row 3: Visit main-effect beta    (same gating)
            %       Col 1: Fast-side muscles (indices 1          : msPerLeg)
            %       Col 2: Slow-side muscles (indices msPerLeg+1 : 2*msPerLeg)
            %
            %   Visual encoding (per muscle, within a subplot row):
            %       * Marker is FILLED (accent colour) when the MAIN 2-way ANOVA
            %         FDR is significant for that term/row (mainFdr.fdr_interaction
            %         / .fdr_grp / .fdr_vis), OPEN grey otherwise. The CI line
            %         follows the same colour. NOTE: this differs from
            %         plotEffectSizeBars, where fill encodes main-test significance
            %         and COLOUR encodes effect-size magnitude tier; betas have no
            %         magnitude tier, so colour here encodes significance only.
            %       * '+' next to the CI segment marks a significant specificity
            %         contrast vs baseline (followupFdr.vsBase).
            %       * '<' next to the CI segment marks a significant specificity
            %         contrast vs the speed-specific baseline
            %         (followupFdr.vsSpeedSpecificBase) -- the key specificity.
            %   In rows 2/3, when skipMainWhenSigInt=true, muscles whose
            %   interaction is significant get the text "sig inter" instead of a
            %   marker.
            %
            %   Tick labels combine the muscle name with per-cell sample sizes:
            %       "<muscleName>  (n_OAPre, n_OAPost, n_YAPre, n_YAPost)"
            %
            % [OUTPUT]
            %   - fig: handle to the created figure (sized in inches).
            % [INPUT]
            %   - dataName: string used in the title to indicate what data is
            %        plotted.
            %   - msPerLeg: scalar int, muscles per leg, OR the reserved string
            %        'both' to plot a single column (assumes nMuscle = 1).
            %   - mainFdr: struct with fields .fdr_interaction, .fdr_grp, .fdr_vis;
            %        each a struct carrying a 1 x nMuscles .p_adj vector (and, when
            %        skipMainWhenSigInt=true, a logical .sig_correctedPassedGate
            %        vector). Same format as plotEffectSizeBars.
            %   - followupFdr: struct (possibly empty) with up to two fields,
            %        .vsBase and .vsSpeedSpecificBase, each following the same
            %        nested layout as mainFdr (.fdr_interaction / .fdr_grp /
            %        .fdr_vis). Missing fields disable the corresponding marker and
            %        add a note to the super-title.
            %   - beta_mean_grp, beta_mean_visit, beta_mean_interaction: 1 x
            %        nMuscles double, coefficient point estimate per muscle for the
            %        group main, visit main, and interaction term respectively.
            %   - beta_ci_grp, beta_ci_visit, beta_ci_interaction: 2 x nMuscles
            %        double, [lower; upper] CI bounds per term.
            %   - msNames: 1 x nMuscles string/cell of muscle labels.
            %   - n_per_ms: 4 x nMuscles integer, per-cell sample size, rows
            %        ordered [OAPre; OAPost; YAPre; YAPost].
            %   - valueLabel: OPTIONAL, DEFAULT '\beta'. String used for the
            %        effect axis label (e.g. '\beta (interaction contrast)').
            %   - grpLabels: 2-element cell {ref, comp}; sign convention:
            %        Interaction (+) = grpLabels{2}\Delta > grpLabels{1}\Delta;
            %        Group main (+) = grpLabels{2} > grpLabels{1}.
            %   - n_boot: scalar int, bootstrap iterations (label only).
            %   - useBootPermData: logical, controls legend/title labels
            %        (bootstrap/permutation vs observed).
            %   - horizontal: OPTIONAL, DEFAULT true. true -> muscles on Y-axis,
            %        beta on X-axis; false -> muscles on X-axis, beta on Y-axis.
            %   - figTitlePrefix: OPTIONAL, DEFAULT ''. Prepended to figure name
            %        and super-title.
            %   - followupCorrected: OPTIONAL, DEFAULT false. Use corrected
            %        (p_adj) vs uncorrected (p_raw) follow-up p-values for
            %        specificity significance. Uncorrected is the default because
            %        the follow-up multiplicity is absorbed at the first level.
            %   - skipMainWhenSigInt: OPTIONAL, DEFAULT false. If true, main-effect
            %        rows are hidden for muscles whose interaction is significant
            %        (conventional "don't interpret main effects under a
            %        significant interaction"); default false plots all rows.
            %   - gateSpecificityByP: OPTIONAL, DEFAULT false. If true, specificity
            %        markers are shown only for terms significant in the main test
            %        (uses the .sig_*PassedGate field). If false, markers are shown
            %        wherever the specificity p < alpha. NOTE: unlike
            %        plotEffectSizeBars, the ungated path here applies NO
            %        effect-size-magnitude gate (betas have no magnitude tier), so
            %        every term with a significant specificity p is marked.
            %
            % Examples:
            %   fig = emgAnalysis.aiUtils.plotBetaBars('coef x1react', 10, ...
            %           mainFdr, followupFdr, ...
            %           b_grp, b_vis, b_int, ci_grp, ci_vis, ci_int, ...
            %           msNames, n_per_ms, '\beta', {'YA','OA'}, 2000, ...
            %           true, true, '', false, false, false);
            %
            % See also: emgAnalysis.aiUtils.plotEffectSizeBars,
            %   emgAnalysis.aiUtils.getEMGNormStats_fromR

            % $Author: Shuqi Liu $	$Date: 2026/07/21 $	$Revision: 0.1 $
            % Copyright: Sensorimotor Learning Laboratory 2026

            % ---------------------------------------------------------------------
            % Defaults & validation
            % ---------------------------------------------------------------------
            if nargin < 13 || isempty(valueLabel)
                valueLabel = '\beta';
            end
            if nargin < 17 || isempty(horizontal)
                horizontal = true;              % preserve plotEffectSizeBars default
            end
            if nargin < 18 || isempty(figTitlePrefix)
                figTitlePrefix = '';
            end
            if nargin < 19 || isempty(followupCorrected)
                followupCorrected = false;      % follow-up correction absorbed at 1st level
            end
            if nargin < 20 || isempty(skipMainWhenSigInt)
                skipMainWhenSigInt = false;     % plot all main effects by default
            end
            if nargin < 21 || isempty(gateSpecificityByP)
                gateSpecificityByP = false;     % check specificity for all terms
            end

            % --- Unpack mainFdr into the variables the body uses ---
            fdr_interaction = mainFdr.fdr_interaction;
            fdr_grp         = mainFdr.fdr_grp;
            fdr_visit       = mainFdr.fdr_vis;

            % --- Detect which followup tests are available ---
            hasVsBase = isstruct(followupFdr) ...
                && isfield(followupFdr,'vsBase') ...
                && ~isempty(followupFdr.vsBase);
            hasVsSSB  = isstruct(followupFdr) ...
                && isfield(followupFdr,'vsSpeedSpecificBase') ...
                && ~isempty(followupFdr.vsSpeedSpecificBase);

            % Which follow-up field encodes specificity significance.
            % Unlike plotEffectSizeBars there is NO magnitude gate in the
            % ungated branch (betas have no small/med/large scale), so the
            % ungated path marks every term whose specificity p < alpha.
            if gateSpecificityByP
                if followupCorrected
                    followup_sig_field = 'sig_correctedPassedGate';
                else
                    followup_sig_field = 'sig_rawPassedGate';
                end
            else
                if followupCorrected
                    followup_sig_field = 'p_adj';
                else
                    followup_sig_field = 'p_raw';
                end
            end

            if ischar(msPerLeg) && strcmpi(msPerLeg,'both')
                % reserved character to indicate plotting both legs together
                totalLegs = 1;
                msPerLeg  = 1;
                nMuscles  = 1;
                legNames  = {'Both'};
            else
                totalLegs = 2;
                nMuscles  = 2 * msPerLeg;
                legNames  = {'Fast', 'Slow'};
            end

            assert(numel(msNames) == nMuscles, ...
                'msNames must have 2*msPerLeg = %d elements.', nMuscles);
            assert(isequal(size(n_per_ms), [4 nMuscles]), ...
                'n_per_ms must be 4x%d (rows = OAPre, OAPost, YAPre, YAPost).', nMuscles);
            assert(numel(beta_mean_interaction) == nMuscles && ...
                   numel(beta_mean_grp)         == nMuscles && ...
                   numel(beta_mean_visit)       == nMuscles, ...
                'All beta_mean_* arrays must have %d elements.', nMuscles);
            assert(isequal(size(beta_ci_interaction), [2 nMuscles]) && ...
                   isequal(size(beta_ci_grp),         [2 nMuscles]) && ...
                   isequal(size(beta_ci_visit),       [2 nMuscles]), ...
                'All beta_ci_* arrays must be 2x%d.', nMuscles);

            rowNames = {'Interaction (Group x Visit)', ...
                        'Group main effect', ...
                        'Visit main effect'};

            % Significance-only colour encoding (no magnitude tiers for betas).
            sigColor       = [0.20 0.45 0.70];   % filled/coloured when main-test sig
            ciLineColor    = [0.25 0.25 0.25];   % CI line when not significant
            nonSigEdgeCol  = [0.30 0.30 0.30];   % open-marker edge when not significant
            markerSize     = 9;

            % Centralized font sizes -- always Arial 12
            fs.tick     = 12;
            fs.axlbl    = 12;
            fs.title    = 12;
            fs.siginter = 12;
            fs.legend   = 12;
            fs.sgtitle  = 12;
            fs.asterisk = 12;
            fs.fontName = 'Arial';

            % Pack per-row data so we can loop cleanly.
            R(1).mean    = beta_mean_interaction(:).';
            R(1).ci      = beta_ci_interaction;
            R(1).gateInt = false;                     % row 1 IS the interaction
            R(1).mainSig = fdr_interaction.p_adj(:).' < utils.autoStudyConst.alpha_val;

            R(2).mean    = beta_mean_grp(:).';
            R(2).ci      = beta_ci_grp;
            if skipMainWhenSigInt
                R(2).gateInt = true;
                R(2).mainSig = fdr_grp.sig_correctedPassedGate(:).' == true;
            else
                R(2).gateInt = false;
                R(2).mainSig = fdr_grp.p_adj(:).' < utils.autoStudyConst.alpha_val;
            end

            R(3).mean    = beta_mean_visit(:).';
            R(3).ci      = beta_ci_visit;
            if skipMainWhenSigInt
                R(3).gateInt = true;
                R(3).mainSig = fdr_visit.sig_correctedPassedGate(:).' == true;
            else
                R(3).gateInt = false;
                R(3).mainSig = fdr_visit.p_adj(:).' < utils.autoStudyConst.alpha_val;
            end

            % specificity vsBase sig per row ('+' marker)
            if hasVsBase
                if gateSpecificityByP
                    R(1).vsBaseSig = followupFdr.vsBase.fdr_interaction.(followup_sig_field)(:).' == true;
                    R(2).vsBaseSig = followupFdr.vsBase.fdr_grp.(followup_sig_field)(:).' == true;
                    R(3).vsBaseSig = followupFdr.vsBase.fdr_vis.(followup_sig_field)(:).' == true;
                else
                    R(1).vsBaseSig = followupFdr.vsBase.fdr_interaction.(followup_sig_field)(:).' < utils.autoStudyConst.alpha_val;
                    R(2).vsBaseSig = followupFdr.vsBase.fdr_grp.(followup_sig_field)(:).' < utils.autoStudyConst.alpha_val;
                    R(3).vsBaseSig = followupFdr.vsBase.fdr_vis.(followup_sig_field)(:).' < utils.autoStudyConst.alpha_val;
                end
            else
                for r = 1:3
                    R(r).vsBaseSig = false(1, nMuscles);
                end
            end

            % specificity vsSpeedSpecificBase sig per row ('<' marker) -- key specificity
            if hasVsSSB
                if gateSpecificityByP
                    R(1).vsSSBSig = followupFdr.vsSpeedSpecificBase.fdr_interaction.(followup_sig_field)(:).' == true;
                    R(2).vsSSBSig = followupFdr.vsSpeedSpecificBase.fdr_grp.(followup_sig_field)(:).' == true;
                    R(3).vsSSBSig = followupFdr.vsSpeedSpecificBase.fdr_vis.(followup_sig_field)(:).' == true;
                else
                    R(1).vsSSBSig = followupFdr.vsSpeedSpecificBase.fdr_interaction.(followup_sig_field)(:).' < utils.autoStudyConst.alpha_val;
                    R(2).vsSSBSig = followupFdr.vsSpeedSpecificBase.fdr_grp.(followup_sig_field)(:).' < utils.autoStudyConst.alpha_val;
                    R(3).vsSSBSig = followupFdr.vsSpeedSpecificBase.fdr_vis.(followup_sig_field)(:).' < utils.autoStudyConst.alpha_val;
                end
            else
                for r = 1:3
                    R(r).vsSSBSig = false(1, nMuscles);
                end
            end

            interactionSig = R(1).mainSig;    % used to gate rows 2 & 3

            % ---------------------------------------------------------------------
            % Figure
            % ---------------------------------------------------------------------
            fig = figure('Name',[figTitlePrefix ' ' dataName ' 2-way ANOVA Betas'], 'Color','w');

            % Collect axes handles for post-hoc sizing, linking, and limit setting
            axHandles = gobjects(3, totalLegs);

            for r = 1:3
                for legs = 1:totalLegs
                    mIdx = (1:msPerLeg) + (legs-1)*msPerLeg;

                    ax = subplot(3, totalLegs, (r-1)*totalLegs + legs);
                    axHandles(r, legs) = ax;
                    hold(ax,'on');

                    esMean    = R(r).mean(mIdx);
                    esLo      = R(r).ci(1, mIdx);
                    esHi      = R(r).ci(2, mIdx);
                    mainSig   = R(r).mainSig(mIdx);
                    vsBaseSig = R(r).vsBaseSig(mIdx);
                    vsSSBSig  = R(r).vsSSBSig(mIdx);
                    intMsk    = interactionSig(mIdx);

                    % Which muscles to draw?
                    if R(r).gateInt
                        drawMask = ~intMsk;          % skip where interaction is sig
                    else
                        drawMask = true(1, msPerLeg);
                    end

                    % --- Draw CI line + dot per muscle ---
                    for k = find(drawMask)
                        % Colour by significance only (no magnitude tiers).
                        if mainSig(k)
                            lineCol    = sigColor;
                            edgeCol    = sigColor * 0.6;
                            markerFace = sigColor;
                        else
                            lineCol    = ciLineColor;
                            edgeCol    = nonSigEdgeCol;
                            markerFace = 'none';
                        end

                        % CI line
                        if horizontal
                            plot(ax, [esLo(k) esHi(k)], [k k], '-', ...
                                'Color', lineCol, 'LineWidth', 1.6);
                        else
                            plot(ax, [k k], [esLo(k) esHi(k)], '-', ...
                                'Color', lineCol, 'LineWidth', 1.6);
                        end

                        % Dot
                        if horizontal
                            xD = esMean(k); yD = k;
                        else
                            xD = k;         yD = esMean(k);
                        end
                        plot(ax, xD, yD, 'o', ...
                            'MarkerSize', markerSize, ...
                            'MarkerFaceColor', markerFace, ...
                            'MarkerEdgeColor', edgeCol, ...
                            'LineStyle','none', 'LineWidth', 1.0);
                    end

                    % --- "sig inter" placeholders for gated rows ---
                    if R(r).gateInt && any(intMsk)
                        if horizontal
                            sigInterTxt = 'sig inter';
                        else
                            sigInterTxt = {'sig'; 'inter'};
                        end
                        for k = find(intMsk)
                            if horizontal
                                tx = 0; ty = k;
                            else
                                tx = k; ty = 0;
                            end
                            text(ax, tx, ty, sigInterTxt, ...
                                'HorizontalAlignment','center', ...
                                'VerticalAlignment','middle', ...
                                'FontSize', fs.siginter, ...
                                'FontName', fs.fontName, ...
                                'FontWeight','bold', 'FontAngle','italic', ...
                                'Color',[0.35 0.35 0.35]);
                        end
                    end

                    % --- Zero reference line only (NO effect-size thresholds) ---
                    if horizontal
                        xline(ax, 0, 'k-', 'LineWidth',0.8);
                    else
                        yline(ax, 0, 'k-', 'LineWidth',0.8);
                    end

                    % --- Tick labels: "muscleName (n_OAPre, n_OAPost, n_YAPre, n_YAPost)" ---
                    tickLbls = cell(1, msPerLeg);
                    for k = 1:msPerLeg
                        m = mIdx(k);
                        tickLbls{k} = sprintf('%s  (%d, %d, %d, %d)', ...
                            char(string(msNames(m))), ...
                            n_per_ms(1,m), n_per_ms(2,m), n_per_ms(3,m), n_per_ms(4,m));
                    end

                    % --- Axis cosmetics ---
                    if horizontal
                        ylim(ax, [0.5, msPerLeg + 0.5]);
                        yticks(ax, 1:msPerLeg);
                        yticklabels(ax, tickLbls);
                        ax.YDir = 'reverse';
                        xlabel(ax, char(valueLabel), 'FontSize', fs.axlbl, 'FontName', fs.fontName);
                    else
                        xlim(ax, [0.5, msPerLeg + 0.5]);
                        xticks(ax, 1:msPerLeg);
                        xticklabels(ax, tickLbls);
                        xtickangle(ax, 30);
                        ylabel(ax, char(valueLabel), 'FontSize', fs.axlbl, 'FontName', fs.fontName);
                    end
                    ax.FontSize = fs.tick;
                    ax.FontName = fs.fontName;
                    title(ax, sprintf('%s leg \x2014 %s', legNames{legs}, rowNames{r}), ...
                          'FontSize', fs.title, 'FontWeight','bold', 'FontName', fs.fontName);
                    box(ax,'on');

                    % --- Specificity markers at axis edge (deferred: limits stable) ---
                    % '<' = vsSpeedSpecificBase significant; '+' = vsBase significant
                    if horizontal
                        axEdge = ax.XLim(2);
                        for k = find(drawMask & vsSSBSig)
                            text(ax, axEdge, k, '<', ...
                                'FontSize', fs.asterisk, 'FontWeight','bold', ...
                                'FontName', fs.fontName, ...
                                'HorizontalAlignment','left', ...
                                'VerticalAlignment','middle', ...
                                'Color','k', 'Clipping','off');
                        end
                        for k = find(drawMask & vsBaseSig)
                            text(ax, axEdge*1.05, k, '+', ...
                                'FontSize', fs.asterisk, 'FontWeight','bold', ...
                                'FontName', fs.fontName, ...
                                'HorizontalAlignment','left', ...
                                'VerticalAlignment','middle', ...
                                'Color','k', 'Clipping','off');
                        end
                    else
                        axEdge = ax.YLim(2);
                        for k = find(drawMask & vsSSBSig)
                            text(ax, k, axEdge, '<', ...
                                'FontSize', fs.asterisk, 'FontWeight','bold', ...
                                'FontName', fs.fontName, ...
                                'HorizontalAlignment','center', ...
                                'VerticalAlignment','bottom', ...
                                'Color','k', 'Clipping','off');
                        end
                        for k = find(drawMask & vsBaseSig)
                            text(ax, k, axEdge*1.05, '+', ...
                                'FontSize', fs.asterisk, 'FontWeight','bold', ...
                                'FontName', fs.fontName, ...
                                'HorizontalAlignment','center', ...
                                'VerticalAlignment','bottom', ...
                                'Color','k', 'Clipping','off');
                        end
                    end

                    hold(ax,'off');
                end
            end

            % ---------------------------------------------------------------------
            % Legend (single, on the row-1 col-1 subplot, built from proxy handles)
            % ---------------------------------------------------------------------
            legAx = subplot(3, totalLegs, 1);
            hold(legAx, 'on');

            hLegOpenGray = plot(legAx, NaN, NaN, 'o', 'MarkerSize', markerSize, ...
                'MarkerFaceColor','none', 'MarkerEdgeColor', nonSigEdgeCol, ...
                'LineStyle','none', 'LineWidth', 1.0);
            hLegFillSig  = plot(legAx, NaN, NaN, 'o', 'MarkerSize', markerSize, ...
                'MarkerFaceColor', sigColor, 'MarkerEdgeColor', sigColor*0.6, ...
                'LineStyle','none', 'LineWidth', 1.0);
            hLegAst  = plot(legAx, NaN, NaN, 'k<', ...
                'MarkerSize', 12, 'LineStyle','none', 'LineWidth', 1.5);
            hLegDiam = plot(legAx, NaN, NaN, 'k+', ...
                'MarkerSize', 12, 'LineStyle','none', 'LineWidth', 1.5);
            hLegLine = plot(legAx, NaN, NaN, '-', 'Color', ciLineColor, 'LineWidth', 1.6);

            if useBootPermData
                ciLabel = sprintf('95%% bootstrap CI (n_{boot} = %d)', n_boot);
            else
                ciLabel = '95% observed (Wald) CI';
            end
            if hasVsBase
                diamLabel = 'Sig specificity vs base';
            else
                diamLabel = '(specificity vs base not tested)';
            end
            if hasVsSSB
                astLabel  = 'Sig specificity vs speed-spec base';
            else
                astLabel  = '(specificity vs speed-spec base not tested)';
            end

            legHandles = [hLegOpenGray, hLegFillSig, hLegAst, hLegDiam, hLegLine];
            legLabels  = {'n.s. in main test', ...
                          'Sig in main test', ...
                          astLabel, diamLabel, ...
                          ciLabel};

            legend(legAx, legHandles, legLabels, ...
                'Location','best', 'FontSize', fs.legend, 'Box','on', ...
                'FontName', fs.fontName, 'NumColumns', 3);

            % ---------------------------------------------------------------------
            % Super-title (sign conventions + encoding key + missing-followup notes)
            % ---------------------------------------------------------------------
            if useBootPermData
                permLabel = sprintf('permutation p (n_{boot} = %d)', n_boot);
            else
                permLabel = 'observed p';
            end

            if ~hasVsBase
                extraNotes = 'specificity vs baseline not performed';
            else
                extraNotes = '+ = sig vs baseline';
            end
            if ~hasVsSSB
                extraNotes = [extraNotes, '   |   specificity vs speed specific baseline not performed'];
            else
                extraNotes = [extraNotes, '   |   < is sig vs speed-specific baseline'];
            end

            sgtitle(sprintf([ ...
                '2-way ANOVA Fixed-Effect Coefficients (%s %s %s)\n' ...
                'Sign convention:  Interaction (+) = %s\\Delta > %s\\Delta   |   ' ...
                'Group (+) = %s > %s   |   Visit (+) = Post > Pre\n' ...
                'Filled = sig in main test (FDR %s)   |   ' ...
                '%s\n' ...
                'Tick labels: muscle (n_{OAPre}, n_{OAPost}, n_{YAPre}, n_{YAPost})'], ...
                figTitlePrefix, dataName, char(valueLabel), ...
                grpLabels{2}, grpLabels{1}, grpLabels{2}, grpLabels{1}, ...
                permLabel, extraNotes), ...
                'FontSize', fs.sgtitle, 'FontWeight','bold', 'FontName', fs.fontName);

            % -----------------------------------------------------------------
            % Link axes: per row when horizontal (share xlim), per column when
            % vertical (share ylim). linkaxes needs >=2 axes.
            % -----------------------------------------------------------------
            if horizontal && totalLegs > 1
                for r = 1:3
                    linkaxes(axHandles(r, :), 'x');
                end
            elseif ~horizontal
                for c = 1:totalLegs
                    linkaxes(axHandles(:, c), 'y');
                end
            end

            % -----------------------------------------------------------------
            % Set exact subplot sizes: each subplot 3 inches wide, equal height.
            % -----------------------------------------------------------------
            subW_in  = 3.0;
            subH_in  = 2.4;
            leftMarg = 2.0;
            rightMarg = 0.7;
            hGap     = 0.6;
            vGap     = 0.5;
            if horizontal
                topMarg = 1.5;
                botMarg = 0.6;
            else
                topMarg = 1.5;
                botMarg = 1.6;
            end
            figW = leftMarg  + totalLegs * subW_in + (totalLegs - 1) * hGap + rightMarg;
            figH = topMarg   + 3 * subH_in         + 2 * vGap               + botMarg;

            set(fig, 'Units','inches', 'Position',[1 1 figW figH]);
            for r = 1:3
                for c = 1:totalLegs
                    xLeft = leftMarg + (c - 1) * (subW_in + hGap);
                    yBot  = figH - topMarg - r * subH_in - (r - 1) * vGap;
                    set(axHandles(r, c), 'Units','inches', ...
                        'Position',[xLeft, yBot, subW_in, subH_in]);
                end
            end

            % -----------------------------------------------------------------
            % Apply current limits per row/column (mirrors plotEffectSizeBars;
            % the interactive inputdlg is left commented as in the original).
            %   horizontal = true  -> xlim per row    (3 groups)
            %   horizontal = false -> ylim per column (totalLegs groups)
            % -----------------------------------------------------------------
            drawnow;
            if horizontal
                for r = 1:3
                    xl = xlim(axHandles(r, 1));
                    % linkaxes propagates the change to all columns in this row
                    xlim(axHandles(r, 1), xl);
                end
            else
                for c = 1:totalLegs
                    yl = ylim(axHandles(1, c));
                    % linkaxes propagates the change to all rows in this column
                    ylim(axHandles(1, c), yl);
                end
            end
        end

        function [fig, groupStats] = plotMusclePerLegSummary(dataName, msPerLeg, dataTable, ...
            mainDataFdr, followupFdr, ...
            effect_size_mean_grp, effect_size_mean_visit, effect_size_mean_interaction, ...
            effect_size_ci_grp, effect_size_ci_visit, effect_size_ci_interaction, ...
            msNames, esThresh, esThreshLbl, esLabel, grpLabels, horizontalBar, figTitlePrefix, ...
            linkYs, subjectCol, followupCorrected, tost, posthocStats)
            %FIXME: the style of the effect size panels are outdated now,
            %update to follow plotEffectSize style
            %PLOTMUSCLEPERLEGSUMMARY  Per-muscle raw data + effect-size summary figure.
            %
            %   See original header for argument list.
            % - figTitlePrefix: optional, prefix string to use in the title
            % to identify the data being plotte
            %
            %   Modifications in this version
            %   -----------------------------
            %   (1) A "Cell" legend identifying the four group x session
            %       combinations (OA Pre / OA Post / YA Pre / YA Post; filled =
            %       Pre, open = Post) is drawn on the first Fast raw-data subplot.
            %   (2) For horizontalBar = false (vertical layout), x-tick labels
            %       are drawn only ONCE per subplot type, in column 1's
            %       bottom-most row of that type:
            %           - cell labels on the lowest raw-data row (Slow raw if
            %             totalLegs == 2, otherwise Fast raw)
            %           - Inter / Group / Visit on the lowest ES row (Slow ES
            %             if totalLegs == 2, otherwise Fast ES)
            %       All other subplots in vertical mode have their x-tick text
            %       suppressed (ticks themselves remain).
            %   (3) For every muscle, the two groups are compared WITHIN each
            %       visit using an unpaired Mann-Whitney U test (ranksum). All
            %       muscle x visit p-values are FDR-corrected together (e.g.
            %       20 muscles x 2 visits = 40 tests). A significance bracket
            %       is drawn on each raw-data panel over the two compared
            %       cells: RED if p_corrected < alpha; BLACK if p_corrected
            %       >= alpha but p_uncorrected < alpha; no line otherwise.
            %       The test statistics, uncorrected and corrected p-values
            %       are returned in the second output, groupStats (see
            %       emgAnalysis.aiUtils.groupCompareWithinVisit).

            % ---------------------------------------------------------------------
            % Default flag value (preserve original behaviour when not supplied)
            % ---------------------------------------------------------------------
            if nargin < 17 || isempty(horizontalBar)
                horizontalBar = true;
            end
            if nargin < 18 || isempty(figTitlePrefix)
                figTitlePrefix = ''; %default empty
            end
            if nargin < 19 || isempty(linkYs)
                linkYs = false;
            end
            if nargin < 20 || isempty(subjectCol)
                subjectCol = '';   % '' = no per-subject Pre->Post lines (original behaviour)
            end
            if nargin < 21 || isempty(followupCorrected)
                followupCorrected = false; %default use uncorrected p-values for the follow-up since correction was already absorted in the 1st level.
            end
            if nargin < 22 || isempty(tost)
                tost = []; % default: no TOST equivalence results provided
            end
            if nargin < 23 || isempty(posthocStats)
                posthocStats = []; % within-visit between-group post-hoc (from R)
            end

            % ---------------------------------------------------------------------
            % Setup & validation
            % ---------------------------------------------------------------------
            if ischar(msPerLeg) && strcmpi(msPerLeg,'both') %(reserved character to indicate plotting both legs together, do 1 set of figure only
                totalLegs = 1; %plot 1 set of figure only (likely the input is both sides together)
                msPerLeg = 1;
                nMuscles = 1;
                fLegName = 'Both';
            else
                totalLegs = 2;
                nMuscles = 2 * msPerLeg;
                fLegName = 'Fast';
                sLegName = 'Slow';
            end

            if ~isempty(effect_size_mean_grp)
                plotEffectSize = true;
            else
                plotEffectSize = false;
            end

            if followupCorrected
                followup_sig_field = 'sig_correctedPassedGate';
            else
                followup_sig_field = 'sig_rawPassedGate';
            end

            assert(istable(dataTable), 'dataTable must be a MATLAB table.');
            assert(all(ismember({'group','visit'}, dataTable.Properties.VariableNames)), ...
                'dataTable must contain "group" and "visit" columns.');
            assert(numel(msNames) == nMuscles, ...
                'msNames must have 2*msPerLeg = %d elements.', nMuscles);
            if plotEffectSize
                assert(numel(effect_size_mean_interaction) == nMuscles && ...
                       numel(effect_size_mean_grp) == nMuscles && ...
                       numel(effect_size_mean_visit) == nMuscles, ...
                    'All effect_size_mean_* arrays must have %d elements.', nMuscles);
                assert(isequal(size(effect_size_ci_interaction), [2 nMuscles]) && ...
                       isequal(size(effect_size_ci_grp),         [2 nMuscles]) && ...
                       isequal(size(effect_size_ci_visit),       [2 nMuscles]), ...
                    'All effect_size_ci_* arrays must be 2x%d.', nMuscles);
            end

            % Cell ordering: top->bottom (horizontal mode) or left->right (vertical mode)
            cellGroups = {'OA',  'OA',   'YA',  'YA' }; %this was used to later index out what group to plot
            cellVisits = {'Pre', 'Post', 'Pre', 'Post'};
            cellLabels = {'OA Pre','OA Post','YA Pre','YA Post'};

            % Group base colors:  OA = orange, YA = blue
            yaCol = [0      0.4470 0.7410];
            oaCol = [0.8500 0.3250 0.0980];

            % Per-cell color (group hue) and "filled" flag (Pre = filled, Post = open)
            cellCol    = [oaCol; oaCol; yaCol; yaCol];
            cellFilled = [true;  false; true;  false ];

            % Effect-size term colors (distinct from blue/orange used by boxes)
            sigColors = [0.85 0.15 0.15;   % interaction -> red
                         0.20 0.60 0.35;   % group       -> green
                         0.55 0.20 0.65];  % visit       -> purple

            % Centralized font sizes
            fs.tick     = 9;
            fs.axlbl    = 10;
            fs.title    = 11;
            fs.thresh   = 8;
            fs.siginter = 10;
            fs.sgtitle  = 14;
            fs.legend   = 8;
            
            if plotEffectSize
                interactionSig = mainDataFdr.fdr_interaction.sig_correctedPassedGate(:).' == true;
                grpSigAll      = mainDataFdr.fdr_grp.sig_correctedPassedGate(:).' == true;
                visSigAll      = mainDataFdr.fdr_vis.sig_correctedPassedGate(:).' == true;

                % --- TOST equivalence sig arrays (optional) ---
                hasTost = isstruct(tost) ...
                    && all(isfield(tost, {'interaction','grp','vis'}));
                if hasTost
                    tostIntSig = tost.interaction.sigAndPassedGate(:).' == true;
                    tostGrpSig = tost.grp.sigAndPassedGate(:).'        == true;
                    tostVisSig = tost.vis.sigAndPassedGate(:).'        == true;
                    assert(numel(tostIntSig) == nMuscles && ...
                           numel(tostGrpSig) == nMuscles && ...
                           numel(tostVisSig) == nMuscles, ...
                        'tost.{interaction,grp,vis}.sigAndPassedGate must each be 1x%d.', nMuscles);
                else
                    tostIntSig = false(1, nMuscles);
                    tostGrpSig = false(1, nMuscles);
                    tostVisSig = false(1, nMuscles);
                end

                % --- Detect which followup tests were provided ---
                hasVsBase = isstruct(followupFdr) ...
                    && isfield(followupFdr,'vsBase') ...
                    && ~isempty(followupFdr.vsBase);
                hasVsSSB  = isstruct(followupFdr) ...
                    && isfield(followupFdr,'vsSpeedSpecificBase') ...
                    && ~isempty(followupFdr.vsSpeedSpecificBase);

                % vsBase sig arrays (control COLOR of dot + CI line)
                if hasVsBase
                    vsBase_intSig = followupFdr.vsBase.fdr_interaction.(followup_sig_field)(:).' == true;
                    vsBase_grpSig = followupFdr.vsBase.fdr_grp.(followup_sig_field)(:).' == true;
                    vsBase_visSig = followupFdr.vsBase.fdr_vis.(followup_sig_field)(:).' == true;
                else
                    vsBase_intSig = false(1, nMuscles);
                    vsBase_grpSig = false(1, nMuscles);
                    vsBase_visSig = false(1, nMuscles);
                end

                % vsSpeedSpecificBase sig arrays (control FILL of dot)
                if hasVsSSB
                    vsSSB_intSig = followupFdr.vsSpeedSpecificBase.fdr_interaction.(followup_sig_field)(:).' == true;
                    vsSSB_grpSig = followupFdr.vsSpeedSpecificBase.fdr_grp.(followup_sig_field)(:).' == true;
                    vsSSB_visSig = followupFdr.vsSpeedSpecificBase.fdr_vis.(followup_sig_field)(:).' == true;
                else
                    vsSSB_intSig = false(1, nMuscles);
                    vsSSB_grpSig = false(1, nMuscles);
                    vsSSB_visSig = false(1, nMuscles);
                end
            end

            % ---------------------------------------------------------------------
            % Group comparison within each visit -- USE R POST-HOC (Brunner-Munzel)
            % ---------------------------------------------------------------------
            % The between-group, within-visit test is computed in R
            % (run_2wayMixedAnova_pipeline.R -> STAGE MC), NOT in MATLAB. This
            % function consumes the p-values (raw + BH-FDR) and Cliff's-delta
            % effect sizes passed via `posthocStats` (one struct element per
            % muscle, as returned by getEMGNormStats_fromR). Bracket convention:
            %   solid  '-'  : p_fdr        < alpha
            %   dashed '-.' : p_fdr >= alpha (or NaN) AND p_raw < alpha
            %   (no line otherwise)
            % If no post-hoc data is available, a warning is printed and NO
            % bracket is drawn -- and crucially NO test is run in MATLAB.
            alpha = utils.autoStudyConst.alpha_val;

            % Visit -> categorical cell positions on the raw-data panels
            % (positions follow cellLabels order; unique visits, stable order).
            visitList = unique(string(cellVisits), 'stable');   % e.g. ["Pre","Post"]
            nVisits   = numel(visitList);
            pairPos   = cell(1, nVisits);
            for v = 1:nVisits
                pairPos{v} = find(string(cellVisits) == visitList(v));
            end

            % Assemble p-value / effect-size matrices (nMuscles x nVisits) from R.
            p_corr   = nan(nMuscles, nVisits);
            p_uncorr = nan(nMuscles, nVisits);
            bm_stat  = nan(nMuscles, nVisits);
            cliffsD  = nan(nMuscles, nVisits);
            deltaLo  = nan(nMuscles, nVisits);
            deltaHi  = nan(nMuscles, nVisits);
            n1m      = nan(nMuscles, nVisits);
            n2m      = nan(nMuscles, nVisits);

            posthocAvailable   = false;
            correctedAvailable = false;
            if ~isempty(posthocStats) && isstruct(posthocStats)
                for m = 1:min(nMuscles, numel(posthocStats))
                    ph = posthocStats(m);
                    if ~isfield(ph, 'available') || ~ph.available
                        continue;
                    end
                    % Sanity: the struct order must track msNames order.
                    if isfield(ph, 'muscle') && ~isempty(ph.muscle) ...
                            && ~strcmpi(string(ph.muscle), string(msNames(m)))
                        warning(['plotMusclePerLegSummary: posthocStats(%d).muscle ' ...
                                 '(%s) != msNames{%d} (%s); using positional order.'], ...
                                 m, string(ph.muscle), m, string(msNames(m)));
                    end
                    posthocAvailable = true;
                    if isfield(ph, 'corrected_available') && ph.corrected_available
                        correctedAvailable = true;
                    end
                    for k = 1:numel(ph.visit)
                        col = str2double(ph.visit(k)); %the visit is in 1,2 which is pre and post when we input data to R.
                        if isempty(col), continue; end
                        if ~isempty(ph.p_raw), p_uncorr(m, col) = ph.p_raw(k); end
                        if ~isempty(ph.p_fdr), p_corr(m, col)   = ph.p_fdr(k); end
                        if isfield(ph,'bm_stat') && ~isempty(ph.bm_stat),      bm_stat(m,col) = ph.bm_stat(k); end
                        if isfield(ph,'cliffs_delta') && ~isempty(ph.cliffs_delta), cliffsD(m,col) = ph.cliffs_delta(k); end
                        if isfield(ph,'delta_ci') && size(ph.delta_ci,1) >= k && ~isempty(ph.delta_ci)
                            deltaLo(m,col) = ph.delta_ci(k,1);
                            deltaHi(m,col) = ph.delta_ci(k,2);
                        end
                        if isfield(ph,'n1') && ~isempty(ph.n1), n1m(m,col) = ph.n1(k); end
                        if isfield(ph,'n2') && ~isempty(ph.n2), n2m(m,col) = ph.n2(k); end
                    end
                end
            end

            if ~posthocAvailable
                warning(['plotMusclePerLegSummary: within-visit between-group ' ...
                         'post-hoc results not available for "%s". No significance ' ...
                         'brackets drawn, and NO test is run in MATLAB. Run the R ' ...
                         'pipeline post-hoc (STAGE FIT + STAGE MC) first.'], dataName);
            end

            % Second output: R-sourced within-visit stats (no MATLAB test run).
            groupStats = struct();
            groupStats.testName      = 'Brunner-Munzel (asymptotic, from R); Cliffs delta ES';
            groupStats.available     = posthocAvailable;
            groupStats.corrected     = correctedAvailable;
            groupStats.muscle        = string(msNames(:));
            groupStats.visit         = visitList(:).';
            groupStats.p_uncorr      = p_uncorr;
            groupStats.p_corr        = p_corr;
            groupStats.bm_stat       = bm_stat;
            groupStats.cliffs_delta  = cliffsD;
            groupStats.delta_ci_low  = deltaLo;
            groupStats.delta_ci_high = deltaHi;
            groupStats.n1            = n1m;
            groupStats.n2            = n2m;
            groupStats.alpha         = alpha;

            % Pre-build, per muscle, the brackets to draw (only significant
            % comparisons get a line). Empty struct array => "no line".
            %   solid  '-'  : p_fdr < alpha
            %   dashed '-.' : p_fdr not sig (or NaN) AND p_raw < alpha
            bracketsPerMuscle = cell(1, nMuscles);
            blackCol = [0 0 0];   % always black; style encodes correction status
            for m = 1:nMuscles
                sb = struct('pos', {}, 'color', {}, 'LineStyle', {});
                for v = 1:nVisits
                    if numel(pairPos{v}) ~= 2
                        continue;                          % need exactly 2 cells to bracket
                    end
                    pc = p_corr(m, v);
                    pu = p_uncorr(m, v);
                    if isnan(pu)
                        continue;
                    end
                    if ~isnan(pc) && pc < alpha
                        sb(end+1) = struct('pos', pairPos{v}(:).', 'color', blackCol, 'LineStyle','-');   %#ok<AGROW>
                    elseif pu < alpha
                        sb(end+1) = struct('pos', pairPos{v}(:).', 'color', blackCol, 'LineStyle','-.'); %#ok<AGROW>
                    end
                end
                bracketsPerMuscle{m} = sb;
            end

            % ---------------------------------------------------------------------
            % Figure (full screen) + tiled layout (orientation-dependent)
            % ---------------------------------------------------------------------
            fig = figure('Name',[figTitlePrefix ' ' dataName ' Per-muscle summary'],'Color','w');
            fig.Units = 'normalized';
            fig.OuterPosition = [0 0 1 1];
            rawaxes = []; efaxes = []; %link axes by category
            if horizontalBar
                % msPerLeg rows x (3*totalLegs) cols, with column-spans 2-1-2-1.
                tl = tiledlayout(fig, msPerLeg, 3 * totalLegs, ...
                    'TileSpacing','compact', 'Padding','compact');
            else
                % (3*totalLegs) rows x msPerLeg cols, with row-spans 2-1-2-1.
                tl = tiledlayout(fig, 3 * totalLegs, msPerLeg, ...
                    'TileSpacing','compact', 'Padding','compact');
            end

            for r = 1:msPerLeg
                mF = r;                 % fast-side muscle index
                mS = r + msPerLeg;      % slow-side muscle index

                % Show the ES-threshold legend only on the very first Fast-ES subplot
                showLegend = (r == 1);

                % Show the cell-style legend only on the very first Fast raw subplot
                showCellLegend = (r == 1);

                % ----- x-tick label visibility (vertical mode only; MOD 2) -----
                % In vertical mode, x-tick text is shown only ONCE per subplot
                % type, in column 1's bottom-most row of that type. In horizontal
                % mode this flag is ignored by the helpers (their categorical axis
                % is the y-axis), so leaving it true is safe.
                if horizontalBar
                    showXTickLbl_FastRaw = true;
                    showXTickLbl_FastES  = true;
                    showXTickLbl_SlowRaw = true;
                    showXTickLbl_SlowES  = true;
                else
                    isCol1 = (r == 1);
                    if totalLegs > 1
                        % Slow rows are the bottom of each type
                        showXTickLbl_FastRaw = false;
                        showXTickLbl_FastES  = false;
                        showXTickLbl_SlowRaw = isCol1;
                        showXTickLbl_SlowES  = isCol1;
                    else
                        % Only Fast rows exist; they ARE the bottom of each type
                        showXTickLbl_FastRaw = isCol1;
                        showXTickLbl_FastES  = isCol1;
                        showXTickLbl_SlowRaw = false;   % unused
                        showXTickLbl_SlowES  = false;   % unused
                    end
                end

                if horizontalBar
                    % --- Cols 1-2: Fast raw data (wide) ---
                    ax = nexttile(tl, [1 2]);
                    rawaxes(end+1) = ax;
                    emgAnalysis.aiUtils.drawBoxRow(ax, dataTable, char(string(msNames(mF))), ...
                        cellGroups, cellVisits, cellLabels, cellCol, cellFilled, ...
                        oaCol, yaCol, fs, horizontalBar, showXTickLbl_FastRaw, subjectCol, ...
                        bracketsPerMuscle{mF});
                    title(ax, sprintf('%s - %s Data', fLegName, char(string(msNames(mF)))), ...
                        'FontSize', fs.title, 'FontWeight','bold');
                    if showCellLegend
                        emgAnalysis.aiUtils.addCellLegend(ax, oaCol, yaCol, fs);
                    end

                    % --- Col 3: Fast effect sizes (narrow) ---
                    if plotEffectSize
                        ax = nexttile(tl, [1 1]);
                        efaxes(end+1) = ax;
                        eshorizontal = true; %always do ES horiziontal CI, easier to see.
                        emgAnalysis.aiUtils.drawESRow(ax, mF, ...
                            interactionSig, grpSigAll, visSigAll, ...
                            effect_size_mean_interaction, effect_size_mean_grp, effect_size_mean_visit, ...
                            effect_size_ci_interaction,   effect_size_ci_grp,   effect_size_ci_visit, ...
                            esThresh, esThreshLbl, esLabel, sigColors, fs, ...
                            eshorizontal, showLegend, showXTickLbl_FastES, ...
                            vsBase_intSig, vsBase_grpSig, vsBase_visSig, ...
                            vsSSB_intSig,  vsSSB_grpSig,  vsSSB_visSig, ...
                            tostIntSig,    tostGrpSig,    tostVisSig);
                    end

                    if totalLegs > 1
                        % --- Cols 4-5: Slow raw data (wide) ---
                        ax = nexttile(tl, [1 2]);
                        rawaxes(end+1) = ax;
                        emgAnalysis.aiUtils.drawBoxRow(ax, dataTable, char(string(msNames(mS))), ...
                            cellGroups, cellVisits, cellLabels, cellCol, cellFilled, ...
                            oaCol, yaCol, fs, horizontalBar, showXTickLbl_SlowRaw, subjectCol, ...
                            bracketsPerMuscle{mS});
                        title(ax, sprintf('%s - %s Data', sLegName, char(string(msNames(mS)))), ...
                            'FontSize', fs.title, 'FontWeight','bold');

                        % --- Col 6: Slow effect sizes (narrow) ---
                        if plotEffectSize
                            ax = nexttile(tl, [1 1]);
                            efaxes(end+1) = ax;
                            eshorizontal = true; %always do ES horiziontal CI, easier to see.
                            emgAnalysis.aiUtils.drawESRow(ax, mS, ...
                                interactionSig, grpSigAll, visSigAll, ...
                                effect_size_mean_interaction, effect_size_mean_grp, effect_size_mean_visit, ...
                                effect_size_ci_interaction,   effect_size_ci_grp,   effect_size_ci_visit, ...
                                esThresh, esThreshLbl, esLabel, sigColors, fs, ...
                                eshorizontal, false, showXTickLbl_SlowES, ...
                                vsBase_intSig, vsBase_grpSig, vsBase_visSig, ...
                                vsSSB_intSig,  vsSSB_grpSig,  vsSSB_visSig, ...
                                tostIntSig,    tostGrpSig,    tostVisSig);
                        end
                    end

                else
                    % ============ VERTICAL LAYOUT ============
                    % Layout: (3*totalLegs) rows x msPerLeg cols.
                    % For muscle r:
                    %   Row 1-2 (Fast raw):  tile = r,                    span [2 1]
                    %   Row 3   (Fast ES):   tile = 2*msPerLeg + r,       span [1 1]
                    %   Row 4-5 (Slow raw):  tile = 3*msPerLeg + r,       span [2 1]
                    %   Row 6   (Slow ES):   tile = 5*msPerLeg + r,       span [1 1]

                    % --- Rows 1-2: Fast raw data (tall) ---
                    ax = nexttile(tl, r, [2 1]);
                    rawaxes(end+1) = ax;
                    emgAnalysis.aiUtils.drawBoxRow(ax, dataTable, char(string(msNames(mF))), ...
                        cellGroups, cellVisits, cellLabels, cellCol, cellFilled, ...
                        oaCol, yaCol, fs, horizontalBar, showXTickLbl_FastRaw, subjectCol, ...
                        bracketsPerMuscle{mF});
                    title(ax, sprintf('%s - %s Data', fLegName, char(string(msNames(mF)))), ...
                        'FontSize', fs.title, 'FontWeight','bold');
                    if showCellLegend
                        emgAnalysis.aiUtils.addCellLegend(ax, oaCol, yaCol, fs);
                    end

                    % --- Row 3: Fast effect sizes (short) ---
                    if plotEffectSize
                        ax = nexttile(tl, 2*msPerLeg + r, [1 1]);
                        efaxes(end+1) = ax;
                        eshorizontal = true; %always do ES horiziontal CI, easier to see.
                        emgAnalysis.aiUtils.drawESRow(ax, mF, ...
                            interactionSig, grpSigAll, visSigAll, ...
                            effect_size_mean_interaction, effect_size_mean_grp, effect_size_mean_visit, ...
                            effect_size_ci_interaction,   effect_size_ci_grp,   effect_size_ci_visit, ...
                            esThresh, esThreshLbl, esLabel, sigColors, fs, ...
                            eshorizontal, showLegend, showXTickLbl_FastES, ...
                            vsBase_intSig, vsBase_grpSig, vsBase_visSig, ...
                            vsSSB_intSig,  vsSSB_grpSig,  vsSSB_visSig, ...
                            tostIntSig,    tostGrpSig,    tostVisSig);
                    end

                    if totalLegs > 1
                        % --- Rows 4-5: Slow raw data (tall) ---
                        ax = nexttile(tl, 3*msPerLeg + r, [2 1]);
                        rawaxes(end+1) = ax;
                        emgAnalysis.aiUtils.drawBoxRow(ax, dataTable, char(string(msNames(mS))), ...
                            cellGroups, cellVisits, cellLabels, cellCol, cellFilled, ...
                            oaCol, yaCol, fs, horizontalBar, showXTickLbl_SlowRaw, subjectCol, ...
                            bracketsPerMuscle{mS});
                        title(ax, sprintf('%s - %s Data', sLegName, char(string(msNames(mS)))), ...
                            'FontSize', fs.title, 'FontWeight','bold');

                        % --- Row 6: Slow effect sizes (short) ---
                        if plotEffectSize
                            ax = nexttile(tl, 5*msPerLeg + r, [1 1]);
                            efaxes(end+1) = ax;
                            eshorizontal = true; %always do ES horiziontal CI, easier to see.
                            emgAnalysis.aiUtils.drawESRow(ax, mS, ...
                                interactionSig, grpSigAll, visSigAll, ...
                                effect_size_mean_interaction, effect_size_mean_grp, effect_size_mean_visit, ...
                                effect_size_ci_interaction,   effect_size_ci_grp,   effect_size_ci_visit, ...
                                esThresh, esThreshLbl, esLabel, sigColors, fs, ...
                                eshorizontal, false, showXTickLbl_SlowES, ...
                                vsBase_intSig, vsBase_grpSig, vsBase_visSig, ...
                                vsSSB_intSig,  vsSSB_grpSig,  vsSSB_visSig, ...
                                tostIntSig,    tostGrpSig,    tostVisSig);
                        end
                    end
                end
            end

            % ---------------------------------------------------------------------
            % Super-title
            % ---------------------------------------------------------------------
            if plotEffectSize
                if ~hasVsBase
                    extraNotes = 'specificity vs baseline not performed';
                else
                    extraNotes = 'colored = specificity vs baseline passed (sig cond effect vs baseline)';
                end
                if ~hasVsSSB
                    extraNotes = [extraNotes, '   |   specificity vs speed specific baseline not performed'];
                else
                    extraNotes = [extraNotes, '   |   filled = specificity vs speed-specific passed (sig cond effect vs speed-specific baseline)'];
                end
                % --- TOST equivalence note ---
                if hasTost
                    anyTostSig = any(tostIntSig) || any(tostGrpSig) || any(tostVisSig);
                    if anyTostSig
                        tostNote = 'red "tost" label = significant equivalence (TOST)';
                    else
                        tostNote = 'TOST was performed but n.s. for all terms';
                    end
                    extraNotes = [extraNotes, '   |   ', tostNote];
                end
                efString = sprintf(['Effect-size colors: red: >=large ES, purple: [med, larg) ES, filled = sig after FDR\n' ...
                    '%s \n' ...
                    'ranksum test within visit: sig = dot dashed line, sig after FDR = solid line.\n'],extraNotes);
            else
                efString = '';
            end
            if length(grpLabels) > 1
                title(tl, sprintf([ ...
                    figTitlePrefix ' ' dataName ' raw data and 2-way ANOVA effect sizes (%s)\n' ...
                    'Sign: Inter (+) = %s\\Delta>%s\\Delta, Group (+) = %s>%s, Visit (+) = Post>Pre   |   '...
                    'Lines connect Pre to Post means within a group | \n' ...
                    'solid bracket = ranksum pFDR < 0.05 | dashed = rankdsum praw < 0.05 \n %s'], ...
                    char(esLabel), grpLabels{2}, grpLabels{1}, grpLabels{2}, grpLabels{1}, efString), ...
                    'FontSize', fs.sgtitle, 'FontWeight','bold');
            else
                title(tl, sprintf([ ...
                    figTitlePrefix ' ' dataName ' raw data and 2-way ANOVA effect sizes (%s)\n' ...
                         'solid bracket = ranksum pFDR < 0.05 | dashed = rankdsum praw < 0.05 \n %s'], ...
                    char(esLabel),efString), ...
                    'FontSize', fs.sgtitle, 'FontWeight','bold');
            end
            
            %link axes if set as true, link all raw and link all ef
            if linkYs
                linkaxes(rawaxes);
                if plotEffectSize
                    linkaxes(efaxes);
                end
            end
        end

        % =========================================================================
        % Helper: raw-data subplot (boxes + jittered dots + mean connectors).
        %         Orientation switched by horizontalBar.
        %         showXTickLabels (vertical mode only): when false, tick text on
        %         the categorical (x) axis is suppressed; the tick marks remain.
        % =========================================================================
        function drawBoxRow(ax, T, muscleName, cellGroups, cellVisits, cellLabels, ...
                            cellCol, cellFilled, oaCol, yaCol, fs, horizontalBar, ...
                            showXTickLabels, subjectCol, sigBrackets)
            % sigBrackets (OPTIONAL): struct array describing significance brackets
            % to draw over compared cells. Each element has:
            %   .pos   [1x2] categorical positions of the two cells to bracket
            %   .color [1x3] RGB line color (e.g. red = FDR-sig, black = raw-only)
            % DEFAULT empty struct array = no brackets (preserves original behaviour
            % and keeps callers that pass 14 args, e.g. the TOST variant, working).
            if nargin < 12 || isempty(horizontalBar)
                horizontalBar = true;
            end
            if nargin < 13 || isempty(showXTickLabels)
                showXTickLabels = true;
            end
            if nargin < 14 || isempty(subjectCol)
                subjectCol = '';
            end
            if nargin < 15 || isempty(sigBrackets)
                sigBrackets = struct('pos', {}, 'color', {},'LineStyle',{});
            end

            if ~ismember(muscleName, T.Properties.VariableNames)
                text(ax, 0.5, 0.5, sprintf('"%s" not in table', muscleName), ...
                    'Units','normalized','HorizontalAlignment','center', ...
                    'FontSize', fs.axlbl, 'Color',[0.6 0.2 0.2]);
                axis(ax,'off');
                return;
            end
            
            % Subject-pairing requires a non-empty column name that exists in T.
            pairSubjects = ~isempty(subjectCol) ...
                && ismember(subjectCol, T.Properties.VariableNames);

            hold(ax,'on');
            nCells    = numel(cellLabels);
            posVec    = 1:nCells;          % positions for each cell along the categorical axis
            meanDotPosVec = posVec + [-0.3,0.3,-0.3,0.3];
            cellMeans = nan(1, nCells);
            boxH      = 0.55;
            jitterAmp = boxH * 0.3;

            grpStr = string(T.group);
            visStr = string(T.visit);
            valVec = T.(muscleName);

            connectorPairs = {1:2, 3:4};   % {OA Pre/Post, YA Pre/Post}
            offsetPerCell = {jitterAmp,-jitterAmp,jitterAmp,-jitterAmp};
            connectorCols  = {oaCol, yaCol};

            %set up marker color, the fill should be none when the
            %cellFilled is false.
            dotCol = num2cell(cellCol,2);
            dotCol(~cellFilled) = {'none'};
            meanDotCols = reshape(repmat(connectorCols,2,1),[],1);
            meanDotCols(~cellFilled) = {'none'};
            
            % ------------------------------------------------------------------
            % If pairing subjects: pre-build a per-group subject -> offset map
            % so the same subject sits at the same offset in Pre AND Post (line
            % endpoints land exactly on the dots). Offsets are deterministic
            % from sorted subject IDs (no RNG, no reseeding).
            % ------------------------------------------------------------------
            if pairSubjects
                subStr      = string(T.(subjectCol));
                cellSubjData = cell(1, nCells);   % stash for pair-line drawing
            end

            for k = 1:nCells
                mask = (grpStr == string(cellGroups{k})) & ...
                       (visStr == string(cellVisits{k})) & ...
                       ~isnan(valVec);
                d = valVec(mask);
                if isempty(d), continue; end

                cellMeans(k) = mean(d);

                % Draw the box (orientation-dependent)
                if horizontalBar
                    emgAnalysis.aiUtils.drawHBox(ax, d, posVec(k), cellCol(k,:), boxH, cellFilled(k));
                else
                    emgAnalysis.aiUtils.drawVBox(ax, d, posVec(k), cellCol(k,:), boxH, cellFilled(k));
                end

                % --- Per-dot offset along the categorical axis ---
                if pairSubjects
                    % Subject-keyed offset (same value in Pre/Post -> line
                    % endpoints land on dots).
                    cellSubs = subStr(mask);
                    offs = repmat(offsetPerCell{k},1,length(cellSubs));
                    cellSubjData{k} = struct( ...
                        'subj',   cellSubs(:), ...
                        'val',    d(:), ...
                        'offset', offs(:));
                else
                    % Original behaviour: deterministic spread (don't reseed RNG)
                    n = numel(d);
                    if n == 1
                        offs = 0;
                    else
                        offs = linspace(-1, 1, n)';
                        offs = offs(randperm(n));
                    end
                    offs = offs * jitterAmp;
                end

                if horizontalBar
                    plot(ax, d, posVec(k) + offs, 'o', ...
                        'MarkerSize', 3.2, ...
                        'MarkerFaceColor', dotCol{k,:}, ...
                        'MarkerEdgeColor', cellCol(k,:) * 0.5, 'LineWidth', 0.3, ...
                        'HandleVisibility', 'off');
                else
                    plot(ax, posVec(k) + offs, d, 'o', ...
                        'MarkerSize', 3.2, ...
                        'MarkerFaceColor', dotCol{k,:}, ...
                        'MarkerEdgeColor', cellCol(k,:) * 0.5, 'LineWidth', 0.3, ...
                        'HandleVisibility', 'off');
                end
            end

            % --- Per-subject Pre->Post connectors (faint; drawn beneath the
            %     bold group-mean line that follows below) -------------------
            if pairSubjects
                for cp = 1:numel(connectorPairs)
                    idx   = connectorPairs{cp};
                    preK  = idx(1);
                    postK = idx(2);
                    if isempty(cellSubjData{preK}) || isempty(cellSubjData{postK})
                        continue;
                    end
                    preD  = cellSubjData{preK};
                    postD = cellSubjData{postK};
                    [commonSubj, ia, ib] = intersect(preD.subj, postD.subj, 'stable');
                    if isempty(commonSubj), continue; end
                    col = connectorCols{cp};
                    for jj = 1:numel(commonSubj)
                        v1 = preD.val(ia(jj));   o1 = posVec(preK)  + preD.offset(ia(jj));
                        v2 = postD.val(ib(jj));  o2 = posVec(postK) + postD.offset(ib(jj));
                        if horizontalBar
                            plot(ax, [v1 v2], [o1 o2], '-', ...
                                'Color', [col 0.2], 'LineWidth', 0.5, ...
                                'HandleVisibility', 'off');
                        else
                            plot(ax, [o1 o2], [v1 v2], '-', ...
                                'Color', [col 0.2], 'LineWidth', 0.5, ...
                                'HandleVisibility', 'off');
                        end
                    end
                end
            end

            % --- Connect within-group means (OA Pre->Post, YA Pre->Post) ---
            for cp = 1:numel(connectorPairs)
                idx = connectorPairs{cp};
                col = connectorCols{cp};
                if ~all(~isnan(cellMeans(idx))), continue; end
                if horizontalBar
                    plot(ax, cellMeans(idx), meanDotPosVec(idx), '-', ...
                        'Color', col, 'LineWidth', 1.8, 'HandleVisibility', 'off');
                    %plot dot1 and dot2 in different fill (dot2 should be
                    %unfilled)
                    plot(ax, cellMeans(idx(1)), meanDotPosVec(idx(1)), 'd', ...
                        'MarkerSize', 5, 'MarkerFaceColor', meanDotCols{idx(1)}, ...
                        'MarkerEdgeColor', col * 0.5, 'LineWidth', 0.4, ...
                        'HandleVisibility', 'off');
                    plot(ax, cellMeans(idx(2)), meanDotPosVec(idx(2)), 'd', ...
                        'MarkerSize', 5, 'MarkerFaceColor', meanDotCols{idx(2)}, ...
                        'MarkerEdgeColor', col * 0.5, 'LineWidth', 0.4, ...
                        'HandleVisibility', 'off');
                else
                    plot(ax, meanDotPosVec(idx), cellMeans(idx), '-', ...
                        'Color', col, 'LineWidth', 1.8, 'HandleVisibility', 'off');
                    plot(ax, meanDotPosVec(idx(1)), cellMeans(idx(1)), 'd', ...
                        'MarkerSize', 5, 'MarkerFaceColor', meanDotCols{idx(1)}, ...
                        'MarkerEdgeColor', col * 0.5, 'LineWidth', 0.4, ...
                        'HandleVisibility', 'off');
                    plot(ax, meanDotPosVec(idx(2)), cellMeans(idx(2)), 'd', ...
                        'MarkerSize', 5, 'MarkerFaceColor', meanDotCols{idx(2)}, ...
                        'MarkerEdgeColor', col * 0.5, 'LineWidth', 0.4, ...
                        'HandleVisibility', 'off');
                end
            end

            % --- Axis cosmetics ---
            if horizontalBar
                yticks(ax, posVec);
                yticklabels(ax, cellLabels);
                ylim(ax, [0.4, nCells + 0.6]);
                ax.YDir = 'reverse';
                xlabel(ax, muscleName, 'FontSize', fs.axlbl);
            else
                xticks(ax, posVec);
                if showXTickLabels
                    xticklabels(ax, cellLabels);
                else
                    xticklabels(ax, repmat({''}, 1, numel(posVec)));
                end
                xlim(ax, [0.4, nCells + 0.6]);
                ax.YDir = 'normal';
                ylabel(ax, muscleName, 'FontSize', fs.axlbl);
            end

            % ------------------------------------------------------------------
            % Significance brackets (group comparison within visit).
            % Each bracket spans the two cell positions in sigBrackets(i).pos and
            % is drawn just beyond the data on the VALUE axis (a horizontal line
            % above the boxes in vertical mode; to the right of the boxes in
            % horizontal mode). Color is decided by the caller (red = FDR-sig,
            % black = uncorrected-only). Multiple brackets are stacked so they do
            % not overlap.
            % ------------------------------------------------------------------
            if ~isempty(sigBrackets)
                if horizontalBar
                    vlim = xlim(ax);            % value axis = x
                else
                    vlim = ylim(ax);            % value axis = y
                end
                vspan = diff(vlim);
                if vspan <= 0, vspan = 1; end
                base = vlim(2) + 0.04 * vspan;  % first bracket just past the data
                step = 0.07 * vspan;            % spacing between stacked brackets
                tick = 0.05 * vspan;            % small end-cap length
                topV = base;
                for i = 1:numel(sigBrackets)
                    p  = sigBrackets(i).pos;
                    c  = sigBrackets(i).color;
                    ls = sigBrackets(i).LineStyle;
                    lv = base + (i-1) * step;   % value-axis level for this bracket
                    topV = max(topV, lv);
                    p1 = min(p);  p2 = max(p);
                    if horizontalBar
                        % value axis = x; categorical axis = y
                        line(ax, [lv lv], [p1 p2], 'LineStyle',ls, 'Color', c, 'LineWidth', 1.6, ...
                            'HandleVisibility', 'off');
                        line(ax, [lv lv-tick], [p1 p1], 'Color', c, 'LineWidth', 1.6, ...
                            'HandleVisibility', 'off');
                        line(ax, [lv lv-tick], [p2 p2], 'Color', c, 'LineWidth', 1.6, ...
                            'HandleVisibility', 'off');
                    else
                        % value axis = y; categorical axis = x
                        line(ax, [p1 p2], [lv lv], 'LineStyle',ls, 'Color', c, 'LineWidth', 1.6, ...
                            'HandleVisibility', 'off');
                        line(ax, [p1 p1], [lv lv-tick], 'Color', c, 'LineWidth', 1.6, ...
                            'HandleVisibility', 'off');
                        line(ax, [p2 p2], [lv lv-tick], 'Color', c, 'LineWidth', 1.6, ...
                            'HandleVisibility', 'off');
                    end
                end
                % Grow the value-axis limit so the top bracket stays visible.
                if horizontalBar
                    xlim(ax, [vlim(1), topV + 0.04*vspan]);
                else
                    ylim(ax, [vlim(1), topV + 0.04*vspan]);
                end
            end

            ax.FontSize = fs.tick;
            box(ax,'on');
            hold(ax,'off');
        end

        % =========================================================================
        % Helper: unpaired non-parametric group comparison within each visit,
        %         with Benjamini-Hochberg FDR correction across all tests.
        % =========================================================================
        function stats = groupCompareWithinVisit(T, msNames, cellGroups, cellVisits, alpha)
            %GROUPCOMPAREWITHINVISIT Unpaired non-parametric group comparison per
            %muscle, within each visit, with Benjamini-Hochberg FDR correction.
            %   For every muscle in msNames the two groups (unique(cellGroups)) are
            %   compared within each visit (unique(cellVisits)) using a Mann-Whitney
            %   U test (ranksum; unpaired / between-subjects, two-sided). All
            %   muscle x visit uncorrected p-values are pooled and FDR-corrected
            %   together via emgAnalysis.aiUtils.bh_fdr, so e.g. 20 muscles x 2
            %   visits yields 40 simultaneous tests. NaN values are dropped per cell
            %   before testing; a comparison with an empty group on either side
            %   yields NaN and is excluded from the FDR pool.
            %
            % [OUTPUT]
            %   - stats: struct with fields (nM = #muscles, nV = #visits)
            %        - testName:       char, name of the test used.
            %        - muscle:         nM x 1 string, muscle names (order of msNames).
            %        - visit:          1 x nV string, visit labels (order encountered).
            %        - groupsCompared: 1 x 2 string, [group1 group2] compared (g1 vs g2).
            %        - p_uncorr:       nM x nV double, uncorrected two-sided p-values.
            %        - p_corr:         nM x nV double, BH-FDR corrected p-values.
            %        - stat_ranksum:   nM x nV double, Wilcoxon rank-sum W statistic
            %             (sum of ranks of group1 in the pooled ranking).
            %        - stat_zval:      nM x nV double, normal-approx z (NaN when
            %             ranksum used the exact distribution and returned no z).
            %        - n1:             nM x nV double, group1 sample size per cell.
            %        - n2:             nM x nV double, group2 sample size per cell.
            %        - alpha:          scalar significance level (stored for reference).
            % [INPUT]
            %   - T:          table with columns 'group', 'visit', and one column per
            %        muscle named in msNames.
            %   - msNames:    cellstr / string array of muscle (column) names, nM long.
            %   - cellGroups: cell array of group labels for the plotted cells; the
            %        two groups compared are unique(cellGroups,'stable').
            %   - cellVisits: cell array of visit labels for the plotted cells; the
            %        visits tested are unique(cellVisits,'stable').
            %   - alpha:      OPTIONAL scalar. DEFAULT utils.autoStudyConst.alpha_val.
            %        Stored in the output only; does not change p-values.
            %
            % Examples:
            %   s = emgAnalysis.aiUtils.groupCompareWithinVisit(T, msNames, ...
            %           {'OA','OA','YA','YA'}, {'Pre','Post','Pre','Post'});
            %
            % See also: RANKSUM, emgAnalysis.aiUtils.bh_fdr

            % $Author: Shuqi Liu $	$Date: 2026/08/10 $	$Revision: 0.1 $
            % Copyright: Sensorimotor Learning Laboratory 2026

            if nargin < 5 || isempty(alpha)
                alpha = utils.autoStudyConst.alpha_val;
            end

            msNames = cellstr(string(msNames(:)));
            grps    = unique(string(cellGroups), 'stable');
            visits  = unique(string(cellVisits), 'stable');
            nM = numel(msNames);
            nV = numel(visits);

            p_uncorr     = nan(nM, nV);
            stat_ranksum = nan(nM, nV);
            stat_zval    = nan(nM, nV);
            n1 = nan(nM, nV);
            n2 = nan(nM, nV);

            if numel(grps) ~= 2
                warning(['groupCompareWithinVisit expects exactly 2 groups; found ' ...
                         '%d (%s). Returning NaN p-values.'], ...
                         numel(grps), strjoin(cellstr(grps), ', '));
                g1 = ""; g2 = "";
            else
                g1 = grps(1);  g2 = grps(2);
                grpStr = string(T.group);
                visStr = string(T.visit);
                for m = 1:nM
                    if ~ismember(msNames{m}, T.Properties.VariableNames)
                        continue;                 % missing muscle column -> leave NaN
                    end
                    val = T.(msNames{m});
                    for v = 1:nV
                        mask1 = (grpStr == g1) & (visStr == visits(v));
                        mask2 = (grpStr == g2) & (visStr == visits(v));
                        x = val(mask1);  x = x(~isnan(x));
                        y = val(mask2);  y = y(~isnan(y));
                        n1(m, v) = numel(x);
                        n2(m, v) = numel(y);
                        if isempty(x) || isempty(y)
                            continue;             % cannot test -> NaN
                        end
                        [p, ~, st] = ranksum(x, y);
                        p_uncorr(m, v) = p;
                        if isfield(st, 'ranksum'), stat_ranksum(m, v) = st.ranksum; end
                        if isfield(st, 'zval'),    stat_zval(m, v)    = st.zval;    end
                    end
                end
            end

            % --- FDR correction over all valid (non-NaN) muscle x visit tests ---
            p_corr   = nan(nM, nV);
            validIdx = ~isnan(p_uncorr);
            if any(validIdx(:))
                fdr = emgAnalysis.aiUtils.bh_fdr(p_uncorr(validIdx), alpha);
                p_corr(validIdx) = fdr.p_adj;
            end

            stats = struct();
            stats.testName       = 'Mann-Whitney U (ranksum, unpaired, two-sided)';
            stats.muscle         = string(msNames(:));
            stats.visit          = visits(:).';
            stats.groupsCompared = [g1, g2];
            stats.p_uncorr       = p_uncorr;
            stats.p_corr         = p_corr;
            stats.stat_ranksum   = stat_ranksum;
            stats.stat_zval      = stat_zval;
            stats.n1             = n1;
            stats.n2             = n2;
            stats.alpha          = alpha;
        end

        % =========================================================================
        % Helper: add a "cell" legend identifying the four group x session
        % combinations on the given axes. MOD 1.
        %
        % Uses square-marker proxy lines (drawn off-data) so the legend can be
        % built without affecting the data range. 'Location','best' lets MATLAB
        % keep it out of the way of the boxes.
        % =========================================================================
        function addCellLegend(ax, oaCol, yaCol, fs)
            hold(ax, 'on');

            mkSize = 9;

            h_oa_pre  = plot(ax, NaN, NaN, 's', ...
                'MarkerSize', mkSize, ...
                'MarkerFaceColor', oaCol, ...
                'MarkerEdgeColor', oaCol * 0.7, ...
                'LineStyle', 'none', 'LineWidth', 1.4, ...
                'DisplayName', 'OA Pre');

            h_oa_post = plot(ax, NaN, NaN, 's', ...
                'MarkerSize', mkSize, ...
                'MarkerFaceColor', 'w', ...
                'MarkerEdgeColor', oaCol * 0.7, ...
                'LineStyle', 'none', 'LineWidth', 1.4, ...
                'DisplayName', 'OA Post');

            h_ya_pre  = plot(ax, NaN, NaN, 's', ...
                'MarkerSize', mkSize, ...
                'MarkerFaceColor', yaCol, ...
                'MarkerEdgeColor', yaCol * 0.7, ...
                'LineStyle', 'none', 'LineWidth', 1.4, ...
                'DisplayName', 'YA Pre');

            h_ya_post = plot(ax, NaN, NaN, 's', ...
                'MarkerSize', mkSize, ...
                'MarkerFaceColor', 'w', ...
                'MarkerEdgeColor', yaCol * 0.7, ...
                'LineStyle', 'none', 'LineWidth', 1.4, ...
                'DisplayName', 'YA Post');

            lgd = legend(ax, [h_oa_pre, h_oa_post, h_ya_pre, h_ya_post], ...
                'Location', 'best', ...
                'NumColumns', 2, ...
                'FontSize', fs.legend, ...
                'Box', 'on');
            title(lgd, 'Cell', 'FontSize', fs.legend);

            hold(ax, 'off');
        end

        % =========================================================================
        % Helper: draw a single horizontal box at y0 (used when horizontalBar=true)
        % =========================================================================
        function drawHBox(ax, d, y0, color, boxH, filled)
            if isempty(d), return; end
            q  = quantile(d, [0.25 0.5 0.75]);
            iq = q(3) - q(1);
            wLo = max(min(d), q(1) - 1.5*iq);
            wHi = min(max(d), q(3) + 1.5*iq);
            h2 = boxH/2;

            % Box appearance: solid (Pre) vs open (Post)
            if filled
                faceCol   = color;
                faceAlpha = 0.55;       % semi-transparent so dots remain visible
            else
                faceCol   = [1 1 1];
                faceAlpha = 1;          % ignored when FaceColor='none'
            end

            patch(ax, [q(1) q(3) q(3) q(1)], ...
                      [y0-h2 y0-h2 y0+h2 y0+h2], faceCol, ...
                'EdgeColor', color * 0.7, ...
                'FaceAlpha', faceAlpha, 'LineWidth', 1.4, ...
                'HandleVisibility', 'off');

            % Median (in group color so it reads against either box style)
            line(ax, [q(2) q(2)], [y0-h2 y0+h2], ...
                'Color', color * 0.4, 'LineWidth', 1.8, ...
                'HandleVisibility', 'off');

            % Whiskers + caps
            line(ax, [wLo q(1)], [y0 y0], ...
                'Color', color * 0.6, 'LineWidth', 1.0, ...
                'HandleVisibility', 'off');
            line(ax, [q(3) wHi], [y0 y0], ...
                'Color', color * 0.6, 'LineWidth', 1.0, ...
                'HandleVisibility', 'off');
            line(ax, [wLo wLo], [y0-h2*0.5 y0+h2*0.5], ...
                'Color', color * 0.6, 'LineWidth', 1.0, ...
                'HandleVisibility', 'off');
            line(ax, [wHi wHi], [y0-h2*0.5 y0+h2*0.5], ...
                'Color', color * 0.6, 'LineWidth', 1.0, ...
                'HandleVisibility', 'off');
        end

        % =========================================================================
        % Helper: draw a single vertical box at x0 (used when horizontalBar=false)
        %         Mirror of drawHBox with x/y swapped.
        % =========================================================================
        function drawVBox(ax, d, x0, color, boxW, filled)
            if isempty(d), return; end
            q  = quantile(d, [0.25 0.5 0.75]);
            iq = q(3) - q(1);
            wLo = max(min(d), q(1) - 1.5*iq);
            wHi = min(max(d), q(3) + 1.5*iq);
            h2 = boxW/2;

            if filled
                faceCol   = color;
                faceAlpha = 0.55;
            else
                faceCol   = [1 1 1];
                faceAlpha = 1;
            end

            % Vertical box (IQR rectangle)
            patch(ax, [x0-h2 x0+h2 x0+h2 x0-h2], ...
                      [q(1)  q(1)  q(3)  q(3) ], faceCol, ...
                'EdgeColor', color * 0.7, ...
                'FaceAlpha', faceAlpha, 'LineWidth', 1.4, ...
                'HandleVisibility', 'off');

            % Median (horizontal line across the box)
            line(ax, [x0-h2 x0+h2], [q(2) q(2)], ...
                'Color', color * 0.4, 'LineWidth', 1.8, ...
                'HandleVisibility', 'off');

            % Whiskers + caps (vertical stems with horizontal caps)
            line(ax, [x0 x0], [wLo q(1)], ...
                'Color', color * 0.6, 'LineWidth', 1.0, ...
                'HandleVisibility', 'off');
            line(ax, [x0 x0], [q(3) wHi], ...
                'Color', color * 0.6, 'LineWidth', 1.0, ...
                'HandleVisibility', 'off');
            line(ax, [x0-h2*0.5 x0+h2*0.5], [wLo wLo], ...
                'Color', color * 0.6, 'LineWidth', 1.0, ...
                'HandleVisibility', 'off');
            line(ax, [x0-h2*0.5 x0+h2*0.5], [wHi wHi], ...
                'Color', color * 0.6, 'LineWidth', 1.0, ...
                'HandleVisibility', 'off');
        end

        % =========================================================================
        % Helper: effect-size subplot.
        %   - Interaction always shown; group/visit gated on interaction n.s.
        %   - Threshold reference lines at +/- esThresh(1..3):
        %       esThresh(1) -> dash-dot (-.)
        %       esThresh(2) -> dotted   (:)
        %       esThresh(3) -> dashed   (--)
        %     Plus a zero line.
        %   - Optional in-axes legend identifying the 3 thresholds (showLegend).
        %   - Orientation switched by horizontalBar.
        %   - showXTickLabels (vertical mode only): when false, tick text on
        %     the categorical (x) axis is suppressed; tick marks remain.
        % =========================================================================
        function drawESRow(ax, m, intSigAll, grpSigAll, visSigAll, ...
                           esIntAll, esGrpAll, esVisAll, ...
                           ciIntAll, ciGrpAll, ciVisAll, ...
                           esThresh, esThreshLbl, esLabel, sigColors, fs, ...
                           horizontalBar, showLegend, showXTickLabels, ...
                           intVsBaseSigAll, grpVsBaseSigAll, visVsBaseSigAll, ...
                           intVsSSBSigAll,  grpVsSSBSigAll,  visVsSSBSigAll, ...
                           intTostSigAll,   grpTostSigAll,   visTostSigAll)
            if nargin < 17 || isempty(horizontalBar),    horizontalBar    = true;  end
            if nargin < 18 || isempty(showLegend),       showLegend       = false; end
            if nargin < 19 || isempty(showXTickLabels),  showXTickLabels  = true;  end
            % Followup FDR significance arrays (default all-false — backward-compatible)
            if nargin < 20 || isempty(intVsBaseSigAll),  intVsBaseSigAll  = false(size(intSigAll)); end
            if nargin < 21 || isempty(grpVsBaseSigAll),  grpVsBaseSigAll  = false(size(grpSigAll)); end
            if nargin < 22 || isempty(visVsBaseSigAll),  visVsBaseSigAll  = false(size(visSigAll)); end
            if nargin < 23 || isempty(intVsSSBSigAll),   intVsSSBSigAll   = false(size(intSigAll)); end
            if nargin < 24 || isempty(grpVsSSBSigAll),   grpVsSSBSigAll   = false(size(grpSigAll)); end
            if nargin < 25 || isempty(visVsSSBSigAll),   visVsSSBSigAll   = false(size(visSigAll)); end
            % TOST equivalence significance arrays (default all-false — backward-compatible)
            if nargin < 26 || isempty(intTostSigAll),    intTostSigAll    = false(size(intSigAll)); end
            if nargin < 27 || isempty(grpTostSigAll),    grpTostSigAll    = false(size(grpSigAll)); end
            if nargin < 28 || isempty(visTostSigAll),    visTostSigAll    = false(size(visSigAll)); end

            hold(ax,'on');

            intSig = intSigAll(m);
            grpSig = grpSigAll(m);
            visSig = visSigAll(m);

            % --- Term 1: interaction (always shown) ---
            emgAnalysis.aiUtils.drawESPoint(ax, 1, esIntAll(m), ciIntAll(:,m), ...
                intSigAll(m), intVsSSBSigAll(m), intVsBaseSigAll(m), esThresh, horizontalBar);

            % --- Terms 2 & 3: group / visit, gated on interaction n.s. ---
            %do not gate, always show effects for inter and each main
            %effect.
            % if ~intSig
                emgAnalysis.aiUtils.drawESPoint(ax, 2, esGrpAll(m), ciGrpAll(:,m), ...
                    grpSigAll(m), grpVsSSBSigAll(m), grpVsBaseSigAll(m), esThresh, horizontalBar);
                emgAnalysis.aiUtils.drawESPoint(ax, 3, esVisAll(m), ciVisAll(:,m), ...
                    visSigAll(m), visVsSSBSigAll(m), visVsBaseSigAll(m), esThresh, horizontalBar);
            % else
            %     if horizontalBar
            %         sigText = 'sig inter';   % single line in horizontal mode
            %     else
            %         sigText = sprintf('sig\ninter');  % two lines in vertical mode
            %     end
            %     for pp = 2:3
            %         if horizontalBar
            %             text(ax, 0, pp, sigText, ...
            %                 'HorizontalAlignment','center', 'VerticalAlignment','middle', ...
            %                 'FontSize', fs.siginter, 'FontWeight','bold', ...
            %                 'FontAngle','italic', 'Color',[0.35 0.35 0.35]);
            %         else
            %             text(ax, pp, 0, sigText, ...
            %                 'HorizontalAlignment','center', 'VerticalAlignment','middle', ...
            %                 'FontSize', fs.siginter, 'FontWeight','bold', ...
            %                 'FontAngle','italic', 'Color',[0.35 0.35 0.35]);
            %         end
            %     end
            % end

            % --- Reference lines: zero + esThresh(1..3) ---
            refHandles = gobjects(1,3);
            if horizontalBar
                xline(ax, 0, 'k-', 'LineWidth', 0.6);
                if numel(esThresh) >= 1
                    refHandles(1) = xline(ax,  esThresh(1), 'k-.', 'LineWidth', 0.9);
                                    xline(ax, -esThresh(1), 'k-.', 'LineWidth', 0.9);
                end
                if numel(esThresh) >= 2
                    refHandles(2) = xline(ax,  esThresh(2), 'k:',  'LineWidth', 0.9);
                                    xline(ax, -esThresh(2), 'k:',  'LineWidth', 0.9);
                end
                if numel(esThresh) >= 3
                    refHandles(3) = xline(ax,  esThresh(3), 'k--', 'LineWidth', 0.9);
                                    xline(ax, -esThresh(3), 'k--', 'LineWidth', 0.9);
                end
            else
                yline(ax, 0, 'k-', 'LineWidth', 0.6);
                if numel(esThresh) >= 1
                    refHandles(1) = yline(ax,  esThresh(1), 'k-.', 'LineWidth', 0.9);
                                    yline(ax, -esThresh(1), 'k-.', 'LineWidth', 0.9);
                end
                if numel(esThresh) >= 2
                    refHandles(2) = yline(ax,  esThresh(2), 'k:',  'LineWidth', 0.9);
                                    yline(ax, -esThresh(2), 'k:',  'LineWidth', 0.9);
                end
                if numel(esThresh) >= 3
                    refHandles(3) = yline(ax,  esThresh(3), 'k--', 'LineWidth', 0.9);
                                    yline(ax, -esThresh(3), 'k--', 'LineWidth', 0.9);
                end
            end

            % --- Axis cosmetics ---
            if horizontalBar
                yticks(ax, 1:3);
                yticklabels(ax, {'Inter','Group','Visit'});
                ylim(ax, [0.5 3.5]);
                ax.YDir = 'reverse';
                xlabel(ax, char(esLabel), 'FontSize', fs.axlbl);
            else
                xticks(ax, 1:3);
                if showXTickLabels
                    xticklabels(ax, {'Inter','Group','Visit'});
                else
                    xticklabels(ax, {'','',''});
                end
                xlim(ax, [0.5 3.5]);
                ax.YDir = 'normal';
                ylabel(ax, char(esLabel), 'FontSize', fs.axlbl);
            end
            ax.FontSize = fs.tick;
            box(ax,'on');

            % --- Asterisks at axis edge for main-test significant terms ---
            % Placed AFTER axis cosmetics so XLim/YLim are stable.
            % Horizontal: * at right edge of x-axis, y = term row (1/2/3).
            % Vertical:   * at top  edge of y-axis, x = term col (1/2/3).
            %
            % TOST equivalence-significant terms get a red "tost" label placed
            % BELOW the * (in screen coordinates). The TOST label is drawn
            % INDEPENDENTLY of the *: both, one, or neither can appear for a
            % given term — the * follows mainDataFdr (with the interaction-gate
            % for group/visit), while "tost" follows tost.{interaction,grp,vis}
            % directly with no gating.
            % --- Specificity markers at axis edge (matches plotEffectSizeBars) ---
            % '<' = significant vs speed-specific baseline (vsSSBSig)
            % '+' = significant vs baseline (vsBaseSig), offset slightly further
            % Both gated for group/visit: not drawn when interaction is sig.
            % TOST equivalence label is independent of the above.
            tostColor = [0.85 0.15 0.15];
            if horizontalBar
                axEdge   = ax.XLim(2);
                tostDy   = 0.25;
                ssbArgs  = {'HorizontalAlignment','left', 'VerticalAlignment','middle', ...
                            'FontSize',12, 'FontWeight','bold', 'Color','k', 'Clipping','off'};
                baseArgs = {'HorizontalAlignment','left', 'VerticalAlignment','middle', ...
                            'FontSize',12, 'FontWeight','bold', 'Color','k', 'Clipping','off'};
                tostArgs = {'HorizontalAlignment','left', 'VerticalAlignment','top', ...
                            'FontSize',9,  'FontWeight','bold', 'Color',tostColor, 'Clipping','off'};
                % '<' for vsSSBSig (gated for group/visit)
                if intVsSSBSigAll(m)
                    text(ax, axEdge,      1, '<', ssbArgs{:});
                end
                if ~intSig && grpVsSSBSigAll(m)
                    text(ax, axEdge,      2, '<', ssbArgs{:});
                end
                if ~intSig && visVsSSBSigAll(m)
                    text(ax, axEdge,      3, '<', ssbArgs{:});
                end
                % '+' for vsBaseSig (gated for group/visit), offset slightly right
                if intVsBaseSigAll(m)
                    text(ax, axEdge*1.05, 1, '+', baseArgs{:});
                end
                if ~intSig && grpVsBaseSigAll(m)
                    text(ax, axEdge*1.05, 2, '+', baseArgs{:});
                end
                if ~intSig && visVsBaseSigAll(m)
                    text(ax, axEdge*1.05, 3, '+', baseArgs{:});
                end
                % TOST labels (red), independent of main sig
                if intTostSigAll(m)
                    text(ax, axEdge, 1 + tostDy, ' tost', tostArgs{:});
                end
                if grpTostSigAll(m)
                    text(ax, axEdge, 2 + tostDy, ' tost', tostArgs{:});
                end
                if visTostSigAll(m)
                    text(ax, axEdge, 3 + tostDy, ' tost', tostArgs{:});
                end
            else
                axEdge   = ax.YLim(2);
                ssbArgs  = {'HorizontalAlignment','center', 'VerticalAlignment','bottom', ...
                            'FontSize',12, 'FontWeight','bold', 'Color','k', 'Clipping','off'};
                baseArgs = {'HorizontalAlignment','center', 'VerticalAlignment','bottom', ...
                            'FontSize',12, 'FontWeight','bold', 'Color','k', 'Clipping','off'};
                tostArgs = {'HorizontalAlignment','center', 'VerticalAlignment','top', ...
                            'FontSize',9,  'FontWeight','bold', 'Color',tostColor, 'Clipping','off'};
                % '<' for vsSSBSig (gated for group/visit)
                if intVsSSBSigAll(m)
                    text(ax, 1, axEdge,      '<', ssbArgs{:});
                end
                if ~intSig && grpVsSSBSigAll(m)
                    text(ax, 2, axEdge,      '<', ssbArgs{:});
                end
                if ~intSig && visVsSSBSigAll(m)
                    text(ax, 3, axEdge,      '<', ssbArgs{:});
                end
                % '+' for vsBaseSig (gated for group/visit), offset slightly above
                if intVsBaseSigAll(m)
                    text(ax, 1, axEdge*1.05, '+', baseArgs{:});
                end
                if ~intSig && grpVsBaseSigAll(m)
                    text(ax, 2, axEdge*1.05, '+', baseArgs{:});
                end
                if ~intSig && visVsBaseSigAll(m)
                    text(ax, 3, axEdge*1.05, '+', baseArgs{:});
                end
                % TOST labels (red), independent of main sig
                if intTostSigAll(m)
                    text(ax, 1, axEdge, 'tost', tostArgs{:});
                end
                if grpTostSigAll(m)
                    text(ax, 2, axEdge, 'tost', tostArgs{:});
                end
                if visTostSigAll(m)
                    text(ax, 3, axEdge, 'tost', tostArgs{:});
                end
            end

            % --- Legend (only on the designated subplot, e.g. column2 / row2) ---
            if showLegend
                valid = isgraphics(refHandles);
                if any(valid)
                    idx          = find(valid);
                    validHandles = refHandles(idx);
                    lgd = legend(ax, validHandles, esThreshLbl, ...
                        'Location','best', 'Interpreter','tex', ...
                        'FontSize', fs.legend, 'Box','on');
                    title(lgd, char(esLabel), 'FontSize', fs.legend);
                end
            end

            hold(ax,'off');
        end

        % =========================================================================
        % Helper: one effect-size point + CI line.
        %   Color scheme matches plotEffectSizeBars:
        %     CI line + dot color driven by effect-size magnitude:
        %       |esMu| >= esThresh(3)  ->  red    [0.85 0.15 0.15]  (large)
        %       |esMu| >= esThresh(2)  ->  purple [0.55 0.20 0.65]  (medium-large)
        %       otherwise              ->  gray   [0.25 0.25 0.25]
        %   Fill: dot filled when mainSig (significant in main FDR test); open otherwise.
        %   vsSSBSig / vsBaseSig: received for API compatibility; '<' and '+'
        %     markers at the axis edge are drawn by the caller (drawESRow).
        %   Orientation switched by horizontalBar:
        %       true  -> p is the y-position, esMu is on x, CI runs along x.
        %       false -> p is the x-position, esMu is on y, CI runs along y.
        % =========================================================================
        function drawESPoint(ax, p, esMu, ciVec, mainSig, vsSSBSig, vsBaseSig, esThresh, horizontalBar)

            if nargin < 9 || isempty(horizontalBar), horizontalBar = true;  end
            if nargin < 8 || isempty(esThresh),      esThresh      = [];    end
            if nargin < 7 || isempty(vsBaseSig),     vsBaseSig     = false; end
            if nargin < 6 || isempty(vsSSBSig),      vsSSBSig      = false; end
            if nargin < 5 || isempty(mainSig),       mainSig       = false; end
            if isnan(esMu) || any(isnan(ciVec)), return; end

            % Color encoding: effect-size magnitude (matches plotEffectSizeBars)
            largEfColor = [0.85 0.15 0.15];   % red    — large effect
            medEfColor  = [0.55 0.20 0.65];   % purple — medium-to-large effect
            grayColor   = [0.25 0.25 0.25];   % gray   — small effect

            if numel(esThresh) >= 3 && abs(esMu) >= esThresh(3)
                dotColor = largEfColor;
            elseif numel(esThresh) >= 2 && abs(esMu) >= esThresh(2)
                dotColor = medEfColor;
            else
                dotColor = grayColor;
            end

            ciColor   = dotColor;
            ciWidth   = 1.6;
            edgeColor = dotColor * 0.6;

            % Fill encoding: filled when mainSig (matches plotEffectSizeBars)
            if mainSig
                markerFace = dotColor;
            else
                markerFace = 'none';   % open dot
            end

            if horizontalBar
                % CI is horizontal at row p
                line(ax, ciVec(:).', [p p], 'Color', ciColor, 'LineWidth', ciWidth);
                plot(ax, esMu, p, 'o', ...
                    'MarkerSize', 7, ...
                    'MarkerFaceColor', markerFace, ...
                    'MarkerEdgeColor', edgeColor, 'LineWidth', 1.0);
            else
                % CI is vertical at column p
                line(ax, [p p], ciVec(:).', 'Color', ciColor, 'LineWidth', ciWidth);
                plot(ax, p, esMu, 'o', ...
                    'MarkerSize', 7, ...
                    'MarkerFaceColor', markerFace, ...
                    'MarkerEdgeColor', edgeColor, 'LineWidth', 1.0);
            end
        end

        % =========================================================================
        % plotMusclePerLegTost
        %   Per-muscle figure pairing raw data (drawBoxRow) with a TOST equivalence
        %   effect-size panel. Layout mirrors plotMusclePerLegSummary, but with
        %   raw+TOST in 1:1 spans rather than raw+ES in 2:1.
        %
        %   Layout (totalLegs = 2):
        %       horizontalBar = true  -> msPerLeg rows x 4 cols
        %                                 col 1: Fast raw   col 2: Fast TOST
        %                                 col 3: Slow raw   col 4: Slow TOST
        %       horizontalBar = false -> 4 rows x msPerLeg cols
        %                                 row 1: Fast raw   row 2: Fast TOST
        %                                 row 3: Slow raw   row 4: Slow TOST
        %   When msPerLeg == 'both' the slow column/row is dropped (2 panels per muscle).
        %
        %   TOST panel rules (per muscle, per term position 1=Inter, 2=Group, 3=Visit):
        %       - Pull row from `tosts` where muscle matches and Term matches
        %         {'group:visit','group','visit'} for positions {1,2,3}.
        %         If found, plot eta2P_obs as the dot and draw a line from the dot to
        %         eta2P_upper_90.
        %       - Pull row from `fdr_table` where muscle matches and term matches
        %         {'group:visit:condition','group:condition','visit:condition'} for
        %         positions {1,2,3}. If p_fdr_bh < alpha:
        %             sigMark = 'color' -> dot face/edge and connecting line drawn
        %                                  in the term color
        %             sigMark = 'fill'  -> dot face filled in the term color
        %                                  (line stays gray)
        %       - Reference lines and term-color scheme match plotMusclePerLegSummary
        %         (interaction = red, group = green, visit = purple).
        %
        % Inputs (in order):
        %   dataName       short string used in the figure title and name
        %   msPerLeg       integer (muscles per leg) OR the literal 'both' to draw a
        %                  single column/row per muscle (no Slow side)
        %   dataTable      MATLAB table with at least 'group','visit','subID' and one
        %                  column per muscle named in msNames
        %   tosts          table with columns: Term, eta2P_obs, eta2P_upper_90,
        %                  sesoi_eta2P, equivalent, muscle
        %                  (sesoi_eta2P and equivalent are not used here but expected
        %                  to be present)
        %   fdr_table      table with columns: muscle, term, p_fdr_bh
        %   sigMark        'color' or 'fill' -- controls how FDR-significant terms
        %                  are highlighted (see TOST panel rules above)
        %   msNames        cellstr/string array of muscle names (length 2*msPerLeg
        %                  for normal mode, length 1 for 'both' mode)
        %   esThresh       up to 3 effect-size thresholds for reference lines
        %                  (same semantics as plotMusclePerLegSummary)
        %   esThreshLbl    legend labels for the threshold reference lines
        %   esLabel        axis label for the TOST effect-size axis (e.g., '\eta_p^2')
        %   grpLabels      group labels used in the super-title (length 1 or 2)
        %   horizontalBar  true (default) for horizontal box rows; false for vertical
        %   figTitlePrefix optional prefix string for the figure title (default '')
        %   linkYs         optional logical, link all raw axes / link all TOST axes
        %                  (default false)
        %   alpha          optional FDR significance threshold (default 0.05)
        %
        % Output:
        %   fig            handle to the created figure
        % =========================================================================
        function fig = plotMusclePerLegTost(dataName, msPerLeg, dataTable, ...
            tosts, fdr_table, sigMark, ...
            msNames, esThresh, esThreshLbl, esLabel, grpLabels, horizontalBar, figTitlePrefix, ...
            linkYs, alpha)

            % ---------------------------------------------------------------------
            % Default values (preserve API consistency with plotMusclePerLegSummary)
            % ---------------------------------------------------------------------
            if nargin < 12 || isempty(horizontalBar),  horizontalBar  = true;  end
            if nargin < 13 || isempty(figTitlePrefix), figTitlePrefix = '';    end
            if nargin < 14 || isempty(linkYs),         linkYs         = false; end
            if nargin < 15 || isempty(alpha),          alpha          = utils.autoStudyConst.alpha_val;  end

            assert(ischar(sigMark) || isstring(sigMark), 'sigMark must be a char/string.');
            sigMark = lower(char(string(sigMark)));
            assert(ismember(sigMark, {'color','fill'}), ...
                'sigMark must be ''color'' or ''fill''.');

            % ---------------------------------------------------------------------
            % Setup & validation (mirrors plotMusclePerLegSummary)
            % ---------------------------------------------------------------------
            if ischar(msPerLeg) && strcmpi(msPerLeg,'both')
                totalLegs = 1;
                msPerLeg  = 1;
                nMuscles  = 1;
                fLegName  = 'Both';
                sLegName  = '';  % unused
            else
                totalLegs = 2;
                nMuscles  = 2 * msPerLeg;
                fLegName  = 'Fast';
                sLegName  = 'Slow';
            end

            assert(istable(dataTable), 'dataTable must be a MATLAB table.');
            assert(all(ismember({'group','visit'}, dataTable.Properties.VariableNames)), ...
                'dataTable must contain "group" and "visit" columns.');
            assert(numel(msNames) == nMuscles, ...
                'msNames must have 2*msPerLeg = %d elements.', nMuscles);
            assert(istable(tosts) || isempty(tosts), 'tosts must be a MATLAB table (or empty).');
            assert(istable(fdr_table) || isempty(fdr_table), ...
                'fdr_table must be a MATLAB table (or empty).');

            % Cell ordering (same scheme as plotMusclePerLegSummary)
            cellGroups = {'OA',  'OA',   'YA',  'YA' };
            cellVisits = {'Pre', 'Post', 'Pre', 'Post'};
            cellLabels = {'OA Pre','OA Post','YA Pre','YA Post'};

            % Group base colors:   OA = orange, YA = blue
            yaCol = [0      0.4470 0.7410];
            oaCol = [0.8500 0.3250 0.0980];

            cellCol    = [oaCol; oaCol; yaCol; yaCol];
            cellFilled = [true;  false; true;  false ];

            % Term colors -- identical mapping to plotMusclePerLegSummary
            % (interaction = red, group = green, visit = purple)
            sigColors = [0.85 0.15 0.15;   % interaction
                         0.20 0.60 0.35;   % group
                         0.55 0.20 0.65];  % visit

            % Centralised font sizes
            fs.tick     = 9;
            fs.axlbl    = 10;
            fs.title    = 11;
            fs.thresh   = 8;
            fs.siginter = 10;
            fs.sgtitle  = 14;
            fs.legend   = 8;

            % Term names: positions 1,2,3 -> Inter, Group, Visit
            % In `tosts.Term` these appear as 'group:visit', 'group', 'visit'.
            % In `fdr_table.term` we look at the *with-condition* interaction:
            %   'group:visit:condition', 'group:condition', 'visit:condition'.
            tostTerms = {'group:visit',           'group',           'visit'};
            fdrTerms  = {'group:visit:condition', 'group:condition', 'visit:condition'};

            % ---------------------------------------------------------------------
            % Figure (full screen) + tiled layout (orientation-dependent)
            %   Horizontal:  msPerLeg rows x (2*totalLegs) cols   (raw, TOST, raw, TOST)
            %   Vertical:    (2*totalLegs) rows x msPerLeg cols   (raw, TOST, raw, TOST)
            % ---------------------------------------------------------------------
            fig = figure('Name',[figTitlePrefix ' ' dataName ' Per-muscle TOST summary'],'Color','w');
            fig.Units = 'normalized';
            fig.OuterPosition = [0 0 1 1];
            rawaxes = []; efaxes = [];

            if horizontalBar
                tl = tiledlayout(fig, msPerLeg, 2 * totalLegs, ...
                    'TileSpacing','compact', 'Padding','compact');
            else
                tl = tiledlayout(fig, 2 * totalLegs, msPerLeg, ...
                    'TileSpacing','compact', 'Padding','compact');
            end

            for r = 1:msPerLeg
                mF = r;                 % fast-side muscle index
                mS = r + msPerLeg;      % slow-side muscle index

                showLegend     = (r == 1);   % ES-threshold legend only on the first TOST panel
                showCellLegend = (r == 1);   % cell-style legend only on the first raw panel

                % ----- x-tick label visibility (vertical mode only) ----------------
                if horizontalBar
                    showXTickLbl_FastRaw = true;
                    showXTickLbl_FastES  = true;
                    showXTickLbl_SlowRaw = true;
                    showXTickLbl_SlowES  = true;
                else
                    isCol1 = (r == 1);
                    if totalLegs > 1
                        % Slow rows are the bottom of each type
                        showXTickLbl_FastRaw = false;
                        showXTickLbl_FastES  = false;
                        showXTickLbl_SlowRaw = isCol1;
                        showXTickLbl_SlowES  = isCol1;
                    else
                        % Only Fast rows exist; they ARE the bottom of each type
                        showXTickLbl_FastRaw = isCol1;
                        showXTickLbl_FastES  = isCol1;
                        showXTickLbl_SlowRaw = false;   % unused
                        showXTickLbl_SlowES  = false;   % unused
                    end
                end

                if horizontalBar
                    % ====================== HORIZONTAL LAYOUT ======================
                    % --- Col 1: Fast raw ---
                    ax = nexttile(tl);
                    rawaxes(end+1) = ax;
                    emgAnalysis.aiUtils.drawBoxRow(ax, dataTable, char(string(msNames(mF))), ...
                        cellGroups, cellVisits, cellLabels, cellCol, cellFilled, ...
                        oaCol, yaCol, fs, horizontalBar, showXTickLbl_FastRaw);
                    title(ax, sprintf('%s - %s Data', fLegName, char(string(msNames(mF)))), ...
                        'FontSize', fs.title, 'FontWeight','bold');
                    if showCellLegend
                        emgAnalysis.aiUtils.addCellLegend(ax, oaCol, yaCol, fs);
                    end

                    % --- Col 2: Fast TOST ---
                    ax = nexttile(tl);
                    efaxes(end+1) = ax;
                    emgAnalysis.aiUtils.drawTOSTRow(ax, char(string(msNames(mF))), ...
                        tosts, fdr_table, sigMark, alpha, ...
                        tostTerms, fdrTerms, ...
                        esThresh, esThreshLbl, esLabel, sigColors, fs, ...
                        horizontalBar, showLegend, showXTickLbl_FastES);

                    if totalLegs > 1
                        % --- Col 3: Slow raw ---
                        ax = nexttile(tl);
                        rawaxes(end+1) = ax;
                        emgAnalysis.aiUtils.drawBoxRow(ax, dataTable, char(string(msNames(mS))), ...
                            cellGroups, cellVisits, cellLabels, cellCol, cellFilled, ...
                            oaCol, yaCol, fs, horizontalBar, showXTickLbl_SlowRaw);
                        title(ax, sprintf('%s - %s Data', sLegName, char(string(msNames(mS)))), ...
                            'FontSize', fs.title, 'FontWeight','bold');

                        % --- Col 4: Slow TOST ---
                        ax = nexttile(tl);
                        efaxes(end+1) = ax;
                        emgAnalysis.aiUtils.drawTOSTRow(ax, char(string(msNames(mS))), ...
                            tosts, fdr_table, sigMark, alpha, ...
                            tostTerms, fdrTerms, ...
                            esThresh, esThreshLbl, esLabel, sigColors, fs, ...
                            horizontalBar, false, showXTickLbl_SlowES);
                    end

                else
                    % ====================== VERTICAL LAYOUT ========================
                    % Layout: (2*totalLegs) rows x msPerLeg cols.
                    % For muscle column r:
                    %   Row 1 (Fast raw):  tile = r
                    %   Row 2 (Fast TOST): tile = msPerLeg + r
                    %   Row 3 (Slow raw):  tile = 2*msPerLeg + r
                    %   Row 4 (Slow TOST): tile = 3*msPerLeg + r

                    % --- Row 1: Fast raw ---
                    ax = nexttile(tl, r, [1 1]);
                    rawaxes(end+1) = ax;
                    emgAnalysis.aiUtils.drawBoxRow(ax, dataTable, char(string(msNames(mF))), ...
                        cellGroups, cellVisits, cellLabels, cellCol, cellFilled, ...
                        oaCol, yaCol, fs, horizontalBar, showXTickLbl_FastRaw);
                    title(ax, sprintf('%s - %s Data', fLegName, char(string(msNames(mF)))), ...
                        'FontSize', fs.title, 'FontWeight','bold');
                    if showCellLegend
                        emgAnalysis.aiUtils.addCellLegend(ax, oaCol, yaCol, fs);
                    end

                    % --- Row 2: Fast TOST ---
                    ax = nexttile(tl, msPerLeg + r, [1 1]);
                    efaxes(end+1) = ax;
                    emgAnalysis.aiUtils.drawTOSTRow(ax, char(string(msNames(mF))), ...
                        tosts, fdr_table, sigMark, alpha, ...
                        tostTerms, fdrTerms, ...
                        esThresh, esThreshLbl, esLabel, sigColors, fs, ...
                        horizontalBar, showLegend, showXTickLbl_FastES);

                    if totalLegs > 1
                        % --- Row 3: Slow raw ---
                        ax = nexttile(tl, 2*msPerLeg + r, [1 1]);
                        rawaxes(end+1) = ax;
                        emgAnalysis.aiUtils.drawBoxRow(ax, dataTable, char(string(msNames(mS))), ...
                            cellGroups, cellVisits, cellLabels, cellCol, cellFilled, ...
                            oaCol, yaCol, fs, horizontalBar, showXTickLbl_SlowRaw);
                        title(ax, sprintf('%s - %s Data', sLegName, char(string(msNames(mS)))), ...
                            'FontSize', fs.title, 'FontWeight','bold');

                        % --- Row 4: Slow TOST ---
                        ax = nexttile(tl, 3*msPerLeg + r, [1 1]);
                        efaxes(end+1) = ax;
                        emgAnalysis.aiUtils.drawTOSTRow(ax, char(string(msNames(mS))), ...
                            tosts, fdr_table, sigMark, alpha, ...
                            tostTerms, fdrTerms, ...
                            esThresh, esThreshLbl, esLabel, sigColors, fs, ...
                            horizontalBar, false, showXTickLbl_SlowES);
                    end
                end
            end

            % ---------------------------------------------------------------------
            % Super-title
            % ---------------------------------------------------------------------
            switch sigMark
                case 'color'
                    markDesc = ['colored dot+line = FDR-sig term:condition' ...
                                ' (p_{fdr} < ' num2str(alpha) ')'];
                case 'fill'
                    markDesc = ['filled dot = FDR-sig term:condition' ...
                                ' (p_{fdr} < ' num2str(alpha) ')'];
            end
            efString = sprintf(['Dots = TOST observed %s; lines extend to 90%%' ...
                ' upper bound.   |   %s\n' ...
                'TOST term colors: red = interaction, green = group, purple = visit'], ...
                char(esLabel), markDesc);

            if numel(grpLabels) > 1
                title(tl, sprintf([ ...
                    figTitlePrefix ' ' dataName ' raw data and TOST equivalence effect sizes (%s)\n' ...
                    'Sign: Inter (+) = %s\\Delta>%s\\Delta, Group (+) = %s>%s, Visit (+) = Post>Pre   |   ' ...
                    'Lines connect Pre to Post means within a group\n' ...
                    '%s'], ...
                    char(esLabel), grpLabels{2}, grpLabels{1}, grpLabels{2}, grpLabels{1}, efString), ...
                    'FontSize', fs.sgtitle, 'FontWeight','bold');
            else
                title(tl, sprintf([ ...
                    figTitlePrefix ' ' dataName ' raw data and TOST equivalence effect sizes (%s)\n' ...
                    '%s'], ...
                    char(esLabel), efString), ...
                    'FontSize', fs.sgtitle, 'FontWeight','bold');
            end

            % Link axes if requested (all raw together, all TOST together)
            if linkYs
                if ~isempty(rawaxes)
                    linkaxes(rawaxes);
                end
                if ~isempty(efaxes)
                    linkaxes(efaxes);
                end
            end
        end

        % =========================================================================
        % Helper: TOST effect-size subplot.
        %   Mirrors drawESRow's reference-line + axis-cosmetics behaviour, but
        %   the data drawn at each of the 3 positions comes from the per-muscle
        %   slice of `tosts` (eta2P_obs, eta2P_upper_90) and the significance
        %   decoration comes from the per-muscle slice of `fdr_table` (p_fdr_bh
        %   for the matching *:condition term).
        %
        % Inputs follow the same convention as drawESRow (see plotMusclePerLegTost
        % header for term-name mapping details).
        % =========================================================================
        function drawTOSTRow(ax, muscleName, tosts, fdr_table, sigMark, alpha, ...
                             tostTerms, fdrTerms, ...
                             esThresh, esThreshLbl, esLabel, sigColors, fs, ...
                             horizontalBar, showLegend, showXTickLabels)

            if nargin < 14 || isempty(horizontalBar),   horizontalBar   = true;  end
            if nargin < 15 || isempty(showLegend),      showLegend      = false; end
            if nargin < 16 || isempty(showXTickLabels), showXTickLabels = true;  end

            hold(ax,'on');

            % --- Per-muscle slice of the TOST table ---
            tostThis = [];
            if istable(tosts) && ~isempty(tosts) && ...
                    ismember('muscle', tosts.Properties.VariableNames)
                mask = string(tosts.muscle) == string(muscleName);
                if any(mask)
                    tostThis = tosts(mask, :);
                end
            end

            % --- Per-muscle slice of the FDR table ---
            fdrThis = [];
            if istable(fdr_table) && ~isempty(fdr_table) && ...
                    ismember('muscle', fdr_table.Properties.VariableNames)
                mask = string(fdr_table.muscle) == string(muscleName);
                if any(mask)
                    fdrThis = fdr_table(mask, :);
                end
            end

            % Track tost.equivalent per term so we can annotate the axis edge
            % AFTER cosmetics are set (XLim/YLim must be stable).
            equivalentAll = false(1, 3);

            % --- Plot each of the 3 term positions ---
            for pp = 1:3
                esMu    = NaN;
                esUpper = NaN;

                if ~isempty(tostThis) && ismember('Term', tostThis.Properties.VariableNames)
                    ti = find(string(tostThis.Term) == string(tostTerms{pp}), 1, 'first');
                    if ~isempty(ti)
                        if ismember('eta2P_obs', tostThis.Properties.VariableNames)
                            esMu = tostThis.eta2P_obs(ti);
                        end
                        if ismember('eta2P_upper_90', tostThis.Properties.VariableNames)
                            esUpper = tostThis.eta2P_upper_90(ti);
                        end
                        if ismember('equivalent', tostThis.Properties.VariableNames)
                            eqVal = tostThis.equivalent(ti);
                            if iscell(eqVal), eqVal = eqVal{1}; end
                            if islogical(eqVal)
                                equivalentAll(pp) = eqVal;
                            elseif isnumeric(eqVal)
                                % NaN -> false (NaN == 1 is false); 0/1 handled directly
                                equivalentAll(pp) = (eqVal == 1);
                            else
                                % string / char / categorical (e.g. R's "TRUE")
                                s = upper(string(eqVal));
                                equivalentAll(pp) = (s == "TRUE") || (s == "T") || (s == "1");
                            end
                        end
                    end
                end

                % Significance check on the matching *:condition FDR row
                isSig = false;
                if ~isempty(fdrThis) && ismember('term', fdrThis.Properties.VariableNames) ...
                        && ismember('p_fdr_bh', fdrThis.Properties.VariableNames)
                    fi = find(string(fdrThis.term) == string(fdrTerms{pp}), 1, 'first');
                    if ~isempty(fi)
                        pv = fdrThis.p_fdr_bh(fi);
                        if ~isnan(pv) && pv < alpha
                            isSig = true;
                        end
                    end
                end

                emgAnalysis.aiUtils.drawTOSTPoint(ax, pp, esMu, esUpper, ...
                    isSig, sigMark, sigColors(pp,:), horizontalBar);
            end

            % --- Reference lines: zero + esThresh(1..3) (identical to drawESRow) ---
            refHandles = gobjects(1,3);
            if horizontalBar
                xline(ax, 0, 'k-', 'LineWidth', 0.6);
                if numel(esThresh) >= 1
                    refHandles(1) = xline(ax,  esThresh(1), 'k-.', 'LineWidth', 0.9);
                                    xline(ax, -esThresh(1), 'k-.', 'LineWidth', 0.9);
                end
                if numel(esThresh) >= 2
                    refHandles(2) = xline(ax,  esThresh(2), 'k:',  'LineWidth', 0.9);
                                    xline(ax, -esThresh(2), 'k:',  'LineWidth', 0.9);
                end
                if numel(esThresh) >= 3
                    refHandles(3) = xline(ax,  esThresh(3), 'k--', 'LineWidth', 0.9);
                                    xline(ax, -esThresh(3), 'k--', 'LineWidth', 0.9);
                end
            else
                yline(ax, 0, 'k-', 'LineWidth', 0.6);
                if numel(esThresh) >= 1
                    refHandles(1) = yline(ax,  esThresh(1), 'k-.', 'LineWidth', 0.9);
                                    yline(ax, -esThresh(1), 'k-.', 'LineWidth', 0.9);
                end
                if numel(esThresh) >= 2
                    refHandles(2) = yline(ax,  esThresh(2), 'k:',  'LineWidth', 0.9);
                                    yline(ax, -esThresh(2), 'k:',  'LineWidth', 0.9);
                end
                if numel(esThresh) >= 3
                    refHandles(3) = yline(ax,  esThresh(3), 'k--', 'LineWidth', 0.9);
                                    yline(ax, -esThresh(3), 'k--', 'LineWidth', 0.9);
                end
            end

            % --- Axis cosmetics (identical to drawESRow) ---
            if horizontalBar
                yticks(ax, 1:3);
                yticklabels(ax, {'Inter','Group','Visit'});
                ylim(ax, [0.5 3.5]);
                ax.YDir = 'reverse';
                xlabel(ax, char(esLabel), 'FontSize', fs.axlbl);
            else
                xticks(ax, 1:3);
                if showXTickLabels
                    xticklabels(ax, {'Inter','Group','Visit'});
                else
                    xticklabels(ax, {'','',''});
                end
                xlim(ax, [0.5 3.5]);
                ax.YDir = 'normal';
                ylabel(ax, char(esLabel), 'FontSize', fs.axlbl);
            end
            ax.FontSize = fs.tick;
            box(ax,'on');

            % --- "tost" equivalence labels (red) -------------------------------
            % Placed AFTER axis cosmetics so XLim/YLim are stable.
            % Horizontal layout: text at right edge of x-axis, y = term row 1/2/3.
            % Vertical   layout: text at top   edge of y-axis, x = term col 1/2/3.
            tostArgs = {'FontSize', fs.tick, 'FontWeight','bold', ...
                        'FontAngle','italic', 'Color',[0.85 0.10 0.10], ...
                        'Clipping','off'};
            if horizontalBar
                axEdge = ax.XLim(2);
                for pp = 1:3
                    if equivalentAll(pp)
                        text(ax, axEdge, pp, '  tost', tostArgs{:}, ...
                            'HorizontalAlignment','left', ...
                            'VerticalAlignment','middle');
                    end
                end
            else
                axEdge = ax.YLim(2);
                for pp = 1:3
                    if equivalentAll(pp)
                        text(ax, pp, axEdge, 'tost', tostArgs{:}, ...
                            'HorizontalAlignment','center', ...
                            'VerticalAlignment','bottom');
                    end
                end
            end

            % --- Threshold legend (only on the designated subplot) ---
            if showLegend
                valid = isgraphics(refHandles);
                if any(valid)
                    idx          = find(valid);
                    validHandles = refHandles(idx);
                    lgd = legend(ax, validHandles, esThreshLbl, ...
                        'Location','best', 'Interpreter','tex', ...
                        'FontSize', fs.legend, 'Box','on');
                    title(lgd, char(esLabel), 'FontSize', fs.legend);
                end
            end

            hold(ax,'off');
        end

        % =========================================================================
        % Helper: one TOST effect-size point + connecting line to upper bound.
        %   p              term position (1=Inter, 2=Group, 3=Visit)
        %   esMu           eta2P_obs value (NaN -> nothing drawn)
        %   esUpper        eta2P_upper_90 value (NaN -> only the dot is drawn)
        %   isSig          logical, FDR-significant for matching *:condition term
        %   sigMark        'color' or 'fill' (see plotMusclePerLegTost header)
        %   color          1x3 RGB for this term (interaction/group/visit)
        %   horizontalBar  axis orientation (true -> p is y, esMu is x)
        %
        % Visual encoding:
        %   Not significant (any mode): gray line + gray-edge open dot (white face)
        %   Significant + sigMark='color': term-color line + term-color edge + term-color face
        %   Significant + sigMark='fill' : gray line + term-color edge + term-color face
        % =========================================================================
        function drawTOSTPoint(ax, p, esMu, esUpper, isSig, sigMark, color, horizontalBar)
            if nargin < 8 || isempty(horizontalBar), horizontalBar = true; end
            if nargin < 6 || isempty(sigMark),       sigMark       = 'color'; end
            if nargin < 5 || isempty(isSig),         isSig         = false; end
            if isnan(esMu), return; end

            % --- Default look: gray line + open gray dot ---
            ciColor    = [0.55 0.55 0.55];
            ciWidth    = 1.0;
            edgeColor  = [0.4  0.4  0.4 ];
            markerFace = [1 1 1];

            % --- Significance overrides ---
            if isSig
                switch sigMark
                    case 'color'
                        ciColor    = color;
                        ciWidth    = 1.6;
                        edgeColor  = color * 0.5;
                        markerFace = color;
                    case 'fill'
                        % Line stays gray; only the dot picks up term color.
                        edgeColor  = color * 0.5;
                        markerFace = color;
                end
            end

            % If no upper bound was supplied, draw just the dot.
            if isnan(esUpper)
                esUpper = esMu;
            end

            if horizontalBar
                % Line is horizontal at row p, from esMu to esUpper.
                line(ax, [esMu, esUpper], [p p], ...
                    'Color', ciColor, 'LineWidth', ciWidth);
                plot(ax, esMu, p, 'o', ...
                    'MarkerSize', 7, ...
                    'MarkerFaceColor', markerFace, ...
                    'MarkerEdgeColor', edgeColor, 'LineWidth', 1.0);
            else
                % Line is vertical at column p, from esMu to esUpper.
                line(ax, [p p], [esMu, esUpper], ...
                    'Color', ciColor, 'LineWidth', ciWidth);
                plot(ax, p, esMu, 'o', ...
                    'MarkerSize', 7, ...
                    'MarkerFaceColor', markerFace, ...
                    'MarkerEdgeColor', edgeColor, 'LineWidth', 1.0);
            end
        end

        function [fig, groupStats] = plotMusclePerLegSummaryPooled(dataName, msPerLeg, dataTable, ...
            mainDataFdr, followupFdr, ...
            effect_size_mean_grp, effect_size_mean_visit, effect_size_mean_interaction, ...
            effect_size_ci_grp, effect_size_ci_visit, effect_size_ci_interaction, ...
            msNames, esThresh, esThreshLbl, esLabel, grpLabels, ...
            horizontalBar, figTitlePrefix, subjectCol, tost)
            %PLOTMUSCLEPERLEGSUMMARYPOOLED  Pooled-across-muscles raw box +
            %ES for the model run with all muscle
            %
            %   Triggered when plotMusclePerLegSummary is called with
            %   msPerLeg = 'both_msRandEffect'. Expects a LONG-format dataTable with
            %   columns 'group', 'visit', 'muscles' and a numeric value column whose
            %   name is auto-detected (prefers <dataName>, falls back to 'value').
            %
            %   msPerLeg here is numeric (count of muscles per leg, i.e. numel(msNames)/2
            %   as passed by the dispatching caller). msNames is ordered fast-first,
            %   slow-second: msNames(1:msPerLeg) = fast side, msNames(msPerLeg+1:end) = slow.
            %
            %   Convention update (mirrors plotMusclePerLegSummary):
            %   - mainDataFdr is a struct with fields fdr_interaction, fdr_grp, fdr_vis
            %     (each having a .sig field). In the pooled model these are scalar
            %     (one ES test per term, not per muscle).
            %   - followupFdr is a struct with optional fields:
            %       .vsBase                -> follow-up vs baseline       (controls ES dot/CI COLOR)
            %       .vsSpeedSpecificBase   -> follow-up vs speed-specific (controls ES dot FILL)
            %     Either may be missing/empty; the corresponding sig is then treated
            %     as all-false (no color / no fill).
            %
            %   Group comparison within visit (mirrors plotMusclePerLegSummary):
            %   - The two groups are compared WITHIN each visit on the pooled raw
            %     data using an unpaired Mann-Whitney U test (ranksum), and the
            %     p-values are FDR-corrected (Benjamini-Hochberg) across the visit
            %     tests (typically 2). A significance bracket is drawn on the
            %     pooled raw panel over the two compared cells: RED if
            %     p_corrected < alpha; BLACK if p_corrected >= alpha but
            %     p_uncorrected < alpha; no line otherwise. Stats are returned in
            %     the second output groupStats.
            %   - CAVEAT: here the values pooled into each group x visit cell come
            %     from MULTIPLE muscles per subject, so the observations entering
            %     the ranksum are NOT independent (pseudo-replication). The pooled
            %     p-value is therefore anti-conservative and is a descriptive
            %     companion only; the muscle-random-effect mixed model (driving the
            %     ES panel) is the inferential test that accounts for this.
        
            % ---------------------------------------------------------------------
            % Defaults & validation
            % ---------------------------------------------------------------------
            if nargin < 17 || isempty(horizontalBar)
                horizontalBar = true;
            end
            if nargin < 19 || isempty(subjectCol)
                subjectCol = '';   % '' = no per-subject Pre->Post lines (original behaviour)
            end
            if nargin < 20 || isempty(tost)
                tost = []; % default: no TOST equivalence results provided
            end
        
            nMuscles = 2 * msPerLeg;
        
            assert(istable(dataTable), 'dataTable must be a MATLAB table.');
            assert(all(ismember({'group','visit','muscles'}, dataTable.Properties.VariableNames)), ...
                'dataTable must contain "group", "visit", and "muscles" columns (long format).');
            assert(numel(msNames) == nMuscles, ...
                'msNames must have 2*msPerLeg = %d elements (fast first, then slow).', nMuscles);
        
            % --- Auto-detect the value column ---
            vn = dataTable.Properties.VariableNames;
            if ismember(dataName, vn)
                valueCol = dataName;
            elseif ismember('value', vn)
                valueCol = 'value';
            else
                candidates = setdiff(vn, {'group','visit','muscles'});
                if numel(candidates) == 1
                    valueCol = candidates{1};
                else
                    error(['Could not identify the value column in dataTable. ', ...
                           'Provide a column named "%s" or "value", or ensure ', ...
                           'only one non-grouping column exists.'], dataName);
                end
            end
        
            % ---------------------------------------------------------------------
            % Shared style (mirror plotMusclePerLegSummary exactly)
            % ---------------------------------------------------------------------
            cellGroups = {'OA',  'OA',   'YA',  'YA' };
            cellVisits = {'Pre', 'Post', 'Pre', 'Post'};
            cellLabels = {'OA Pre','OA Post','YA Pre','YA Post'};
            %OA = orange, YA = blue
            yaCol = [0      0.4470 0.7410];
            oaCol = [0.8500 0.3250 0.0980];
        
            cellCol    = [oaCol; oaCol; yaCol; yaCol];
            cellFilled = [true;  false; true;  false ];
        
            sigColors = [0.85 0.15 0.15;   % interaction -> red
                         0.20 0.60 0.35;   % group       -> green
                         0.55 0.20 0.65];  % visit       -> purple
        
            fs.tick     = 9;
            fs.axlbl    = 10;
            fs.title    = 11;
            fs.thresh   = 8;
            fs.siginter = 10;
            fs.sgtitle  = 14;
            fs.legend   = 8;
        
            interactionSig = mainDataFdr.fdr_interaction.sig_correctedPassedGate(:).'== true;
            grpSigAll      = mainDataFdr.fdr_grp.sig_correctedPassedGate(:).'== true;
            visSigAll      = mainDataFdr.fdr_vis.sig_correctedPassedGate(:).'== true;

            % --- Detect which followup tests were provided (mirror standard function) ---
            % In the pooled model there is one ES per term, so the sig vectors are
            % length 1. Default to all-false when a followup struct is missing/empty.
            nES = numel(interactionSig);   % == 1 for the pooled model

            hasVsBase = isstruct(followupFdr) ...
                && isfield(followupFdr,'vsBase') ...
                && ~isempty(followupFdr.vsBase);
            hasVsSSB  = isstruct(followupFdr) ...
                && isfield(followupFdr,'vsSpeedSpecificBase') ...
                && ~isempty(followupFdr.vsSpeedSpecificBase);

            % vsBase sig arrays (control COLOR of dot + CI line)
            if hasVsBase
                vsBase_intSig = followupFdr.vsBase.fdr_interaction.sig_correctedPassedGate(:).' == true;
                vsBase_grpSig = followupFdr.vsBase.fdr_grp.sig_correctedPassedGate(:).' == true;
                vsBase_visSig = followupFdr.vsBase.fdr_vis.sig_correctedPassedGate(:).' == true;
            else
                vsBase_intSig = false(1, nES);
                vsBase_grpSig = false(1, nES);
                vsBase_visSig = false(1, nES);
            end

            % vsSpeedSpecificBase sig arrays (control FILL of dot)
            if hasVsSSB
                vsSSB_intSig = followupFdr.vsSpeedSpecificBase.fdr_interaction.sig_correctedPassedGate(:).' == true;
                vsSSB_grpSig = followupFdr.vsSpeedSpecificBase.fdr_grp.sig_correctedPassedGate(:).' == true;
                vsSSB_visSig = followupFdr.vsSpeedSpecificBase.fdr_vis.sig_correctedPassedGate(:).' == true;
            else
                vsSSB_intSig = false(1, nES);
                vsSSB_grpSig = false(1, nES);
                vsSSB_visSig = false(1, nES);
            end

            % --- TOST equivalence sig arrays (optional) ---
            % In the pooled model these are length-nES (==1) vectors.
            hasTost = isstruct(tost) ...
                && all(isfield(tost, {'interaction','grp','vis'}));
            if hasTost
                tostIntSig = tost.interaction.sigAndPassedGate(:).' == true;
                tostGrpSig = tost.grp.sigAndPassedGate(:).'        == true;
                tostVisSig = tost.vis.sigAndPassedGate(:).'        == true;
                assert(numel(tostIntSig) == nES && ...
                       numel(tostGrpSig) == nES && ...
                       numel(tostVisSig) == nES, ...
                    'tost.{interaction,grp,vis}.sigAndPassedGate must each be 1x%d in pooled mode.', nES);
            else
                tostIntSig = false(1, nES);
                tostGrpSig = false(1, nES);
                tostVisSig = false(1, nES);
            end
        
            % ---------------------------------------------------------------------
            % Figure + tiled layout
            %
            %   Horizontal mode: msPerLeg rows x 6 cols
            %       - Raw box (pooled):  rows 1:msPerLeg, cols 1:4   (span [msPerLeg 4])
            %       - Fast ES (per r):   row r,          col  5
            %       - Slow ES (per r):   row r,          col  6
            %
            %   Vertical mode:   6 rows x msPerLeg cols
            %       - Raw box (pooled):  rows 1:4,       cols 1:msPerLeg (span [4 msPerLeg])
            %       - Fast ES (per r):   row  5,         col  r
            %       - Slow ES (per r):   row  6,         col  r
            % ---------------------------------------------------------------------
            fig = figure('Name', [figTitlePrefix ' ' dataName ' Pooled-muscle summary'], 'Color','w');
            fig.Units = 'normalized';
            fig.OuterPosition = [0 0 1 1];
        
            if horizontalBar
                tl = tiledlayout(fig, msPerLeg, 6, ...
                    'TileSpacing','compact', 'Padding','compact');
            else
                tl = tiledlayout(fig, 6, msPerLeg, ...
                    'TileSpacing','compact', 'Padding','compact');
            end
        
            % --- Pooled raw-data subplot (one big tile) --------------------------
            if horizontalBar
                axRaw = nexttile(tl, 1, [msPerLeg 4]);
            else
                axRaw = nexttile(tl, 1, [4 msPerLeg]);
            end
        
            % In vertical mode the bottom of the raw block is row 4, which is NOT
            % the bottom row of the figure (ES rows 5-6 are below). So x-tick labels
            % on the raw block can be hidden in vertical mode to avoid clutter
            % only if you want pure stacked alignment - but since the ES tiles
            % sit on their own categorical axis, we keep raw-block tick labels ON.
            showCatLabels_Raw = true;

            % ---------------------------------------------------------------------
            % Group comparison within each visit (unpaired non-parametric test),
            % computed on the POOLED-across-muscles raw data (mirrors
            % plotMusclePerLegSummary). Reuses groupCompareWithinVisit with a
            % single "column" = the value column: since that helper masks only on
            % group & visit, all muscles are pooled per cell automatically.
            % NOTE: observations pooled per cell span multiple muscles per
            % subject and are therefore not independent (see header caveat).
            alpha = utils.autoStudyConst.alpha_val;
            groupStats = emgAnalysis.aiUtils.groupCompareWithinVisit( ...
                dataTable, {valueCol}, cellGroups, cellVisits, alpha);
            groupStats.muscle   = "pooled_all_muscles";   % relabel (data is pooled)
            groupStats.testName = ['Mann-Whitney U (ranksum, unpaired, two-sided) ' ...
                '- pooled across muscles; observations not independent'];

            % Build the significance brackets for the single pooled raw panel.
            % One bracket per visit whose comparison is significant.
            %.= for sig, - for sig after correction
            visitList = groupStats.visit;                 % 1 x nVisits (string)
            nVisits   = numel(visitList);
            sigBrackets = struct('pos', {}, 'color', {},'LineStyle',{});
            blackCol = [0 0 0]; %for now always do black color.
            for v = 1:nVisits
                pairPos = find(string(cellVisits) == visitList(v));
                if numel(pairPos) ~= 2
                    continue;                             % need exactly 2 cells to bracket
                end
                pc = groupStats.p_corr(1, v);
                pu = groupStats.p_uncorr(1, v);
                if isnan(pu)
                    continue;
                end
                if pc < alpha
                    sigBrackets(end+1) = struct('pos', pairPos(:).', 'color', blackCol,'LineStyle','-');   %#ok<AGROW>
                elseif pu < alpha
                    sigBrackets(end+1) = struct('pos', pairPos(:).', 'color', blackCol,'LineStyle','-.'); %#ok<AGROW>
                end
            end

            emgAnalysis.aiUtils.drawPooledBoxRow(axRaw, dataTable, valueCol, ...
                msNames, msPerLeg, ...
                cellGroups, cellVisits, cellLabels, cellCol, cellFilled, ...
                oaCol, yaCol, fs, horizontalBar, showCatLabels_Raw, subjectCol, ...
                sigBrackets);
        
            title(axRaw, sprintf('Pooled across all muscles - %s', dataName), ...
                'FontSize', fs.title, 'FontWeight','bold');
        
            emgAnalysis.aiUtils.addCellLegend(axRaw, oaCol, yaCol, fs);
        
            % --- Single pooled ES subplot ---------------------------------------
            % In this pooled-across-muscles mode the ANOVA yields one set of
            % effect sizes (interaction, group, visit) total - not per muscle -
            % so we draw a single ES tile spanning what would otherwise have
            % been the per-muscle Fast/Slow ES columns (horizontal mode) or
            % rows (vertical mode). Pass m=1 to pull the scalar values out of
            % the size-1 effect_size_mean_*/effect_size_ci_* inputs.
            if horizontalBar
                % Right two columns (5 and 6), all msPerLeg rows
                axES = nexttile(tl, 5, [msPerLeg 2]);
            else
                % Bottom two rows (5 and 6), all msPerLeg columns
                axES = nexttile(tl, 4*msPerLeg + 1, [2 msPerLeg]);
            end
            
            emgAnalysis.aiUtils.drawESRow(axES, 1, ...
                interactionSig, grpSigAll, visSigAll, ...
                effect_size_mean_interaction, effect_size_mean_grp, effect_size_mean_visit, ...
                effect_size_ci_interaction,   effect_size_ci_grp,   effect_size_ci_visit, ...
                esThresh, esThreshLbl, esLabel, sigColors, fs, ...
                horizontalBar, true, true, ...   % showLegend=true (it's the only ES tile), showXTickLabels=true
                vsBase_intSig, vsBase_grpSig, vsBase_visSig, ...
                vsSSB_intSig,  vsSSB_grpSig,  vsSSB_visSig, ...
                tostIntSig,    tostGrpSig,    tostVisSig);
            
            title(axES, 'Effect sizes (pooled across muscles)', ...
                'FontSize', fs.title, 'FontWeight','bold');
                    
            % ---------------------------------------------------------------------
            % Super-title (same content & format as the standard function, with
            % an extra line describing the pooled raw plot's marker convention)
            % ---------------------------------------------------------------------
            if ~hasVsBase
                extraNotes = 'specificity vs baseline not performed';
            else
                extraNotes = '+ = significant vs baseline';
            end
            if ~hasVsSSB
                extraNotes = [extraNotes, '   |   specificity vs speed-specific baseline not performed'];
            else
                extraNotes = [extraNotes, '   |   < = significant vs speed-specific baseline'];
            end
            % --- TOST equivalence note ---
            if hasTost
                anyTostSig = any(tostIntSig) || any(tostGrpSig) || any(tostVisSig);
                if anyTostSig
                    tostNote = 'red "tost" label = significant equivalence (TOST)';
                else
                    tostNote = 'TOST was performed but n.s. for all terms';
                end
                extraNotes = [extraNotes, '   |   ', tostNote];
            end
            efString = sprintf(['Effect-size colors: red: >=large ES, purple: [med, larg) ES | filled = sig after FDR\n   ' ...
                '  < = sig vs speed-specific baseline   |   + = sig vs baseline\n%s \n' ...
                '\n ranksum test within visit: sig = dot dashed line, sig after FDR = solid line.\n'], extraNotes);

            pooledRawNote = ['Raw plot: one pooled box per group x visit cell; ' ...
                'scatter dots offset by muscle (filled = fast leg, open = slow leg)   |   ' ...
                'Lines connect Pre to Post means within a group'];

            if length(grpLabels) > 1
                title(tl, sprintf([ ...
                    figTitlePrefix ' ' dataName ' raw data (pooled across muscles) and 2-way ANOVA effect sizes (%s)\n' ...
                    '%s\n' ...
                    'Sign: Inter (+) = %s\\Delta>%s\\Delta, Group (+) = %s>%s, Visit (+) = Post>Pre\n' ...
                    '%s'], ...
                    char(esLabel), pooledRawNote, ...
                    grpLabels{2}, grpLabels{1}, grpLabels{2}, grpLabels{1}, efString), ...
                    'FontSize', fs.sgtitle, 'FontWeight','bold');
            else
                title(tl, sprintf([ ...
                    figTitlePrefix ' ' dataName ' raw data (pooled across muscles) and 2-way ANOVA effect sizes (%s)\n' ...
                    '%s\n' ...
                    '%s'], ...
                    char(esLabel), pooledRawNote, efString), ...
                    'FontSize', fs.sgtitle, 'FontWeight','bold');
            end
        end
            
        % =========================================================================
        % (3) NEW STATIC HELPER: drawPooledBoxRow
        %
        %   Same role as drawBoxRow, but the BOX summarises data POOLED across all
        %   muscles in msNames within each group x visit cell, while the SCATTER
        %   draws each muscle at its own offset within the cell (fast = filled
        %   dots, slow = open dots).
        %
        %   Connectors (Pre->Post within group) use the pooled cell means so
        %   trajectories remain interpretable.
        % =========================================================================
        function drawPooledBoxRow(ax, T, valueCol, msNames, msPerLeg, ...
                                  cellGroups, cellVisits, cellLabels, ...
                                  cellCol, cellFilled, oaCol, yaCol, fs, ...
                                  horizontalBar, showCatLabels, subjectCol, sigBrackets)
        
            if nargin < 14 || isempty(horizontalBar), horizontalBar = true; end
            if nargin < 15 || isempty(showCatLabels), showCatLabels = true; end
            if nargin < 16 || isempty(subjectCol),    subjectCol    = ''; end
            % sigBrackets (OPTIONAL): struct array of significance brackets to draw
            % over compared cells; each element has .pos [1x2] categorical
            % positions and .color [1x3] RGB. DEFAULT empty = no brackets.
            if nargin < 17 || isempty(sigBrackets)
                sigBrackets = struct('pos', {}, 'color', {},'LineStyle',{});
            end
        
            % Sanity: value column present
            if ~ismember(valueCol, T.Properties.VariableNames)
                text(ax, 0.5, 0.5, sprintf('"%s" not in table', valueCol), ...
                    'Units','normalized','HorizontalAlignment','center', ...
                    'FontSize', fs.axlbl, 'Color',[0.6 0.2 0.2]);
                axis(ax,'off');
                return;
            end

            % Subject-pairing requires a non-empty column name that exists in T.
            % In the pooled view pairing is per (subject, muscle): each subject's
            % Pre and Post dots for the SAME muscle get a faint connector. Since
            % the muscle offset is deterministic and innerJitterAmp = 0, the line
            % endpoints land exactly on the dots.
            pairSubjects = ~isempty(subjectCol) ...
                && ismember(subjectCol, T.Properties.VariableNames);
        
            hold(ax,'on');
            nCells    = numel(cellLabels);
            posVec    = 1:nCells;
            cellMeans = nan(1, nCells);
            boxH      = 0.55;
        
            nMuscles = numel(msNames);
        
            % --- Muscle-offset layout within each cell --------------------------
            % Centered offsets, step 0.1 (matches user spec "muscle 1 ~ 0.1,
            % muscle 2 ~ 0.2, ...", but centered so dots stay within the box).
            %   nMuscles = 2 -> offsets = [-0.05  +0.05]
            %   nMuscles = 4 -> offsets = [-0.15 -0.05 +0.05 +0.15]
            %   nMuscles = 6 -> offsets = [-0.25 -0.15 -0.05 +0.05 +0.15 +0.25]
            muscleStep    = 0.025;
            muscleOffsets = ((1:nMuscles) - (nMuscles + 1)/2) * muscleStep;
        
            % Small within-muscle jitter so subjects don't sit exactly on top of
            % each other (kept tight: half the inter-muscle step).
            innerJitterAmp = 0; %do not jitter, otherwise can't tell them apart %muscleStep * 0.45;
        
            grpStr = string(T.group);
            visStr = string(T.visit);
            musStr = string(T.muscles);
            if pairSubjects
                subStr       = string(T.(subjectCol));
                cellMuscData = cell(nCells, nMuscles);   % stash for pair-line drawing
            end
        
            % --- Draw pooled boxes + per-muscle scatter -------------------------
            for k = 1:nCells
                cellMask = (grpStr == string(cellGroups{k})) & ...
                           (visStr == string(cellVisits{k}));
        
                dAll = T.(valueCol)(cellMask);
                dAll = dAll(~isnan(dAll));
                if isempty(dAll), continue; end
        
                cellMeans(k) = mean(dAll);
        
                % Pooled box (uses existing horizontal/vertical helpers)
                if horizontalBar
                    emgAnalysis.aiUtils.drawHBox(ax, dAll, posVec(k), cellCol(k,:), boxH, cellFilled(k));
                else
                    emgAnalysis.aiUtils.drawVBox(ax, dAll, posVec(k), cellCol(k,:), boxH, cellFilled(k));
                end
        
                % Per-muscle scatter
                for mi = 1:nMuscles
                    mName = char(string(msNames(mi)));
                    muscleMask = cellMask & (musStr == string(mName)) & ~isnan(T.(valueCol));
                    d = T.(valueCol)(muscleMask);
                    if isempty(d), continue; end
        
                    offset = muscleOffsets(mi);
        
                    n = numel(d);
                    if n == 1
                        jitter = 0;
                    else
                        jitter = linspace(-1, 1, n)';
                        jitter = jitter(randperm(n)) * innerJitterAmp;
                    end
        
                    isFast = (mi <= msPerLeg);
                    if isFast
                        faceCol = cellCol(k,:);                 % filled in group color
                    else
                        faceCol = [1 1 1];                      % open marker (white face)
                    end
                    edgeCol = cellCol(k,:) * 0.5;
        
                    if horizontalBar
                        % Categorical axis = y; cell base at posVec(k), offset along y
                        plot(ax, d, posVec(k) + offset + jitter, 'o', ...
                            'MarkerSize', 3.6, ...
                            'MarkerFaceColor', faceCol, ...
                            'MarkerEdgeColor', edgeCol, 'LineWidth', 0.3, ...
                            'HandleVisibility', 'off');
                    else
                        % Categorical axis = x; cell base at posVec(k), offset along x
                        plot(ax, posVec(k) + offset + jitter, d, 'o', ...
                            'MarkerSize', 3.6, ...
                            'MarkerFaceColor', faceCol, ...
                            'MarkerEdgeColor', edgeCol, 'LineWidth', 0.3, ...
                            'HandleVisibility', 'off');
                    end

                    if pairSubjects
                        cellMuscData{k, mi} = struct( ...
                            'subj',   subStr(muscleMask), ...
                            'val',    d(:), ...
                            'offset', offset);
                    end
                end
            end

            % --- Per-subject Pre->Post connectors per muscle (faint) ------------
            % One line per (subject, muscle) that has data in BOTH Pre and Post
            % of the same group. The categorical-axis offset is the muscle
            % offset (no within-muscle jitter), so line endpoints land on dots.
            connectorPairs = {1:2, 3:4};
            connectorCols  = {oaCol, yaCol};
            if pairSubjects
                for cp = 1:numel(connectorPairs)
                    idx   = connectorPairs{cp};
                    preK  = idx(1);
                    postK = idx(2);
                    col   = connectorCols{cp};
                    for mi = 1:nMuscles
                        preMD  = cellMuscData{preK,  mi};
                        postMD = cellMuscData{postK, mi};
                        if isempty(preMD) || isempty(postMD), continue; end
                        [commonSubj, ia, ib] = intersect(preMD.subj, postMD.subj, 'stable');
                        if isempty(commonSubj), continue; end
                        for jj = 1:numel(commonSubj)
                            v1 = preMD.val(ia(jj));   o1 = posVec(preK)  + preMD.offset;
                            v2 = postMD.val(ib(jj));  o2 = posVec(postK) + postMD.offset;
                            if horizontalBar
                                plot(ax, [v1 v2], [o1 o2], '-', ...
                                    'Color', [col 0.30], 'LineWidth', 0.5, ...
                                    'HandleVisibility', 'off');
                            else
                                plot(ax, [o1 o2], [v1 v2], '-', ...
                                    'Color', [col 0.30], 'LineWidth', 0.5, ...
                                    'HandleVisibility', 'off');
                            end
                        end
                    end
                end
            end
        
            % --- Connect within-group pooled means (OA Pre->Post, YA Pre->Post) -
            for cp = 1:numel(connectorPairs)
                idx = connectorPairs{cp};
                col = connectorCols{cp};
                if ~all(~isnan(cellMeans(idx))), continue; end
                if horizontalBar
                    plot(ax, cellMeans(idx), posVec(idx), '-', ...
                        'Color', col, 'LineWidth', 1.8, 'HandleVisibility', 'off');
                    plot(ax, cellMeans(idx), posVec(idx), 'd', ...
                        'MarkerSize', 5, 'MarkerFaceColor', col, ...
                        'MarkerEdgeColor', col * 0.5, 'LineWidth', 0.4, ...
                        'HandleVisibility', 'off');
                else
                    plot(ax, posVec(idx), cellMeans(idx), '-', ...
                        'Color', col, 'LineWidth', 1.8, 'HandleVisibility', 'off');
                    plot(ax, posVec(idx), cellMeans(idx), 'd', ...
                        'MarkerSize', 5, 'MarkerFaceColor', col, ...
                        'MarkerEdgeColor', col * 0.5, 'LineWidth', 0.4, ...
                        'HandleVisibility', 'off');
                end
            end
        
            % --- Axis cosmetics --------------------------------------------------
            if horizontalBar
                yticks(ax, posVec);
                yticklabels(ax, cellLabels);
                ylim(ax, [0.4, nCells + 0.6]);
                ax.YDir = 'reverse';
                xlabel(ax, valueCol, 'FontSize', fs.axlbl, 'Interpreter','none');
            else
                xticks(ax, posVec);
                if showCatLabels
                    xticklabels(ax, cellLabels);
                else
                    xticklabels(ax, repmat({''}, 1, numel(posVec)));
                end
                xlim(ax, [0.4, nCells + 0.6]);
                ax.YDir = 'normal';
                ylabel(ax, valueCol, 'FontSize', fs.axlbl, 'Interpreter','none');
            end

            % ------------------------------------------------------------------
            % Significance brackets (group comparison within visit), identical
            % scheme to drawBoxRow: a horizontal line above the boxes (vertical
            % mode) or to the right of them (horizontal mode), spanning the two
            % compared cell positions. Color set by the caller (red = FDR-sig,
            % black = uncorrected-only). Stacked so multiple brackets don't overlap.
            % ------------------------------------------------------------------
            if ~isempty(sigBrackets)
                if horizontalBar
                    vlim = xlim(ax);            % value axis = x
                else
                    vlim = ylim(ax);            % value axis = y
                end
                vspan = diff(vlim);
                if vspan <= 0, vspan = 1; end
                base = vlim(2) + 0.04 * vspan;
                step = 0.07 * vspan;
                tick = 0.05 * vspan;
                topV = base;
                for i = 1:numel(sigBrackets)
                    p  = sigBrackets(i).pos;
                    c  = sigBrackets(i).color;
                    ls = sigBrackets(i).LineStyle;
                    lv = base + (i-1) * step;
                    topV = max(topV, lv);
                    p1 = min(p);  p2 = max(p);
                    if horizontalBar
                        line(ax, [lv lv], [p1 p2], 'LineStyle', ls, 'Color', c, 'LineWidth', 1.6, ...
                            'HandleVisibility', 'off');
                        line(ax, [lv lv-tick], [p1 p1], 'Color', c, 'LineWidth', 1.6, ...
                            'HandleVisibility', 'off');
                        line(ax, [lv lv-tick], [p2 p2], 'Color', c, 'LineWidth', 1.6, ...
                            'HandleVisibility', 'off');
                    else
                        line(ax, [p1 p2], [lv lv], 'LineStyle', ls, 'Color', c, 'LineWidth', 1.6, ...
                            'HandleVisibility', 'off');
                        line(ax, [p1 p1], [lv lv-tick], 'Color', c, 'LineWidth', 1.6, ...
                            'HandleVisibility', 'off');
                        line(ax, [p2 p2], [lv lv-tick], 'Color', c, 'LineWidth', 1.6, ...
                            'HandleVisibility', 'off');
                    end
                end
                if horizontalBar
                    xlim(ax, [vlim(1), topV + 0.04*vspan]);
                else
                    ylim(ax, [vlim(1), topV + 0.04*vspan]);
                end
            end

            ax.FontSize = fs.tick;
            box(ax,'on');
            hold(ax,'off');
        end

        function figHandle = plotMainVsSensitivity(msNames, ...
            effect_size_mean_interaction, effect_size_mean_grp, effect_size_mean_vis, ...
            betas_interaction, betas_grp, betas_vis, ...
            effect_size_mean_interaction_sens, effect_size_mean_grp_sens, effect_size_mean_vis_sens, ...
            betas_interaction_sens, betas_grp_sens, betas_vis_sens, ...
            effectSizeToPlot, saveResAndFigures, figSaveDir, sensiDataName)
            % PLOTMAINVSSENSITIVITY  Compare main analysis vs sensitivity analysis results.
            %
            %   See header comments for details.
        
            %% --- Setup -----------------------------------------------------------
            N = numel(msNames);
            if N == 1
                halfN = 1; %special case (plot all Ms)
            else
                halfN = N/2;
            end
        
            % Unique muscle labels come from the fast-leg half
            uniqueMuscles = msNames(1:halfN);
        
            % One color per unique muscle
            colors = lines(halfN);
            if halfN > 7
                colors = [lines(7); hsv(halfN-7)*0.85];   % extend palette if >7
            end
        
            %% --- Panel configuration --------------------------------------------
            panels = {
                'Betas',       'Interaction', betas_interaction,            betas_interaction_sens;
                'Betas',       'Group',       betas_grp,                    betas_grp_sens;
                'Betas',       'Visit',       betas_vis,                    betas_vis_sens;
                ['Effect size ' effectSizeToPlot], 'Interaction', effect_size_mean_interaction, effect_size_mean_interaction_sens;
                ['Effect size ' effectSizeToPlot], 'Group',       effect_size_mean_grp,         effect_size_mean_grp_sens;
                ['Effect size ' effectSizeToPlot], 'Visit',       effect_size_mean_vis,         effect_size_mean_vis_sens;
            };
        
            %% --- Figure ---------------------------------------------------------
            figHandle = figure('Color','w','Position',[100 100 1500 950], ...
                               'Name',['Sensitivity Analysis: Main vs ' sensiDataName]);
        
            for p = 1:6
                ax = subplot(2,3,p);
                hold(ax,'on');
        
                xData = panels{p,3};
                yData = panels{p,4};
        
                if numel(xData) ~= N || numel(yData) ~= N
                    error('All numeric inputs must have the same length as msNames.');
                end
        
                % --- Plot each muscle (fast = filled, slow = open) ---------------
                for m = 1:halfN
                    % Fast leg (filled)
                    scatter(ax, xData(m), yData(m), 90, colors(m,:), 'filled', ...
                            'MarkerEdgeColor', colors(m,:)*0.6, 'LineWidth', 0.8);
                    if halfN > 1
                        % Slow leg (open)
                        scatter(ax, xData(m+halfN), yData(m+halfN), 90, colors(m,:), ...
                                'LineWidth', 1.6);
                    end
        
                    % Label muscles only in the first panel (top-left)
                    if p == 1
                        text(ax, xData(m), yData(m), ['  ' uniqueMuscles{m}], ...
                             'Color', colors(m,:), 'FontSize', 8, ...
                             'VerticalAlignment','middle','FontWeight','bold');
                    end
                end
        
                % --- Axis limits centered around data, symmetric -----------------
                allVals = [xData(:); yData(:)];
                allVals = allVals(isfinite(allVals));
                if isempty(allVals)
                    lims = [-1 1];
                else
                    lo = min(allVals); hi = max(allVals);
                    if lo == hi, pad = max(abs(lo),1)*0.2; else, pad = 0.1*(hi-lo); end
                    lims = [lo-pad, hi+pad];
                end
        
                % --- Reference lines --------------------------------------------
                plot(ax, lims, lims, 'k--', 'LineWidth', 1.2);                   % y = x
                plot(ax, lims, [0 0], 'Color',[0.5 0.5 0.5], 'LineStyle',':');   % y = 0
                plot(ax, [0 0], lims, 'Color',[0.5 0.5 0.5], 'LineStyle',':');   % x = 0
        
                xlim(ax, lims); ylim(ax, lims);
                axis(ax,'square');
                grid(ax,'on'); box(ax,'on');
                xlabel(ax,['Main ' panels{p,1}]);
                ylabel(ax,['Sensitivity ' panels{p,1}]);
                title(ax, sprintf('%s',panels{p,2}),'FontWeight','bold');
            end
        
            %% --- Marker-style legend (panel 3) ----------------------------------
            axLeg = subplot(2,3,3);
            hFast = scatter(axLeg, NaN, NaN, 90, [0.2 0.2 0.2], 'filled', ...
                            'MarkerEdgeColor',[0.2 0.2 0.2]);
            hSlow = scatter(axLeg, NaN, NaN, 90, [0.2 0.2 0.2], 'LineWidth', 1.6);
            hYX   = plot(axLeg, NaN, NaN, 'k--', 'LineWidth', 1.2);
            hZero = plot(axLeg, NaN, NaN, 'Color',[0.5 0.5 0.5], 'LineStyle',':');
            legend(axLeg, [hFast hSlow hYX hZero], ...
                   {'Fast leg (filled)','Slow leg (open)','y = x','x = 0 / y = 0'}, ...
                   'Location','northwest','FontSize',8,'Box','on');
        
            %% --- Muscle color legend (panel 6) ----------------------------------
            axMusLeg = subplot(2,3,6);
            hMuscles = gobjects(halfN,1);
            for m = 1:halfN
                hMuscles(m) = scatter(axMusLeg, NaN, NaN, 90, colors(m,:), 'filled', ...
                                      'MarkerEdgeColor', colors(m,:)*0.6, 'LineWidth', 0.8);
            end
            % Choose 1 or 2 columns depending on muscle count
            if halfN > 6
                nCols = 2;
            else
                nCols = 1;
            end
            legend(axMusLeg, hMuscles, uniqueMuscles, ...
                   'Location','best','FontSize',7,'Box','on', ...
                   'NumColumns', nCols, 'Interpreter','none');
        
            %% --- Super title ----------------------------------------------------
            sgtitle(['Sensitivity Analysis: Betas and Effect Sizes in Main vs ' sensiDataName], ...
                    'FontSize',14,'FontWeight','bold');
        
            %% --- Save figure ----------------------------------------------------
            if saveResAndFigures && ~isempty(figSaveDir)
                if ~exist(figSaveDir,'dir')
                    mkdir(figSaveDir);
                end
                figName = sprintf('mainVs%s', sensiDataName);
                savefig(figHandle, fullfile(figSaveDir, [figName '.fig']));
                try
                    exportgraphics(figHandle, fullfile(figSaveDir,[figName '.png']), ...
                                   'Resolution',300);
                catch
                    saveas(figHandle, fullfile(figSaveDir,[figName '.png']));
                end
            end
        end
        
        function [table_perM,table_allMs] = summarizeAssumptionChecks(msNames, bothLegParamName, dataName, dataDir, alpha)
            %wrapper to get summary table for perM and allMs in 1 call.
            if nargin < 5 || isempty(alpha)
                alpha = [];  %give default to the final caller
            end

            if ~isempty(msNames)
                curDir = [dataDir 'perMs' filesep];
                pooled = false;
                table_perM = emgAnalysis.aiUtils.buildAssumptionChecksTable(msNames, curDir, pooled, dataName, alpha);   % alpha defaults to 0.05
             else
                table_perM = [];
            end
            
            if ~isempty(bothLegParamName)
                curDir = [dataDir 'allMs' filesep];
                pooled = true;
                table_allMs = emgAnalysis.aiUtils.buildAssumptionChecksTable(bothLegParamName, curDir, pooled, dataName, alpha);   % alpha defaults to 0.05
            else
                table_allMs = [];
            end

        end
        
        function summaryT = buildAssumptionChecksTable(msNames, dataDir, pooled, dataName, alpha)
            % The worker that the wraper funciton will call to build the
            % summary table
            % summarizeAssumptionChecks  Summarize Shapiro-Wilk and Bartlett results.
            %
            %   summaryT = summarizeAssumptionChecks(msNames, resDir)
            %   summaryT = summarizeAssumptionChecks(msNames, resDir, alpha)
            %
            %   Inputs:
            %       msNames - cell array (or string array) of muscle names
            %       dataDir  - directory containing the CSV files
            %       alpha   - significance level (optional; default = 0.05)
            %
            %   For each muscle, the file
            %       <resDir>/descriptive_<muscleName>_assumption_checks.csv
            %   is loaded. The function uses rows where level_type == "overall" to
            %   pull the Shapiro-Wilk and Bartlett p-values.
            %
            %   Output table columns:
            %       muscleName, SWpvalue, SWviolation, Bartlettpvalue, BartlettViolation
            %
            %   A final row with muscleName = "total" reports the count of muscles
            %   that violated each assumption (p < alpha).

            if nargin < 5 || isempty(alpha)
                alpha = utils.autoStudyConst.alpha_val;  % standard statistical default
            end

            % Accept either a cell array or a string array
            msNames = string(msNames);
            nMuscles = numel(msNames);

            % Preallocate
            muscleName        = strings(nMuscles, 1);
            SWpvalue          = nan(nMuscles, 1);
            SWviolation       = zeros(nMuscles, 1);   % numeric 0/1 so sums work
            Bartlettpvalue    = nan(nMuscles, 1);
            BartlettViolation = zeros(nMuscles, 1);

            for i = 1:nMuscles
                ms = msNames(i);
                muscleName(i) = ms;

                if pooled
                    %format: descriptive_q1_pooled_emgnorm_assumption_checks
                    fname = fullfile(dataDir, ...
                        sprintf('descriptive_q1_pooled_%s_assumption_checks.csv', dataName));
                else
                    fname = fullfile(dataDir, ...
                        sprintf('descriptive_per_muscle_2way_%s_assumption_checks.csv', ms));
                end

                if ~isfile(fname)
                    warning('File not found: %s. Leaving NaN for this muscle.', fname);
                    continue;
                end

                T = readtable(fname, 'TextType', 'string');

                % Defensive: ensure expected columns exist
                reqCols = {'test_name', 'level_type', 'p_value'};
                missing = reqCols(~ismember(reqCols, T.Properties.VariableNames));
                if ~isempty(missing)
                    warning('File %s is missing column(s): %s. Skipping.', ...
                        fname, strjoin(missing, ', '));
                    continue;
                end

                testName  = string(T.test_name);
                levelType = string(T.level_type);
                pvals     = T.p_value;

                % --- Shapiro-Wilk @ overall ---
                idxSW = (testName == "Shapiro-Wilk") & (levelType == "overall");
                if any(idxSW)
                    pSW = pvals(find(idxSW, 1, 'first'));
                    SWpvalue(i)    = pSW;
                    SWviolation(i) = double(pSW < alpha);
                else
                    warning('No Shapiro-Wilk/overall row in %s.', fname);
                end

                % --- Bartlett @ overall ---
                idxB = (testName == "Bartlett") & (levelType == "overall");
                if any(idxB)
                    pB = pvals(find(idxB, 1, 'first'));
                    Bartlettpvalue(i)    = pB;
                    BartlettViolation(i) = double(pB < alpha);
                else
                    warning('No Bartlett/overall row in %s.', fname);
                end
            end

            summaryT = table(muscleName, SWpvalue, SWviolation, ...
                             Bartlettpvalue, BartlettViolation);

            % Append the "total" row: counts of violations in cols 3 and 5,
            % NaN placeholders for the p-value columns.
            totalRow = table(sprintf("total (out of %d)", numel(msNames)),...
                NaN, sum(SWviolation), ...
                             NaN, sum(BartlettViolation), ...
                'VariableNames', summaryT.Properties.VariableNames);

            summaryT = [summaryT; totalRow];
        end
        
        function results = compareEta2Categories(csvFileA, csvFileB, ...
                rowNamesA, rowNamesB, filetypeNameA, fileTypeNameB, effectSizeToPlot)
        %COMPAREETA2CATEGORIES Compare partial eta^2 effect sizes between two paired sets of files.
        %
        % For each term ('group','visit','group:visit') builds one aggregated table
        % across all file pairs: row i pairs the i-th csvFileA with the i-th csvFileB.
        % Per row it reports each file's Eta2_partial, the raw signed difference
        % (A - B), each file's magnitude category, and how the category changed A->B.
        % Magnitude categories are assigned from abs(Eta2_partial) against esThresh
        % (obtained from setupEffectSizePlotParams). Note partial eta^2 is
        % non-negative by construction, so abs() only matters for signed or
        % artefactual inputs.
        %
        % [OUTPUT]
        %   - results: struct with one aggregated table per term. Fields:
        %        group, visit, group_visit (group_visit holds the 'group:visit'
        %        interaction; ':' is not a valid field name). Each table has one row
        %        per file pair and columns:
        %           FileA, FileB               : basenames (no extension) of the pair
        %           Eta2_<fileAdispName>        : A's Eta2_partial (raw, signed)
        %           Eta2_<fileBdispName>        : B's Eta2_partial (raw, signed)
        %           (<fileAdispName> - <fileBdispName>) : raw difference A - B
        %           Category_<fileAdispName>    : A's magnitude category
        %           Category_<fileBdispName>    : B's magnitude category
        %           CategoryChange              : "increased (A->B)" / "decreased
        %              (A->B)" / "unchanged", computed from category RANK (can read
        %              "unchanged" while the numeric difference is non-zero if both
        %              values fall in the same bin). Each table is also printed.
        %
        % [INPUT]
        %   - csvFileA: cell array of char/string paths to CSV files, one per pair.
        %        Each CSV must have columns 'Term' and 'Eta2_partial' and the three
        %        rows 'group','visit','group:visit'. A scalar char/string is accepted
        %        and treated as a 1-element set. Size must equal csvFileB.
        %   - csvFileB: cell array of char/string paths, same size as csvFileA. The
        %        i-th element is paired with the i-th element of csvFileA.
        %   - rowNamesA/rowNamesB: cell array of each row's names (e.g.,
        %       msNames to identify each row as a muscle)
        %   - fileTypeNameB: char/string. Short label for set A used in column names
        %        (e.g. 'original'). Must be DISTINCT from fileBdispName so table
        %        variable names stay unique.
        %   - fileTypeNameB: char/string. Short label for set B used in column names
        %        (e.g. 'outlier rmd'). Must differ from fileAdispName.
        %   - effectSizeToPlot: OPTIONAL char/string, DEFAULT 'eta_sq'. Selects the
        %        effect-size settings passed to setupEffectSizePlotParams, which
        %        supplies esThresh, a 3-element strictly ascending vector
        %        [small medium large] used as:
        %           abs(eta2) <  esThresh(1)               -> "less than small"
        %           esThresh(1) <= abs(eta2) < esThresh(2) -> "small"
        %           esThresh(2) <= abs(eta2) < esThresh(3) -> "medium"
        %           abs(eta2) >= esThresh(3)               -> "large"
        %        For 'eta_sq' these are Cohen conventions (conventional cutoffs, not
        %        substantive thresholds).
        %
        % Examples:
        %   % Compare low-VIF vs all-data partial eta^2 across 20 per-muscle CSVs:
        %   fA = fullfile(dir, compose('eta2_lowvif_m%02d.csv', 1:20));   % cellstr
        %   fB = fullfile(dir, compose('eta2_all_m%02d.csv',    1:20));
        %   results = compareEta2Categories(fA, fB, 'lowVIF', 'allData');
        %
        %   % Single pair, explicit effect-size setting:
        %   results = compareEta2Categories('a.csv', 'b.csv', 'A', 'B', 'eta_sq');
        %
        %   results.group_visit   % aggregated interaction table across all pairs
        %
        % See also: emgAnalysis.aiUtils.readEffectSizeTable,
        %   emgAnalysis.aiUtils.lookupTerm, emgAnalysis.aiUtils.categorizeES,
        %   emgAnalysis.aiUtils.categoryChange,
        %   emgAnalysis.emgRegressionHelper.setupEffectSizePlotParams

        % $Author: Claude Opus 4.8 $  $Date: 2026/07/15 14:47:52 $    $Revision: 0.1 $
        % Copyright: Sensorimotor Learning Laboratory 2026

        %TODO: need to also read betas to give ES a sign so that the
        %"extrene" takes sign into account (-mid to pos small -> extreme)
            if nargin < 7 || isempty(effectSizeToPlot)
                effectSizeToPlot = 'eta_sq'; %default
            end
            [~,~, esThresh,~,esLabel]=...
                emgAnalysis.emgRegressionHelper.setupEffectSizePlotParams(effectSizeToPlot);

            % --- accept a scalar char/string as a 1-element set -------------
            if ~iscell(csvFileA), csvFileA = {csvFileA}; end
            if ~iscell(csvFileB), csvFileB = {csvFileB}; end

            % --- validate paired sets ---------------------------------------
            if numel(csvFileA) ~= numel(csvFileB)
                error('compareEta2Categories:sizeMismatch', ...
                      'csvFileA (%d) and csvFileB (%d) must have the same number of elements.', ...
                      numel(csvFileA), numel(csvFileB));
            end
            if isempty(csvFileA)
                error('compareEta2Categories:emptyInput', ...
                      'csvFileA and csvFileB are empty; nothing to compare.');
            end
            if strcmp(filetypeNameA, fileTypeNameB)
                error('compareEta2Categories:dupDispName', ...
                      'fileAdispName and fileBdispName must be distinct (they form unique column names).');
            end

            expectedTerms = {'group:visit','visit','group'};
            fieldNames    = {'group_visit','visit','group'};
            catOrder      = ["less than small","small","medium","large"];

            nP = numel(csvFileA);
            nT = numel(expectedTerms);

            % --- preallocate per-pair (rows) x per-term (cols) accumulators --
            eta2A_all  = nan(nP, nT);
            eta2B_all  = nan(nP, nT);
            diff_all   = nan(nP, nT);
            catA_all   = strings(nP, nT);
            catB_all   = strings(nP, nT);
            change_all = strings(nP, nT);
            extremeMarker = strings(nP, nT);
            
            fprintf('Effect size to plot: %s. esThresh used: [%.4g %.4g %.4g]  (small, medium, large)\n', ...
                    effectSizeToPlot,esThresh(1), esThresh(2), esThresh(3));

            % --- process each file pair once --------------------------------
            for i = 1:nP
                fileA = csvFileA{i};
                fileB = csvFileB{i};

                tA = emgAnalysis.aiUtils.readEffectSizeTable(fileA);
                tB = emgAnalysis.aiUtils.readEffectSizeTable(fileB);

                for k = 1:nT
                    term = expectedTerms{k};

                    eta2A = emgAnalysis.aiUtils.lookupTerm(tA, term, fileA);
                    eta2B = emgAnalysis.aiUtils.lookupTerm(tB, term, fileB);

                    catA = emgAnalysis.aiUtils.categorizeES(eta2A, esThresh);
                    catB = emgAnalysis.aiUtils.categorizeES(eta2B, esThresh);

                    eta2A_all(i,k)  = eta2A;
                    eta2B_all(i,k)  = eta2B;
                    diff_all(i,k)   = eta2A - eta2B;               % raw, signed
                    catA_all(i,k)   = catA;
                    catB_all(i,k)   = catB;
                    [change_all(i,k), extremeMarker(i,k)] = emgAnalysis.aiUtils.categoryChange(catA, catB, catOrder);
                end
            end

            % --- build, print, and return one aggregated table per term -----
            results = struct();
            fprintf('\n'); %start with an empty rows
            for k = 1:nT
                term = expectedTerms{k};
                %make sure row names is a column vector
                T = table( reshape(rowNamesA,[],1), reshape(rowNamesB,[],1), ...
                           eta2A_all(:,k), eta2B_all(:,k), diff_all(:,k), ...
                           catA_all(:,k), catB_all(:,k), change_all(:,k), extremeMarker(:,k), ...
                    'VariableNames', {filetypeNameA,fileTypeNameB, ...
                        [esLabel '_' filetypeNameA], [esLabel '_' fileTypeNameB], ...
                        sprintf('(%s - %s)', filetypeNameA, fileTypeNameB), ...
                        ['ESRange_' filetypeNameA], ['ESRange_' fileTypeNameB], ...
                        'RangeChange','Extreme (changed more than 2 categoreis)'});

                fprintf('\n=== Term: %s  (%d file pairs) ===\n', term, nP);
                disp(T);

                results.(fieldNames{k}) = T;
            end
        end

        % HELPER FUNCTION ------------------------------------------------------------------------
        function t = readEffectSizeTable(csvFile)
            if exist(csvFile, 'file') ~= 2
                error('compareEta2Categories:fileNotFound', ...
                      'File "%s" (%s) not found.', csvFile);
            end
            raw = readtable(csvFile);

            termCol = emgAnalysis.aiUtils.findColumn(raw, 'Term');
            etaCol  = emgAnalysis.aiUtils.findColumn(raw, 'Eta2_partial');
            if isempty(termCol) || isempty(etaCol)
                error('compareEta2Categories:missingColumns', ...
                     ['File "%s" must contain columns ''Term'' and ''Eta2_partial''. ' ...
                      'Found: %s'], csvFile, strjoin(raw.Properties.VariableNames, ', '));
            end

            terms = strtrim(string(raw.(termCol)));
            eta2  = raw.(etaCol);
            if ~isnumeric(eta2)
                eta2 = str2double(string(eta2));   % tolerate quoted/text numerics
            end
            t = table(terms, eta2, 'VariableNames', {'Term','Eta2_partial'});
        end

        % ------------------------------------------------------------------------
        function name = findColumn(t, target)
            vn  = t.Properties.VariableNames;
            idx = find(strcmpi(vn, target), 1);   % case-insensitive
            if isempty(idx), name = ''; else, name = vn{idx}; end
        end

        % ------------------------------------------------------------------------
        function val = lookupTerm(t, term, srcFile)
            idx = find(strcmpi(strtrim(t.Term), term));
            if isempty(idx)
                error('compareEta2Categories:termNotFound', ...
                      'Term "%s" not found in %s.', term, srcFile);
            end
            if numel(idx) > 1
                error('compareEta2Categories:termDuplicated', ...
                      'Term "%s" appears %d times in %s.', term, numel(idx), srcFile);
            end
            val = t.Eta2_partial(idx);
        end

        % ------------------------------------------------------------------------
        function c = categorizeES(x, thr)
            if ~isfinite(x)
                c = "undefined";   % NaN/Inf guard: do NOT fall through to "large"
                return;
            end
            ax = abs(x);
            if     ax <  thr(1), c = "less than small";
            elseif ax <  thr(2), c = "small";
            elseif ax <  thr(3), c = "medium";
            else,                c = "large";
            end
        end

        % ------------------------------------------------------------------------
        function [change, extremeMarker] = categoryChange(catA, catB, catOrder)
            %the change is considered extreme if there is sign flip or if
            %the category changed was not adjacenet (e.g., small to large)
            %TODO: the ES right now is unsigned bc we adon't have beta,
            %need to add beta info to sign this.
            rA = find(catOrder == catA, 1);
            rB = find(catOrder == catB, 1);
            if isempty(rA) || isempty(rB)
                change = "undefined";
            elseif rB > rA
                change = sprintf("increased (%s->%s)",catA, catB);
            elseif rB < rA
                change = sprintf("decreased (%s->%s)",catA, catB);
            else
                change = "unchanged";
            end
            if abs(rB - rA) >= 2
                extremeMarker = 'extreme';
            else
                extremeMarker = ''; %no marker.
            end
        end
        
                %         function int_effect = compute_interaction(T, varname, groups_u, visits_u)
%             % Compute difference-in-differences (Group x Visit interaction)
%             m = nan(2,2);
%             for g = 1:length(groups_u)
%                 for v = 1:length(visits_u)
%                     idx = T.Group == groups_u{g} & T.Visit == visits_u{v};
%                     m(g,v) = nanmean(T.(varname)(idx));
%                 end
%             end
%             % Interaction = (G1_V2 - G1_V1) - (G2_V2 - G2_V1)
%             int_effect = (m(1,2) - m(1,1)) - (m(2,2) - m(2,1));
%         end

        function d = obsolete_cohens_d(x1, x2)
            n1 = sum(~isnan(x1)); n2 = sum(~isnan(x2));
            sp = sqrt(((n1-1)*var(x1, 'omitnan') + (n2-1)*var(x2, 'omitnan')) / (n1+n2-2));
            d = (mean(x1, 'omitnan') - mean(x2, 'omitnan')) / (sp + eps);
        end
        
        function out = obsolete_ternary(cond, a, b)
            if cond, out = a; else, out = b; end
        end

        function p_fwer = obsolete_perm_fwer(obs_t, perm_t_matrix)
            nPerm = size(perm_t_matrix, 1);
            nTests = length(obs_t);
            max_null_t = max(abs(perm_t_matrix), [], 2);
            p_fwer = nan(nTests, 1);
            for i = 1:nTests
                p_fwer(i) = mean(max_null_t >= abs(obs_t(i)), 'omitnan');
            end
        end

        function obsolete_print_results_table(pred_label, effect_name, est, p_raw, fdr, fwer, d_vals, muscleNames, alpha)
            %[INPUT]
            % - d_vals: interaction cohen's D effect size
            fprintf('\n--- %s: %s ---\n', pred_label, effect_name);
            if ~isempty(d_vals)
                fprintf('%-16s %10s %10s %10s %10s %10s\n', ...
                    'Muscle', 'Estimate', 'p_raw', 'p_FDR', 'p_FWER', 'Cohen_d');
                fprintf('%s\n', repmat('-', 1, 62));
                for m = 1:length(est)
                    marker = '';
                    %append it so that if multiple significant will show
                    %multiple
                    if fdr.p_raw(m) < alpha, marker = ' +'; end
                    if fdr.sig(m), marker = [marker ' **']; end
                    if fwer(m) < alpha, marker = [marker ' --']; end
                    fprintf('%-8d %-8s %10.4f %10.4f %10.4f %10.4f %10.3f%s\n', ...
                        m, char(muscleNames(m)),est(m), p_raw(m), fdr.p_adj(m), fwer(m), d_vals(m), marker);
                end
            else
                fprintf('%-16s %10s %10s %10s %10s\n', 'Muscle', 'Estimate', 'p_raw', 'p_FDR', 'p_FWER');
                fprintf('%s\n', repmat('-', 1, 50));
                for m = 1:length(est)
                    marker = '';
                    if fdr.p_raw(m) < alpha, marker = ' +'; end
                    if fdr.sig(m), marker = [marker ' **']; end
                    if fwer(m) < alpha, marker = [marker ' --']; end
                    fprintf('%-8d %-8s %10.4f %10.4f %10.4f %10.4f%s\n', ...
                        m, char(muscleNames(m)),est(m), p_raw(m), fdr.p_adj(m), fwer(m), marker);
                end
            end
            fprintf('  + = raw p significant  ** = FDR significant   -- = FWER significant\n');
        end

        function cmap = obsolete_redblue(n)
            if nargin < 1, n = 256; end
            half = floor(n/2);
            r = [linspace(0.2, 1, half), linspace(1, 0.8, n-half)];
            g = [linspace(0.2, 1, half), linspace(1, 0.2, n-half)];
            b = [linspace(0.8, 1, half), linspace(1, 0.2, n-half)];
            cmap = [r', g', b'];
        end
        
        function fig = obsolete_boxPlotByGroupVisits(data, group_labels, visit_labels, muscle_labels, pltTitle)
            % Data dimensions: 2 x 3 x 21 x 20
            %   Dim 1: Groups   (2)
            %   Dim 2: Visits   (3)
            %   Dim 3: Subjects (21)
            %   Dim 4: Muscles  (20)
            
            % -------------------------------------------------------------------------
            % REPLACE THIS SECTION with your actual data
            % data should be a 2x3x21x20 array
            rng(42);
            
            % --- Color scheme: one color per group, shaded per visit ---
            group_colors = [0.20 0.45 0.75;   % blue  - Group 1
                            0.85 0.33 0.10];  % orange - Group 2
            
            % Build a 6-element color array [G1V1, G1V2, G1V3, G2V1, G2V2, G2V3]
            % and lighten progressively per visit
            box_colors = zeros(6, 3);
            alpha_levels = [1.0, 0.65, 0.35];   % opacity proxy via lightening
            idx = 1;
            for g = 1:2
                for v = 1:3
                    base = group_colors(g, :);
                    box_colors(idx, :) = 1 - alpha_levels(v) * (1 - base);  % lighten toward white
                    idx = idx + 1;
                end
            end
            
            % --- Layout ---
            n_muscles = length(muscle_labels);
            n_rows    = 4;
            n_cols    = ceil(n_muscles/n_rows);
            n_groups  = length(group_labels);
            n_visits  = length(visit_labels);
            n_boxes   = n_groups * n_visits;   % 6 boxes per subplot
            n_subj    = size(data,3);
            
            % x-positions for the 6 boxes (slight gap between group pairs)
            x_pos = [1 2 3   5 6 7];          % gap between group 1 and group 2
            jitter_width = 0.18;
            
            % --- Figure ---
            fig = figure('Name', 'Muscle Boxplots', ...
                         'Units', 'normalized', ...
                         'OuterPosition', [0 0 1 1], ...   % full screen
                         'Color', 'w');
            
            tiledlayout(n_rows, n_cols, ...
                'TileSpacing', 'compact', ...
                'Padding',     'compact');
            
            for m = 1:n_muscles
            
                nexttile;
                hold on;
            
                % ---- PASS 1: Draw all boxplots (bottom layer) -------------------------
                box_idx = 1;
                for g = 1:n_groups
                    for v = 1:n_visits
            
                        y   = squeeze(data(g, v, :, m));
                        xc  = x_pos(box_idx);
                        bw  = 0.38;
                        col  = box_colors(box_idx, :);
                        edge = col * 0.55;
            
                        q1  = prctile(y, 25);
                        med = median(y);
                        q3  = prctile(y, 75);
                        iqr_val = q3 - q1;
                        w_lo = max(min(y(y >= q1 - 1.5*iqr_val)), q1 - 1.5*iqr_val);
                        w_hi = min(max(y(y <= q3 + 1.5*iqr_val)), q3 + 1.5*iqr_val);
                        outliers = y(y < w_lo | y > w_hi);
            
                        % Box body
                        rectangle('Position', [xc-bw, q1, 2*bw, q3-q1], ...
                                   'FaceColor', col, 'EdgeColor', edge, 'LineWidth', 1.2);
                        % Median line
                        plot([xc-bw, xc+bw], [med, med], '-', ...
                             'Color', edge, 'LineWidth', 2);
                        % Whiskers
                        plot([xc, xc], [w_lo, q1], '-', 'Color', edge, 'LineWidth', 1);
                        plot([xc, xc], [q3, w_hi], '-', 'Color', edge, 'LineWidth', 1);
                        plot([xc-bw*0.4, xc+bw*0.4], [w_lo, w_lo], '-', 'Color', edge, 'LineWidth', 1);
                        plot([xc-bw*0.4, xc+bw*0.4], [w_hi, w_hi], '-', 'Color', edge, 'LineWidth', 1);
                        % Outliers
                        if ~isempty(outliers)
                            plot(repmat(xc, size(outliers)), outliers, 'o', ...
                                 'MarkerSize', 4, 'MarkerEdgeColor', edge, ...
                                 'MarkerFaceColor', 'w', 'LineWidth', 0.8);
                        end
            
                        box_idx = box_idx + 1;
                    end
                end
            
                % ---- PASS 2: Draw subject lines & scatter (middle + top layers) -------
                for g = 1:n_groups
            
                    % One fixed jitter offset per subject, shared across all visits so
                    % connecting lines track each participant cleanly
                    jitter_offsets = (rand(n_subj, 1) - 0.5) * 2 * jitter_width;
            
                    % Collect x and y positions for all visits of this group
                    x_pts = zeros(n_subj, n_visits);   % (subjects x visits)
                    y_pts = zeros(n_subj, n_visits);
            
                    for v = 1:n_visits
                        box_idx   = (g-1)*n_visits + v;
                        xc        = x_pos(box_idx);
                        x_pts(:,v) = xc + jitter_offsets;
                        y_pts(:,v) = squeeze(data(g, v, :, m));
                    end
            
                    line_col = group_colors(g, :);
            
                    % Draw a connecting line per subject across the 3 visits
                    for s = 1:n_subj
                        plot(x_pts(s,:), y_pts(s,:), '-', ...
                             'Color', [line_col, 0.25], ...   % [R G B alpha]
                             'LineWidth', 0.8);
                    end
            
                    % Draw scatter dots on top
                    for v = 1:n_visits
                        box_idx = (g-1)*n_visits + v;
                        edge    = box_colors(box_idx,:) * 0.55;
                        scatter(x_pts(:,v), y_pts(:,v), 18, ...
                                'MarkerFaceColor', edge, ...
                                'MarkerEdgeColor', 'none', ...
                                'MarkerFaceAlpha', 0.75);
                    end
                end
            
                % --- Axes formatting ---
                set(gca, 'XTick', x_pos, ...
                         'XTickLabel', repmat(visit_labels, 1, n_groups), ...
                         'XTickLabelRotation', 30, ...
                         'FontSize', 7, ...
                         'Box', 'off', ...
                         'TickDir', 'out');
            
                xlim([x_pos(1)-0.7, x_pos(end)+0.7]);
                title(muscle_labels{m}, 'FontSize', 8, 'FontWeight', 'bold');
                ylabel('Value', 'FontSize', 7);
            
                % Group label annotations above the axis
                yl = ylim;
                y_ann = yl(2) + 0.03 * diff(yl);
                text(mean(x_pos(1:3)), y_ann, group_labels{1}, ...
                     'HorizontalAlignment', 'center', 'FontSize', 7, ...
                     'FontWeight', 'bold', 'Color', group_colors(1,:) * 0.7, 'Clipping', 'off');
                text(mean(x_pos(4:6)), y_ann, group_labels{2}, ...
                     'HorizontalAlignment', 'center', 'FontSize', 7, ...
                     'FontWeight', 'bold', 'Color', group_colors(2,:) * 0.7, 'Clipping', 'off');
            
                hold off;
            end
            
            % --- Shared legend ---
            legend_handles = gobjects(n_boxes, 1);
            leg_labels     = cell(n_boxes, 1);
            ax_tmp = axes('Visible', 'off', 'Position', [0 0 0 0]);   % invisible dummy axes
            hold(ax_tmp, 'on');
            box_idx = 1;
            for g = 1:n_groups
                for v = 1:n_visits
                    legend_handles(box_idx) = patch(ax_tmp, NaN, NaN, box_colors(box_idx,:), ...
                        'EdgeColor', box_colors(box_idx,:)*0.55, 'LineWidth', 1.2);
                    leg_labels{box_idx} = sprintf('%s – %s', group_labels{g}, visit_labels{v});
                    box_idx = box_idx + 1;
                end
            end
            
            lgd = legend(ax_tmp, legend_handles, leg_labels, ...
                         'Orientation', 'horizontal', ...
                         'FontSize',     8, ...
                         'Box',          'off', ...
                         'Location',     'southoutside');
            
            sgtitle(pltTitle, ...
                    'FontSize', 13, 'FontWeight', 'bold');
            
            fprintf('Plot complete: %d muscles, %d boxplots each (%d groups × %d visits).\n', ...
                    n_muscles, n_boxes, n_groups, n_visits);
        end

        function [betas,effect_sizes] = obsolete_getEffectSizes_fromR(my_data, printRes, plotRes)
            %% ============================================================
            %  getEffectSizes_fromR.m
            %
            %  Calls R's effectsize package directly from MATLAB.
            %  Matches EXACTLY:
            %    eta_squared(lmer(Beta_Reactive ~ Group*Visit + (1|Subject)))
            %    cohens_f(lmer(Beta_Reactive ~ Group*Visit + (1|Subject)))
            %  Also extracts fixed-effect beta estimates from summary(m)$coefficients
            %
            %  Requirements:
            %    - R installed and Rscript on your system PATH
            %      (or set RSCRIPT_PATH below to the full path)
            %    - R packages: lme4, lmerTest, effectsize
            %
            %  Returns:
            %    effect_sizes — struct with fields:
            %      .terms           cell array of effect names  {n_eff x 1}
            %      .eta_sq          partial eta-squared         [n_eff x 1]
            %      .eta_sq_ci       95% CI                      [n_eff x 2]
            %      .cohens_f        Cohen's f                   [n_eff x 1]
            %      .cohens_f_ci     95% CI                      [n_eff x 2]
            %
            %    betas — struct with fields:
            %      .term            fixed-effect name            {n_coef x 1}
            %      .estimate        beta coefficient             [n_coef x 1]
            %      .se              standard error               [n_coef x 1]
            %      .df              Satterthwaite df             [n_coef x 1]
            %      .t_val           t-statistic                  [n_coef x 1]
            %      .p_val           p-value                      [n_coef x 1]

            %% --- 1. rite the R script to a temp file (only need to write it once, always using the same file) --------------------
            scriptDir = fileparts(matlab.desktop.editor.getActiveFilename);
            r_script_file = fullfile(scriptDir,'RCode','run_effectsize.R');
            tmp_data_file   = fullfile(scriptDir,'temp_matlab_to_r_data.csv');
            tmp_result_file = fullfile(scriptDir,'temp_r_effect_sizes.csv');
            tmp_beta_file   = fullfile(scriptDir,'temp_r_betas.csv');

            % --- Cleanup temp files, need to delete, otherwise next write will fail
            if isfile(tmp_data_file)
                delete(tmp_data_file);
            end
            if isfile(tmp_result_file)
                delete(tmp_result_file);
            end
            if isfile(tmp_beta_file)
                delete(tmp_beta_file);
            end
            
            if ~isfile(r_script_file)
                r_code = sprintf([ ...
                'library(lme4)\n' ...
                'library(lmerTest)\n' ...
                'library(effectsize)\n' ...
                '\n' ...
                'my_data <- read.csv("%s")\n' ...
                'my_data$Group   <- as.factor(my_data$Group)\n' ...
                'my_data$Visit   <- as.factor(my_data$Visit)\n' ...
                'my_data$Subject <- as.factor(my_data$Subject)\n' ...
                '\n' ...
                'm <- lmer(Beta ~ Group * Visit + (1|Subject),\n' ...
                '          data = my_data, REML = TRUE)\n' ...
                '\n' ...
                '# --- Effect sizes ---\n' ...
                'eta  <- as.data.frame(eta_squared(m))\n' ...
                'omg_sqrd <- as.data.frame(omega_squared(m))\n' ...
                'cohf <- as.data.frame(cohens_f(m))\n' ...
                '\n' ...
                'out_fx <- data.frame(\n' ...
                '  Term             = eta$Parameter,\n' ...
                '  Eta2_partial     = eta$Eta2_partial,\n' ...
                '  Eta2_CI_low      = eta$CI_low,\n' ...
                '  Eta2_CI_high     = eta$CI_high,\n' ...
                '  Omega2_partial   = omg_sqrd$Omega2_partial,\n' ...
                '  Omega2_CI_low    = omg_sqrd$CI_low,\n' ...
                '  Omega2_CI_high   = omg_sqrd$CI_high,\n' ...
                '  Cohens_f         = cohf$Cohens_f,\n' ...
                '  Cohens_f_CI_low  = cohf$CI_low,\n' ...
                '  Cohens_f_CI_high = cohf$CI_high\n' ...
                ')\n' ...
                'write.csv(out_fx, "%s", row.names = FALSE)\n' ...
                '\n' ...
                '# --- Beta estimates (fixed effects from lmerTest summary) ---\n' ...
                '# summary(m)$coefficients gives: Estimate, Std.Error, df, t value, Pr(>|t|)\n' ...
                '# lmerTest adds the df and p-value columns via Satterthwaite approximation\n' ...
                'coef_tbl <- as.data.frame(summary(m)$coefficients)\n' ...
                'coef_tbl$Term <- rownames(coef_tbl)\n' ...
                'rownames(coef_tbl) <- NULL\n' ...
                'names(coef_tbl) <- c("Estimate","SE","df","t_value","p_value","Term")\n' ...
                'coef_tbl <- coef_tbl[, c("Term","Estimate","SE","df","t_value","p_value")]\n' ...
                '\n' ...
                '# 95%% CI on betas via confint (Wald intervals, fast)\n' ...
                'ci_betas <- confint(m, method = "Wald")\n' ...
                '# confint returns rows for random effects (.sig01, .sigma) then fixed effects\n' ...
                'ci_fixed <- as.data.frame(ci_betas[rownames(ci_betas) %%in%% coef_tbl$Term, ])\n' ...
                'ci_fixed$Term <- rownames(ci_fixed)\n' ...
                'names(ci_fixed) <- c("CI_low","CI_high","Term")\n' ...
                '\n' ...
                'out_beta <- merge(coef_tbl, ci_fixed, by = "Term", sort = FALSE)\n' ...
                '# restore original row order (merge can shuffle)\n' ...
                'out_beta <- out_beta[match(coef_tbl$Term, out_beta$Term), ]\n' ...
                'write.csv(out_beta, "%s", row.names = FALSE)\n' ...
                '\n' ...
                'cat("R_DONE\\n")\n' ...
                ], strrep(tmp_data_file,   '\', '/'), ...
                   strrep(tmp_result_file, '\', '/'), ...
                   strrep(tmp_beta_file,   '\', '/'));

                fid = fopen(r_script_file, 'w');
                fprintf(fid, '%s', r_code);
                fclose(fid);
            end

            %% --- 2. Write data to a temp CSV so R can read it --------------------
            writetable(my_data, tmp_data_file);

            %% --- 3. Run the R script via system() --------------------------------
            RSCRIPT_PATH = '/usr/local/bin/Rscript/';
            cmd = sprintf('"%s" "%s"', RSCRIPT_PATH,r_script_file);

            fprintf('Running R effectsize calculation...\n');
            [status, output] = system(cmd);

            if status ~= 0
                error(['R call failed (exit code %d).\n' ...
                       'R output:\n%s\n\n' ...
                       'Check that:\n' ...
                       '  1. Rscript is installed and on PATH (or set RSCRIPT_PATH)\n' ...
                       '  2. R packages lme4, lmerTest, effectsize are installed\n' ...
                       '     (run in R: install.packages(c("lme4","lmerTest","effectsize")))\n'], ...
                       status, output);
            end

            if ~contains(output, 'R_DONE')
                warning('R script may not have completed. R output:\n%s', output);
            end


            %% --- 4. Read results back into MATLAB --------------------------------
            if ~isfile(tmp_result_file)
                error('Result file not found. R output was:\n%s', output);
            end

            results_tbl = readtable(tmp_result_file);

            % Package effect sizes into struct
            effect_sizes.terms        = results_tbl.Term;
            effect_sizes.eta_sq       = results_tbl.Eta2_partial;
            effect_sizes.eta_sq_ci    = [results_tbl.Eta2_CI_low, results_tbl.Eta2_CI_high];
            effect_sizes.cohens_f     = results_tbl.Cohens_f;
            effect_sizes.cohens_f_ci  = [results_tbl.Cohens_f_CI_low, results_tbl.Cohens_f_CI_high];

            effect_sizes.omega_sq     = results_tbl.Omega2_partial;
            effect_sizes.omega_sq_ci  = [results_tbl.Omega2_CI_low, results_tbl.Omega2_CI_high];

            % --- Read beta estimates ---
            if ~isfile(tmp_beta_file)
                error('Beta result file not found. R output was:\n%s', output);
            end

            beta_tbl = readtable(tmp_beta_file);

            % Package betas into struct
            betas.term     = beta_tbl.Term;
            betas.estimate = beta_tbl.Estimate;
            betas.se       = beta_tbl.SE;
            betas.df       = beta_tbl.df;
            betas.t_val    = beta_tbl.t_value;
            betas.p_val    = beta_tbl.p_value;
            betas.ci       = [beta_tbl.CI_low, beta_tbl.CI_high];  % 95% Wald CI

            fprintf('Done. Results from R:\n\n');


            %% --- 5. Display (mirrors R console output) ---------------------------
            if printRes
                fprintf('%-18s  %8s  %10s  %10s\n', 'Term', 'Eta2_p', 'CI_low', 'CI_high');
                fprintf('%s\n', repmat('-', 1, 52));
                for i = 1:height(results_tbl)
                    fprintf('%-18s  %8.4f  %10.4f  %10.4f\n', ...
                        effect_sizes.terms{i}, ...
                        effect_sizes.eta_sq(i), ...
                        effect_sizes.eta_sq_ci(i,1), ...
                        effect_sizes.eta_sq_ci(i,2));
                end
                
                fprintf('%-18s  %8s  %10s  %10s\n', 'Term', 'Omega2_p', 'CI_low', 'CI_high');
                fprintf('%s\n', repmat('-', 1, 52));
                for i = 1:height(results_tbl)
                    fprintf('%-18s  %8.4f  %10.4f  %10.4f\n', ...
                        effect_sizes.terms{i}, ...
                        effect_sizes.omega_sq(i), ...
                        effect_sizes.omega_sq_ci(i,1), ...
                        effect_sizes.omega_sq_ci(i,2));
                end

                fprintf('\n%-18s  %8s  %10s  %10s\n', 'Term', 'Cohens_f', 'CI_low', 'CI_high');
                fprintf('%s\n', repmat('-', 1, 52));
                for i = 1:height(results_tbl)
                    f_ci = effect_sizes.cohens_f_ci(i,:);
                    fprintf('%-18s  %8.4f  %10.4f  %10.4f\n', ...
                        effect_sizes.terms{i}, ...
                        effect_sizes.cohens_f(i), ...
                        f_ci(1), f_ci(2));
                end

                fprintf('\n%-22s  %9s  %7s  %9s  %7s  %8s  %10s  %10s\n', ...
                    'Term', 'Estimate', 'SE', 'df', 't', 'p', 'CI_low', 'CI_high');
                fprintf('%s\n', repmat('-', 1, 90));
                for i = 1:numel(betas.term)
                    fprintf('%-22s  %9.4f  %7.4f  %9.2f  %7.3f  %8.4f  %10.4f  %10.4f\n', ...
                        betas.term{i}, betas.estimate(i), betas.se(i), betas.df(i), ...
                        betas.t_val(i), betas.p_val(i), betas.ci(i,1), betas.ci(i,2));
                end
            end
LineStyle
            %% --- 6. Example: use effect_sizes struct in a bar plot ---------------
            if plotRes
                figure;
                tiledlayout(1, 3, 'TileSpacing', 'compact', 'Padding', 'compact');

                terms_short = strrep(effect_sizes.terms, ':', ' × ');  % nicer labels

                % --- Eta squared panel ---
                nexttile;
                b = bar(effect_sizes.eta_sq, 'FaceColor', [0.35 0.60 0.85], 'EdgeColor', 'none');
                hold on;
                % Error bars using CI
                err_lo = effect_sizes.eta_sq    - effect_sizes.eta_sq_ci(:,1);
                err_hi = effect_sizes.eta_sq_ci(:,2) - effect_sizes.eta_sq;
                errorbar(1:numel(effect_sizes.terms), effect_sizes.eta_sq, err_lo, err_hi, ...
                    'k', 'LineStyle', 'none', 'LineWidth', 1.5, 'CapSize', 8);
                xticks(1:numel(effect_sizes.terms));
                xticklabels(terms_short);
                ylabel('Partial \eta^2');
                title('Partial Eta-Squared (from R effectsize)');
                ylim([0, max(effect_sizes.eta_sq_ci(:,2)) * 1.2 + 0.01]);
                box off; grid on; grid minor;
                
                 % --- omega squared panel ---
                nexttile;
                b = bar(effect_sizes.omega_sq, 'FaceColor', [0.35 0.60 0.85], 'EdgeColor', 'none');
                hold on;
                % Error bars using CI
                err_lo = effect_sizes.omega_sq    - effect_sizes.omega_sq_ci(:,1);
                err_hi = effect_sizes.omega_sq_ci(:,2) - effect_sizes.omega_sq;
                errorbar(1:numel(effect_sizes.terms), effect_sizes.omega_sq, err_lo, err_hi, ...
                    'k', 'LineStyle', 'none', 'LineWidth', 1.5, 'CapSize', 8);
                xticks(1:numel(effect_sizes.terms));
                xticklabels(terms_short);
                ylabel('Partial \eta^2');
                title('Partial Eta-Squared (from R effectsize)');
                ylim([0, max(effect_sizes.omega_sq_ci(:,2)) * 1.2 + 0.01]);
                box off; grid on; grid minor;

                % --- Cohen's f panel ---
                nexttile;
                bar(effect_sizes.cohens_f, 'FaceColor', [0.95 0.55 0.35], 'EdgeColor', 'none');
                hold on;
                f_err_lo = effect_sizes.cohens_f    - effect_sizes.cohens_f_ci(:,1);
                f_err_hi = effect_sizes.cohens_f_ci(:,2) - effect_sizes.cohens_f;
                errorbar(1:numel(effect_sizes.terms), effect_sizes.cohens_f, f_err_lo, f_err_hi, ...
                    'k', 'LineStyle', 'none', 'LineWidth', 1.5, 'CapSize', 8);
                xticks(1:numel(effect_sizes.terms));
                xticklabels(terms_short);
                ylabel("Cohen's f");
                title("Cohen's f (from R effectsize)");
                ylim([0, max(effect_sizes.cohens_f_ci(:,2)) * 1.2 + 0.01]);
                box off; grid on; grid minor;

                sgtitle('Effect Sizes — Beta Reactive: Group × Visit Mixed Model', 'FontWeight', 'bold');
            end           
        end

        function [betas, effect_sizes, perm_pvals, boot_results] = obsolete_getEMGNormStats_fromR(...
                my_data, n_boot, n_perm, printRes, plotRes)
            %This works but it's too slow, opening R to read and write from
            %MATLAB is too slow and the performance is way better if we
            %just run the code from R.
            %% ============================================================
            %  getEMGNormStats_fromR.m
            %
            %  Calls R from MATLAB to fit:
            %       lmer(data ~ group * visit + (1|subID))
            %  and returns:
            %    - Observed fixed-effect betas (Estimate, SE, df, t, p, Wald CI)
            %    - Cluster-bootstrap betas (mean, SE, percentile CI)
            %    - Observed effect sizes: partial eta^2, partial omega^2, Cohen's f
            %    - Bootstrap effect sizes (percentile CIs from boot dist.)
            %    - Permutation p-values for main effects + interaction (permuco::aovperm)
            %
            %  Expects my_data (MATLAB table) with 4 columns:
            %      data   (numeric)
            %      group  (categorical or string)
            %      visit  (categorical or string)
            %      subID  (categorical or string)
            %
            %  Requirements:
            %    - R installed, Rscript on PATH (or set RSCRIPT_PATH below)
            %    - R packages: lme4, lmerTest, effectsize, boot, permuco
            %
            %  Inputs:
            %    my_data   table with columns {data, group, visit, subID}
            %    n_boot    # bootstrap iterations         (default 1000)
            %    n_perm    # permutations                 (default 5000)
            %    printRes  print results to console       (default true)
            %    plotRes   plot effect sizes with boot CI (default false)
            %
            %  Outputs (struct fields):
            %    betas.term, .estimate, .se, .df, .t_val, .p_val,
            %         .wald_ci, .boot_mean, .boot_se, .boot_ci
            %    effect_sizes.terms,
            %         .eta_sq,    .eta_sq_ci,    .eta_sq_boot,    .eta_sq_boot_ci,
            %         .omega_sq,  .omega_sq_ci,  .omega_sq_boot,  .omega_sq_boot_ci,
            %         .cohens_f,  .cohens_f_ci,  .cohens_f_boot,  .cohens_f_boot_ci
            %    perm_pvals.terms, .table, .p_perm  (raw permuco table preserved)
            %    boot_results.beta_summary, .eff_summary

            if nargin < 2 || isempty(n_boot),   n_boot   = 1000;  end
            if nargin < 3 || isempty(n_perm),   n_perm   = 5000;  end
            if nargin < 4 || isempty(printRes), printRes = true;  end
            if nargin < 5 || isempty(plotRes),  plotRes  = false; end

            %% --- 1. Paths and temp files ---------------------------------
            scriptDir = fileparts(matlab.desktop.editor.getActiveFilename);
            if isempty(scriptDir), scriptDir = pwd; end

            rcodeDir = fullfile(scriptDir, 'RCode');
            if ~isfolder(rcodeDir), mkdir(rcodeDir); end

            r_script_file  = fullfile(rcodeDir,  'run_emgnorm_stats.R');
            tmp_data_file  = fullfile(scriptDir, 'temp_matlab_to_r_data_emgnorm.csv');
            tmp_beta_file  = fullfile(scriptDir, 'temp_r_betas_emgnorm.csv');
            tmp_eff_file   = fullfile(scriptDir, 'temp_r_effects_emgnorm.csv');
            tmp_bootB_file = fullfile(scriptDir, 'temp_r_boot_betas_emgnorm.csv');
            tmp_bootE_file = fullfile(scriptDir, 'temp_r_boot_effects_emgnorm.csv');
            tmp_perm_file  = fullfile(scriptDir, 'temp_r_perm_emgnorm.csv');

            % Cleanup stale outputs (R will refuse to overwrite if locked)
            files_to_clean = {tmp_data_file, tmp_beta_file, tmp_eff_file, ...
                              tmp_bootB_file, tmp_bootE_file, tmp_perm_file};
            for k = 1:numel(files_to_clean)
                if isfile(files_to_clean{k}), delete(files_to_clean{k}); end
            end

            %% --- 2. Write the R script (only once) ----------------------
            if ~isfile(r_script_file)
                r_code = sprintf([ ...
                'suppressPackageStartupMessages({\n' ...
                '  library(lme4)\n' ...
                '  library(lmerTest)\n' ...
                '  library(effectsize)\n' ...
                '  library(boot)\n' ...
                '  library(permuco)\n' ...
                '})\n' ...
                '\n' ...
                'args   <- commandArgs(trailingOnly = TRUE)\n' ...
                'n_boot <- as.integer(args[1])\n' ...
                'n_perm <- as.integer(args[2])\n' ...
                '\n' ...
                'my_data <- read.csv("%s")\n' ...
                'my_data$group <- as.factor(my_data$group)\n' ...
                'my_data$visit <- as.factor(my_data$visit)\n' ...
                'my_data$subID <- as.factor(my_data$subID)\n' ...
                '\n' ...
                '# ====================================================\n' ...
                '#   OBSERVED MODEL\n' ...
                '# ====================================================\n' ...
                'm <- lmer(data ~ group * visit + (1|subID),\n' ...
                '          data = my_data, REML = TRUE)\n' ...
                '\n' ...
                '# ---- Observed fixed-effect betas (lmerTest summary) ----\n' ...
                'coef_tbl <- as.data.frame(summary(m)$coefficients)\n' ...
                'coef_tbl$Term <- rownames(coef_tbl)\n' ...
                'rownames(coef_tbl) <- NULL\n' ...
                'names(coef_tbl) <- c("Estimate","SE","df","t_value","p_value","Term")\n' ...
                'coef_tbl <- coef_tbl[, c("Term","Estimate","SE","df","t_value","p_value")]\n' ...
                '\n' ...
                'ci_wald <- as.data.frame(confint(m, method = "Wald"))\n' ...
                'ci_wald$Term <- rownames(ci_wald)\n' ...
                'ci_wald <- ci_wald[ci_wald$Term %%in%% coef_tbl$Term, ]\n' ...
                'names(ci_wald) <- c("CI_low","CI_high","Term")\n' ...
                'beta_obs <- merge(coef_tbl, ci_wald, by = "Term", sort = FALSE)\n' ...
                'beta_obs <- beta_obs[match(coef_tbl$Term, beta_obs$Term), ]\n' ...
                'write.csv(beta_obs, "%s", row.names = FALSE)\n' ...
                '\n' ...
                '# ---- Observed effect sizes ----\n' ...
                'eta_obs  <- as.data.frame(eta_squared(m))\n' ...
                'omg_obs  <- as.data.frame(omega_squared(m))\n' ...
                'cohf_obs <- as.data.frame(cohens_f(m))\n' ...
                '\n' ...
                'eff_obs <- data.frame(\n' ...
                '  Term             = eta_obs$Parameter,\n' ...
                '  Eta2_partial     = eta_obs$Eta2_partial,\n' ...
                '  Eta2_CI_low      = eta_obs$CI_low,\n' ...
                '  Eta2_CI_high     = eta_obs$CI_high,\n' ...
                '  Omega2_partial   = omg_obs$Omega2_partial,\n' ...
                '  Omega2_CI_low    = omg_obs$CI_low,\n' ...
                '  Omega2_CI_high   = omg_obs$CI_high,\n' ...
                '  Cohens_f         = cohf_obs$Cohens_f,\n' ...
                '  Cohens_f_CI_low  = cohf_obs$CI_low,\n' ...
                '  Cohens_f_CI_high = cohf_obs$CI_high\n' ...
                ')\n' ...
                'write.csv(eff_obs, "%s", row.names = FALSE)\n' ...
                '\n' ...
                '# ====================================================\n' ...
                '#   CLUSTER BOOTSTRAP (resample subjects)\n' ...
                '# ====================================================\n' ...
                'subjects   <- as.character(unique(my_data$subID))\n' ...
                'n_subj     <- length(subjects)\n' ...
                'beta_names <- beta_obs$Term\n' ...
                'eff_names  <- eff_obs$Term\n' ...
                'n_b        <- length(beta_names)\n' ...
                'n_e        <- length(eff_names)\n' ...
                '\n' ...
                'boot_stat <- function(d, i) {\n' ...
                '  drawn <- subjects[i]\n' ...
                '  parts <- vector("list", length(drawn))\n' ...
                '  for (k in seq_along(drawn)) {\n' ...
                '    sub <- my_data[my_data$subID == drawn[k], ]\n' ...
                '    # Relabel duplicates as independent clusters for lmer\n' ...
                '    sub$subID <- paste0(as.character(drawn[k]), "_b", k)\n' ...
                '    parts[[k]] <- sub\n' ...
                '  }\n' ...
                '  bd <- do.call(rbind, parts)\n' ...
                '  bd$subID <- as.factor(bd$subID)\n' ...
                '  bd$group <- as.factor(bd$group)\n' ...
                '  bd$visit <- as.factor(bd$visit)\n' ...
                '\n' ...
                '  mb <- tryCatch(\n' ...
                '    suppressMessages(suppressWarnings(\n' ...
                '      lmer(data ~ group * visit + (1|subID), data = bd, REML = TRUE)\n' ...
                '    )),\n' ...
                '    error = function(e) NULL\n' ...
                '  )\n' ...
                '  if (is.null(mb)) return(rep(NA_real_, n_b + 3 * n_e))\n' ...
                '\n' ...
                '  bvec <- fixef(mb)\n' ...
                '  # Make sure ordering matches observed model (handles missing levels)\n' ...
                '  bvec <- bvec[beta_names]\n' ...
                '\n' ...
                '  etab <- tryCatch(eta_squared(mb)$Eta2_partial,\n' ...
                '                   error = function(e) rep(NA_real_, n_e))\n' ...
                '  omgb <- tryCatch(omega_squared(mb)$Omega2_partial,\n' ...
                '                   error = function(e) rep(NA_real_, n_e))\n' ...
                '  cfb  <- tryCatch(cohens_f(mb)$Cohens_f,\n' ...
                '                   error = function(e) rep(NA_real_, n_e))\n' ...
                '\n' ...
                '  if (length(etab) != n_e) etab <- rep(NA_real_, n_e)\n' ...
                '  if (length(omgb) != n_e) omgb <- rep(NA_real_, n_e)\n' ...
                '  if (length(cfb)  != n_e) cfb  <- rep(NA_real_, n_e)\n' ...
                '\n' ...
                '  c(bvec, etab, omgb, cfb)\n' ...
                '}\n' ...
                '\n' ...
                'set.seed(42)\n' ...
                'cat(sprintf("Running %%d cluster-bootstrap iterations on %%d subjects...\\n",\n' ...
                '            n_boot, n_subj))\n' ...
                'boot_obj <- boot(data      = data.frame(idx = seq_len(n_subj)),\n' ...
                '                 statistic = boot_stat,\n' ...
                '                 R         = n_boot)\n' ...
                '\n' ...
                'n_failed <- sum(apply(boot_obj$t, 1, function(r) all(is.na(r))))\n' ...
                'if (n_failed > 0)\n' ...
                '  cat(sprintf("WARNING: %%d / %%d bootstrap iterations failed (singular/convergence).\\n",\n' ...
                '              n_failed, n_boot))\n' ...
                '\n' ...
                '# ---- Bootstrap betas summary ----\n' ...
                'boot_betas <- boot_obj$t[, 1:n_b, drop = FALSE]\n' ...
                'colnames(boot_betas) <- beta_names\n' ...
                'beta_boot_summary <- data.frame(\n' ...
                '  Term         = beta_names,\n' ...
                '  Boot_mean    = apply(boot_betas, 2, mean,     na.rm = TRUE),\n' ...
                '  Boot_SE      = apply(boot_betas, 2, sd,       na.rm = TRUE),\n' ...
                '  Boot_CI_low  = apply(boot_betas, 2, quantile, probs = 0.025, na.rm = TRUE),\n' ...
                '  Boot_CI_high = apply(boot_betas, 2, quantile, probs = 0.975, na.rm = TRUE)\n' ...
                ')\n' ...
                'write.csv(beta_boot_summary, "%s", row.names = FALSE)\n' ...
                '\n' ...
                '# ---- Bootstrap effect-size summaries ----\n' ...
                'idx_eta <- (n_b + 1)         : (n_b + n_e)\n' ...
                'idx_omg <- (n_b + n_e + 1)   : (n_b + 2 * n_e)\n' ...
                'idx_cf  <- (n_b + 2*n_e + 1) : (n_b + 3 * n_e)\n' ...
                '\n' ...
                'boot_eta <- boot_obj$t[, idx_eta, drop = FALSE]\n' ...
                'boot_omg <- boot_obj$t[, idx_omg, drop = FALSE]\n' ...
                'boot_cf  <- boot_obj$t[, idx_cf,  drop = FALSE]\n' ...
                '\n' ...
                'eff_boot_summary <- data.frame(\n' ...
                '  Term                  = eff_names,\n' ...
                '  Eta2_boot_mean        = apply(boot_eta, 2, mean,     na.rm = TRUE),\n' ...
                '  Eta2_boot_CI_low      = apply(boot_eta, 2, quantile, probs = 0.025, na.rm = TRUE),\n' ...
                '  Eta2_boot_CI_high     = apply(boot_eta, 2, quantile, probs = 0.975, na.rm = TRUE),\n' ...
                '  Omega2_boot_mean      = apply(boot_omg, 2, mean,     na.rm = TRUE),\n' ...
                '  Omega2_boot_CI_low    = apply(boot_omg, 2, quantile, probs = 0.025, na.rm = TRUE),\n' ...
                '  Omega2_boot_CI_high   = apply(boot_omg, 2, quantile, probs = 0.975, na.rm = TRUE),\n' ...
                '  Cohens_f_boot_mean    = apply(boot_cf,  2, mean,     na.rm = TRUE),\n' ...
                '  Cohens_f_boot_CI_low  = apply(boot_cf,  2, quantile, probs = 0.025, na.rm = TRUE),\n' ...
                '  Cohens_f_boot_CI_high = apply(boot_cf,  2, quantile, probs = 0.975, na.rm = TRUE)\n' ...
                ')\n' ...
                'write.csv(eff_boot_summary, "%s", row.names = FALSE)\n' ...
                '\n' ...
                '# ====================================================\n' ...
                '#   PERMUTATION TESTING (permuco)\n' ...
                '# ====================================================\n' ...
                '# NOTE: Error(subID/visit) assumes group is BETWEEN-subject\n' ...
                '#       and visit is WITHIN-subject. Adjust the Error() term\n' ...
                '#       if your design is fully within or fully between.\n' ...
                'cat(sprintf("Running %%d permutations...\\n", n_perm))\n' ...
                'perm_mod <- aovperm(data ~ group * visit + Error(subID/visit),\n' ...
                '                    data = my_data, np = n_perm)\n' ...
                '\n' ...
                'perm_tbl <- as.data.frame(perm_mod$table)\n' ...
                'perm_tbl$Term <- rownames(perm_mod$table)\n' ...
                'rownames(perm_tbl) <- NULL\n' ...
                '# Move Term column first\n' ...
                'perm_tbl <- perm_tbl[, c("Term", setdiff(names(perm_tbl), "Term"))]\n' ...
                'write.csv(perm_tbl, "%s", row.names = FALSE)\n' ...
                '\n' ...
                'cat("R_DONE\\n")\n' ...
                ], strrep(tmp_data_file,  '\', '/'), ...
                   strrep(tmp_beta_file,  '\', '/'), ...
                   strrep(tmp_eff_file,   '\', '/'), ...
                   strrep(tmp_bootB_file, '\', '/'), ...
                   strrep(tmp_bootE_file, '\', '/'), ...
                   strrep(tmp_perm_file,  '\', '/'));

                fid = fopen(r_script_file, 'w');
                fprintf(fid, '%s', r_code);
                fclose(fid);
            end

            %% --- 3. Write data CSV --------------------------------------
            writetable(my_data, tmp_data_file);

            %% --- 4. Run R script ----------------------------------------
            % Set this to the full path of Rscript on your system if not on PATH.
            % e.g. '/usr/local/bin/Rscript' (mac/linux) or
            %      'C:\Program Files\R\R-4.3.2\bin\Rscript.exe' (win)
            RSCRIPT_PATH = '/usr/local/bin/Rscript';

            cmd = sprintf('"%s" "%s" %d %d', ...
                          RSCRIPT_PATH, r_script_file, n_boot, n_perm);

            fprintf('Running R: lmer + bootstrap (%d) + permutation (%d)...\n', ...
                    n_boot, n_perm);
            [status, output] = system(cmd);

            if status ~= 0
                error(['R call failed (exit code %d).\n' ...
                       'R output:\n%s\n\n' ...
                       'Check that:\n' ...
                       '  1. Rscript is on PATH or RSCRIPT_PATH is correct\n' ...
                       '  2. R packages are installed:\n' ...
                       '     install.packages(c("lme4","lmerTest","effectsize","boot","permuco"))\n'], ...
                       status, output);
            end

            if ~contains(output, 'R_DONE')
                warning('R script may not have completed. R output:\n%s', output);
            end
            % Print any warnings R emitted (e.g. failed bootstrap counts)
            if printRes && contains(output, 'WARNING')
                fprintf('%s\n', output);
            end

            %% --- 5. Read R outputs back ---------------------------------
            for f = {tmp_beta_file, tmp_eff_file, tmp_bootB_file, ...
                     tmp_bootE_file, tmp_perm_file}
                if ~isfile(f{1})
                    error('Missing R output file: %s\n\nR output was:\n%s', f{1}, output);
                end
            end

            beta_obs_tbl  = readtable(tmp_beta_file);
            eff_obs_tbl   = readtable(tmp_eff_file);
            beta_boot_tbl = readtable(tmp_bootB_file);
            eff_boot_tbl  = readtable(tmp_bootE_file);
            perm_tbl      = readtable(tmp_perm_file);

            %% --- 6. Pack outputs ----------------------------------------

            % --- Betas: observed + bootstrap ---
            betas.term      = beta_obs_tbl.Term;
            betas.estimate  = beta_obs_tbl.Estimate;
            betas.se        = beta_obs_tbl.SE;
            betas.df        = beta_obs_tbl.df;
            betas.t_val     = beta_obs_tbl.t_value;
            betas.p_val     = beta_obs_tbl.p_value;
            betas.wald_ci   = [beta_obs_tbl.CI_low,  beta_obs_tbl.CI_high];
            betas.boot_mean = beta_boot_tbl.Boot_mean;
            betas.boot_se   = beta_boot_tbl.Boot_SE;
            betas.boot_ci   = [beta_boot_tbl.Boot_CI_low, beta_boot_tbl.Boot_CI_high];

            % --- Effect sizes: observed (analytic CI) + bootstrap CI ---
            effect_sizes.terms             = eff_obs_tbl.Term;
            effect_sizes.eta_sq            = eff_obs_tbl.Eta2_partial;
            effect_sizes.eta_sq_ci         = [eff_obs_tbl.Eta2_CI_low,    eff_obs_tbl.Eta2_CI_high];
            effect_sizes.omega_sq          = eff_obs_tbl.Omega2_partial;
            effect_sizes.omega_sq_ci       = [eff_obs_tbl.Omega2_CI_low,  eff_obs_tbl.Omega2_CI_high];
            effect_sizes.cohens_f          = eff_obs_tbl.Cohens_f;
            effect_sizes.cohens_f_ci       = [eff_obs_tbl.Cohens_f_CI_low,eff_obs_tbl.Cohens_f_CI_high];

            effect_sizes.eta_sq_boot       = eff_boot_tbl.Eta2_boot_mean;
            effect_sizes.eta_sq_boot_ci    = [eff_boot_tbl.Eta2_boot_CI_low,    eff_boot_tbl.Eta2_boot_CI_high];
            effect_sizes.omega_sq_boot     = eff_boot_tbl.Omega2_boot_mean;
            effect_sizes.omega_sq_boot_ci  = [eff_boot_tbl.Omega2_boot_CI_low,  eff_boot_tbl.Omega2_boot_CI_high];
            effect_sizes.cohens_f_boot     = eff_boot_tbl.Cohens_f_boot_mean;
            effect_sizes.cohens_f_boot_ci  = [eff_boot_tbl.Cohens_f_boot_CI_low,eff_boot_tbl.Cohens_f_boot_CI_high];

            % --- Permutation p-values (full table preserved) ---
            perm_pvals.terms = perm_tbl.Term;
            perm_pvals.table = perm_tbl;

            % Try to pull the resampled-p column (column name varies by permuco version)
            vn   = perm_tbl.Properties.VariableNames;
            cand = vn(contains(lower(vn), 'resampled') | contains(lower(vn), 'permutation_p'));
            if ~isempty(cand)
                perm_pvals.p_perm = perm_tbl.(cand{1});
            else
                perm_pvals.p_perm = NaN(height(perm_tbl), 1);
                warning(['Could not auto-detect permutation p-value column. ' ...
                         'Inspect perm_pvals.table directly. Columns: %s'], strjoin(vn, ', '));
            end

            % --- Raw bootstrap summaries (for further plotting/stats) ---
            boot_results.beta_summary = beta_boot_tbl;
            boot_results.eff_summary  = eff_boot_tbl;

            %% --- 7. Display ---------------------------------------------
            if printRes
                fprintf('\n=== Observed Fixed Effects (lmer + lmerTest) ===\n');
                fprintf('%-22s  %9s  %7s  %9s  %7s  %8s  %10s  %10s\n', ...
                    'Term','Estimate','SE','df','t','p','WaldLo','WaldHi');
                fprintf('%s\n', repmat('-',1,98));
                for i = 1:numel(betas.term)
                    fprintf('%-22s  %9.4f  %7.4f  %9.2f  %7.3f  %8.4f  %10.4f  %10.4f\n', ...
                        betas.term{i}, betas.estimate(i), betas.se(i), betas.df(i), ...
                        betas.t_val(i),   betas.p_val(i), ...
                        betas.wald_ci(i,1), betas.wald_ci(i,2));
                end

                fprintf('\n=== Bootstrap Beta Summary (%d iters) ===\n', n_boot);
                fprintf('%-22s  %10s  %10s  %10s  %10s\n', ...
                        'Term','BootMean','BootSE','BootLo','BootHi');
                fprintf('%s\n', repmat('-',1,75));
                for i = 1:numel(betas.term)
                    fprintf('%-22s  %10.4f  %10.4f  %10.4f  %10.4f\n', ...
                        betas.term{i}, betas.boot_mean(i), betas.boot_se(i), ...
                        betas.boot_ci(i,1), betas.boot_ci(i,2));
                end

                fprintf('\n=== Observed Effect Sizes ===\n');
                fprintf('%-18s  %8s  %8s  %10s\n','Term','eta2_p','omega2_p','Cohens_f');
                fprintf('%s\n', repmat('-',1,52));
                for i = 1:numel(effect_sizes.terms)
                    fprintf('%-18s  %8.4f  %8.4f  %10.4f\n', ...
                        effect_sizes.terms{i}, ...
                        effect_sizes.eta_sq(i), ...
                        effect_sizes.omega_sq(i), ...
                        effect_sizes.cohens_f(i));
                end

                fprintf('\n=== Bootstrap Effect-Size 95%% CIs ===\n');
                fprintf('%-18s  %18s  %18s  %18s\n', ...
                        'Term','eta2 [lo, hi]','omega2 [lo, hi]','f [lo, hi]');
                fprintf('%s\n', repmat('-',1,80));
                for i = 1:numel(effect_sizes.terms)
                    fprintf('%-18s  [%6.3f,%6.3f]  [%6.3f,%6.3f]  [%6.3f,%6.3f]\n', ...
                        effect_sizes.terms{i}, ...
                        effect_sizes.eta_sq_boot_ci(i,1),    effect_sizes.eta_sq_boot_ci(i,2), ...
                        effect_sizes.omega_sq_boot_ci(i,1),  effect_sizes.omega_sq_boot_ci(i,2), ...
                        effect_sizes.cohens_f_boot_ci(i,1),  effect_sizes.cohens_f_boot_ci(i,2));
                end

                fprintf('\n=== Permutation Results (permuco::aovperm, %d perms) ===\n', n_perm);
                disp(perm_tbl);
            end

            %% --- 8. Plot (optional) -------------------------------------
            if plotRes
                figure('Color','w');
                tiledlayout(1, 3, 'TileSpacing','compact','Padding','compact');
                terms_short = strrep(effect_sizes.terms, ':', ' \times ');

                % --- eta^2 ---
                nexttile;
                bar(effect_sizes.eta_sq, 'FaceColor',[0.35 0.60 0.85], 'EdgeColor','none'); hold on;
                lo = effect_sizes.eta_sq    - effect_sizes.eta_sq_boot_ci(:,1);
                hi = effect_sizes.eta_sq_boot_ci(:,2) - effect_sizes.eta_sq;
                errorbar(1:numel(terms_short), effect_sizes.eta_sq, lo, hi, ...
                    'k','LineStyle','none','LineWidth',1.5,'CapSize',8);
                xticks(1:numel(terms_short)); xticklabels(terms_short);
                ylabel('Partial \eta^2'); title('Partial \eta^2 (bootstrap CI)');
                ylim([0, max(effect_sizes.eta_sq_boot_ci(:,2))*1.2 + 0.01]);
                box off; grid on; grid minor;

                % --- omega^2 ---
                nexttile;
                bar(effect_sizes.omega_sq, 'FaceColor',[0.50 0.75 0.50], 'EdgeColor','none'); hold on;
                lo = effect_sizes.omega_sq - effect_sizes.omega_sq_boot_ci(:,1);
                hi = effect_sizes.omega_sq_boot_ci(:,2) - effect_sizes.omega_sq;
                errorbar(1:numel(terms_short), effect_sizes.omega_sq, lo, hi, ...
                    'k','LineStyle','none','LineWidth',1.5,'CapSize',8);
                xticks(1:numel(terms_short)); xticklabels(terms_short);
                ylabel('Partial \omega^2'); title('Partial \omega^2 (bootstrap CI)');
                ylim([min(0, min(effect_sizes.omega_sq_boot_ci(:,1))*1.2), ...
                      max(effect_sizes.omega_sq_boot_ci(:,2))*1.2 + 0.01]);
                box off; grid on; grid minor;

                % --- Cohen's f ---
                nexttile;
                bar(effect_sizes.cohens_f, 'FaceColor',[0.95 0.55 0.35], 'EdgeColor','none'); hold on;
                lo = effect_sizes.cohens_f - effect_sizes.cohens_f_boot_ci(:,1);
                hi = effect_sizes.cohens_f_boot_ci(:,2) - effect_sizes.cohens_f;
                errorbar(1:numel(terms_short), effect_sizes.cohens_f, lo, hi, ...
                    'k','LineStyle','none','LineWidth',1.5,'CapSize',8);
                xticks(1:numel(terms_short)); xticklabels(terms_short);
                ylabel("Cohen's f"); title("Cohen's f (bootstrap CI)");
                ylim([0, max(effect_sizes.cohens_f_boot_ci(:,2))*1.2 + 0.01]);
                box off; grid on; grid minor;

                sgtitle('Effect sizes — data ~ group * visit + (1|subID)', 'FontWeight','bold');
            end
        end
        
    end
end