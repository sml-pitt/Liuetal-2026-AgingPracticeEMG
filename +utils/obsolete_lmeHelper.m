classdef obsolete_lmeHelper
%LMEHELPER Summary of this function goes here
% 
% [OUTPUTARGS] = LMEHELPER(INPUTARGS) Explain usage here
% 
% Examples: 
% 
% Provide sample usage code here
% 
% See also: List related files here

% $Author: Shuqi Liu & Claude$	$Date: 2026/01/21 14:55:03 $	$Revision: 0.1 $

    methods(Static)

        function [f,p_homos, normTestResidual,normTestRandEff] = checkAssumptions(lme, sgTitleSuffix, saveResAndFigure, savePath, groupVars, contPredictorNames)
            %Check LME assumptions, will generate 1) resdiaul vs fitted to
            %evaluate homoscedasticity (expect randomly scatter around 0 with no pattern as fitted value changes,
            %2) residual QQ plot and 3) histogram residual to test residual normality (expect normally distributed around 0), 
            %4) QQ plot and histrogram of the random effect (expect
            %normally distributed around)
            %and 4) a new set of residual plots by groups to see if certain group has
            %differential contributions to the residual (expect all to be
            %similar)
            %Inputs: 
            %   - lme: the linear mixed effect model object
            %   - sgTitleSuffix: string of the super plot title suffix
            %   - saveResAndFigure : boolean, whether or not to save
            %       results
            %   - savePath: file path including direcotry and file name prefix to save the
            %       results
            %   - groupVar: string of the variable name (column header)
            %       that we want to ue to group the residuals to see if
            %       certain factors contribute more to the residuals.
            %
            %Outputs:
            %   - f: figure handle
            %   - p_homos: homoscetasticity test result p
            %   - normTestResidual: struct with normality test stats and p
            %       of the residuals 
            %   - normTestRandEff: struct with normality test stats and p
            %       of the random effect estimations
            %
            %Author: ChatGPT and Claude
            
            if nargin < 5
                groupVars = {};
            end
            
            % Extract residuals and fitted values
            resid = residuals(lme);
            fittedval = fitted(lme);
            f = figure('units','normalized','outerposition',[0 0 1 1]);
            
            % 1. Residuals vs Fitted with loess smooth
            % Breush-Pagan, Koenker specification test, a more robust to
            % normality test of homoscedasticity
            p_homos = TestHet(resid, lme.Variables{:,contPredictorNames}, '-BPK');
            subplot(2, 3, 1);
            scatter(fittedval, resid, 20, 'filled', 'MarkerFaceAlpha', 0.3);
            hold on;
            yline(0, 'r--', 'LineWidth', 2);
%             % Add smooth to see variance pattern
%             [f, gof] = fit(fittedval, abs(resid), 'smoothingspline');
%             plot(f, 'k-', 'LineWidth', 2);
            xlabel('Fitted Values');
            ylabel('Residuals');
            title(sprintf('Residuals vs Fitted (Breush-Pagan residVsContinuousVar, p=%.2f)',p_homos));
            legend('Residuals', 'Zero', 'Location', 'best');
            grid on;
            axis square

            normTestResidual = struct();
            [normTestResidual.hn_sw,normTestResidual.p_sw, normTestResidual.h_ks, normTestResidual.p_ks] = utils.normalityTestWithFig(resid, ...
                sprintf('Residual (Kurt=%.2f)', kurtosis(resid)), subplot(2,3,2), subplot(2,3,3));
            
            [b, ~] = randomEffects(lme);
            normTestRandEff = struct();
            if ~isempty(b) %if there is no random effect, skip
                [normTestRandEff.hn_sw,normTestRandEff.p_sw, normTestRandEff.h_ks, normTestRandEff.p_ks] = utils.normalityTestWithFig(b, ...
                    sprintf('RandomEffect (Kurt=%.2f)', kurtosis(b)), subplot(2,3,4), subplot(2,3,5));
            end

            % Visualize relationship between fitted values and outcome
            subplot(2,3,6)
            scatter(fittedval, lme.Variables.(lme.ResponseName), 20, 'filled', 'MarkerFaceAlpha', 0.3);
            hold on;
            plot([min(fittedval), max(fittedval)], [min(fittedval), max(fittedval)], ...
                'r--', 'LineWidth', 2);
            xlabel('Fitted y values');
            ylabel('Observed y values');
            title('Fitted vs Observed - Check for Ceiling/Floor Effects');
            legend({'data','y=x'})
            grid on;
           
            %cook'sD is not bydefault defined in LME object in matlab, so
            %can't check the influential points this way.
            
            sgtitle(['Diagnosis ' sgTitleSuffix],'FontSize', 14, 'FontWeight', 'bold')
            if saveResAndFigure
                saveas(f,[savePath 'resid_diagnosis.fig'])
                saveas(f,[savePath 'resid_diagnosis.png'])
            end
            
            if ~isempty(groupVars)
                % plot residual vs fittede by group, if groupingvar
                % provided
                utils.obsolete_lmeHelper.plotResidualsByGroups(lme, lme.Variables, groupVars, ...
                    'SaveFig', saveResAndFigure, ...        % Save the figure
                    'SavePath', [savePath 'resid_diagnosis_resVsFittedByGrp']);
                %                 'PlotType', 'subplots', ...
    %                 'Alpha', 0.3, ...           % More transparent
    %                 'MarkerSize', 15, ...       % Smaller points
            end
        end
        
        function [acf_values,meanACF,meanAbsACF] = checkAutoCorr(lme, subCol, sessionCol, muscleCol, mdlName)
            %check autocorrelation with 1-leg in the model residuals, check
            %that for each time series (per subject per muscle)
            
            %Input: 
            %   - lme: the linear mixed effect model object
            %   - subCol: string of the column header name of the subject in the data table in the lme object
            %   - sessionCol: string of the column header name of the session in the data table in the lme object
            %   - muscleCol: string of the column header name of the muscle label in the data table in the lme object
            %       - Assume lme.subCol, lme.sessionCol  and lme.muscleCol
            %       is categorical, and that the data in each sub, session
            %       and muscle is a time series that we would expect to
            %       have temporal correlation
            %   - mdlName: string of an identifier of the model, used in
            %       the table display of the auto correaltion values
            
            
            % Extract residuals
            resid = lme.Residuals.Raw;

            subs = unique(lme.Variables.(subCol));
            sessions = unique(lme.Variables.(sessionCol));
            muscles = cellstr(unique(lme.Variables.(muscleCol)));
            m_nameOnly = unique(cellfun(@(S) S(1:end-2), muscles, 'UniformOutput', false));
            %to be extra sure, append 01-12 intervals to make sure they are
            %in order
            acf_values = []; counter = 0;
            for m = 1:numel(m_nameOnly)
                curLabels=cell(12,1);
                for i = 1:12
                    curLabels{i} = sprintf('%s%02d',m_nameOnly{m},i);
                end
                curLabels = categorical(curLabels);
                
                for s = 1:numel(subs)
                    for ses = 1:numel(sessions)
                        %assume categorical, use == directly
                        resid_perM_perSub = resid(lme.Variables.(subCol) == subs(s) & ...
                            lme.Variables.(sessionCol) == sessions(ses) &...
                            ismember(lme.Variables.(muscleCol),curLabels));
%                         lme.Variables(lme.Variables.(subCol) == subs(s) & ...
%                             lme.Variables.(sessionCol) == sessions(ses) &...
%                             ismember(lme.Variables.(muscleCol),curLabels),:)
                        counter = counter + 1;
                        % Calculate ACF at lag 1
                        if length(resid_perM_perSub) > 1
                            acf_values(counter) = corr(resid_perM_perSub(1:end-1), resid_perM_perSub(2:end));
                        elseif length(resid_perM_perSub) == 1
%                             fprintf('\nOnly one data point found for %s %s %s',char(subs(s)),char(sessions(ses)),m_nameOnly{m});
                        else
%                             fprintf('\nNo data found for %s %s %s',char(subs(s)),char(sessions(ses)),m_nameOnly{m});
                        end
                    end
                end
            end
            % Check average autocorrelation
            figure(); boxplot(acf_values);
            meanACF = nanmean(acf_values);
            meanAbsACF = nanmean(abs(acf_values));
            %display the value in a table
            array2table([nanmean(abs(acf_values)),nanmean(acf_values)],'VariableNames',{'mean(abs(autocorr))','mean(autocorr)'},...
            'RowNames',{['Mdl: ' mdlName ' 1-leg auto correlation']})
            % If this is > 0.1-0.2, you have a problem
        end
        
        
        function plotResidualsByGroups(lme, data, group_vars, varargin)
            % plotResidualsByGroups - Plot residuals vs fitted values by group combinations
            %
            % Syntax:
            %   plotResidualsByGroups(lme, data, group_vars)
            %   plotResidualsByGroups(lme, data, group_vars, 'Name', Value)
            %
            % Inputs:
            %   lme        - Fitted linear mixed-effects model from fitlme
            %   data       - Original data table used to fit the model
            %   group_vars - Cell array of grouping variable names (e.g., {'group', 'visitFormatted'})
            %
            % Optional Name-Value Pairs:
            %   'PlotType'    - 'subplots' (separate subplot per group) or 'overlay' (all on one plot)
            %                   (default: 'subplots')
            %   'Alpha'       - Transparency for scatter points (default: 0.4)
            %   'MarkerSize'  - Size of scatter points (default: 20)
            %   'SaveFig'     - Logical, whether to save figure (default: false)
            %   'SavePath'    - String, filename to save (default: 'residuals_by_groups.png')
            %   'FigSize'     - [width, height] in pixels (default: [1600, 1000])
            %
            % Example:
            %   plotResidualsByGroups(lme, data, {'group', 'visitFormatted'});
            %
            % Example with overlay:
            %   plotResidualsByGroups(lme, data, {'group', 'visitFormatted'}, 'PlotType', 'overlay');

                % Parse inputs
                p = inputParser;
                addRequired(p, 'lme');
                addRequired(p, 'data', @istable);
                addRequired(p, 'group_vars', @iscell);
                addParameter(p, 'PlotType', 'subplots', @ischar);
                addParameter(p, 'Alpha', 0.4, @isnumeric);
                addParameter(p, 'MarkerSize', 20, @isnumeric);
                addParameter(p, 'SaveFig', false, @islogical);
                addParameter(p, 'SavePath', 'residuals_by_groups', @ischar);
                addParameter(p, 'FigSize', [1600, 1000], @isnumeric);

                parse(p, lme, data, group_vars, varargin{:});
                opts = p.Results;

                % Get residuals and fitted values
                res = lme.residuals;
                fitted_vals = fitted(lme);

                % Get unique combinations and create labels
                group_data = data(:, group_vars);
                [group_combos, ~, group_idx] = unique(group_data, 'rows');
                n_combos = height(group_combos);

                % Create labels for each combination
                combo_labels = cell(n_combos, 1);
                for i = 1:n_combos
                    label_parts = cell(1, length(group_vars));
                    for j = 1:length(group_vars)
                        val = group_combos.(group_vars{j})(i);

                        % Convert to string
                        if iscategorical(val) || isstring(val) || ischar(val)
                            label_parts{j} = char(val);
                        else
                            label_parts{j} = num2str(val);
                        end
                    end
                    combo_labels{i} = strjoin(label_parts, ' - ');
                end

                % Create plots based on type
                if strcmp(opts.PlotType, 'overlay')
                    utils.obsolete_lmeHelper.createOverlayPlot(res, fitted_vals, group_idx, combo_labels, opts);
                else
                    utils.obsolete_lmeHelper.createSubplots(res, fitted_vals, group_idx, combo_labels, opts, group_vars);
                end
            end

            function createOverlayPlot(res, fitted_vals, group_idx, combo_labels, opts)
                % All groups on one plot with different colors
                fig = figure('Position', [100, 100, opts.FigSize(1), 700]);

                n_combos = length(combo_labels);
                colors = lines(n_combos);

                hold on;
                for i = 1:n_combos
                    idx = group_idx == i;
                    scatter(fitted_vals(idx), res(idx), opts.MarkerSize, colors(i, :), ...
                        'filled', 'MarkerFaceAlpha', opts.Alpha, 'DisplayName', combo_labels{i});
                end

                % Add reference line
                yline(0, 'k--', 'LineWidth', 2, 'DisplayName', 'Zero');

                xlabel('Fitted Values', 'FontSize', 12);
                ylabel('Residuals', 'FontSize', 12);
                title('Residuals vs Fitted Values by Group', 'FontSize', 14, 'FontWeight', 'bold');
                legend('Location', 'best');
                grid on;
                hold off;

                if opts.SaveFig
                    saveas(fig, opts.SavePath,'png');
                    saveas(fig, opts.SavePath, 'fig');
                    fprintf('Saved: %s\n', opts.SavePath);
                end
            end

            function createSubplots(res, fitted_vals, group_idx, combo_labels, opts,groupvars)
                % Separate subplot for each group combination
                n_combos = length(combo_labels);

                % Determine subplot layout
                n_cols = min(3, n_combos);
                n_rows = ceil(n_combos / n_cols);

                fig = figure('Position', [100, 100, opts.FigSize(1), opts.FigSize(2)]);

                for i = 1:n_combos
                    subplot(n_rows, n_cols, i);

                    % Get data for this group
                    idx = group_idx == i;
                    x = fitted_vals(idx);
                    y = res(idx);

                    % Scatter plot
                    scatter(x, y, opts.MarkerSize, 'filled', 'MarkerFaceAlpha', opts.Alpha);
                    hold on;

                    % Add reference line at zero
                    yline(0, 'r--', 'LineWidth', 2);

                    % Add smoothed trend line
                    if length(unique(x)) > 3
                        [sorted_x, sort_idx] = sort(x);
                        sorted_y = y(sort_idx);
                        window_size = max(10, round(length(x) * 0.1));
                        smoothed_y = movmean(sorted_y, window_size);
                        plot(sorted_x, smoothed_y, 'k-', 'LineWidth', 2);
                    end

                    xlabel('Fitted Values');
                    ylabel('Residuals');
                    title(sprintf('%s (n=%d, kurt=%.2f)', combo_labels{i}, sum(idx),kurtosis(y)));
                    grid on;
                    hold off;

                    % Add text with statistics
                    text(0.02, 0.98, sprintf('Mean: %.3f\nSD: %.3f', mean(y), std(y)), ...
                        'Units', 'normalized', 'VerticalAlignment', 'top', ...
                        'FontSize', 9, 'BackgroundColor', 'white');
                end

                sgtitle(['Residuals vs Fitted Values by ' strjoin(groupvars,'x')], ...
                    'FontSize', 14, 'FontWeight', 'bold');

                if opts.SaveFig
                    saveas(fig, opts.SavePath,'png');
                    saveas(fig, opts.SavePath, 'fig');
                    fprintf('Saved: %s\n', opts.SavePath);
                end
            end

        function checkLinearity(data, y_var, x_vars, varargin)
        % checkLinearity - Visualize linearity between outcome and predictors
        %
        % Syntax:
        %   checkLinearity(data, y_var, x_vars)
        %   checkLinearity(data, y_var, x_vars, 'Name', Value)
        %
        % Inputs:
        %   data    - Table containing all variables
        %   y_var   - String, name of outcome variable
        %   x_vars  - Cell array of strings, predictor variable names
        %
        % Optional Name-Value Pairs:
        %   'GroupVars'     - Cell array of grouping variable names (e.g., {'group', 'visit'})
        %   'Alpha'         - Transparency for scatter points (default: 0.4)
        %   'MarkerSize'    - Size of scatter points (default: 15)
        %   'MinPoints'     - Minimum points needed for smoothing (default: 3)
        %   'SaveFigs'      - Logical, whether to save figures (default: false)
        %   'SavePath'      - String, path to save figures (default: pwd)
        %   'FigSize'       - [width, height] in pixels (default: [1400, 800])
        %
        % Example:
        %   checkLinearity(data, 'EarlyAda', {'Reactive', 'Contextual'}, ...
        %       'GroupVars', {'group', 'visitFormatted'});
        %
        % Example with all options:
        %   checkLinearity(data, 'EarlyAda', {'Reactive', 'Contextual'}, ...
        %       'GroupVars', {'group', 'visitFormatted'}, ...
        %       'Alpha', 0.3, ...
        %       'MarkerSize', 20, ...
        %       'SaveFigs', true, ...
        %       'SavePath', './figures');

            % Parse optional inputs
            p = inputParser;
            addRequired(p, 'data', @istable);
            addRequired(p, 'y_var', @ischar);
            addRequired(p, 'x_vars', @iscell);
            addParameter(p, 'GroupVars', {}, @iscell);
            addParameter(p, 'Alpha', 0.4, @isnumeric);
            addParameter(p, 'MarkerSize', 15, @isnumeric);
            addParameter(p, 'MinPoints', 3, @isnumeric);
            addParameter(p, 'SaveFigs', false, @islogical);
            addParameter(p, 'SavePath', pwd, @ischar);
            addParameter(p, 'FigSize', [1400, 800], @isnumeric);
            addParameter(p, 'sgTitleSuffix', pwd, @ischar);
   
            parse(p, data, y_var, x_vars, varargin{:});
            opts = p.Results;

            % Validate variables exist
            utils.obsolete_lmeHelper.validateVariables(data, y_var, x_vars, opts.GroupVars);

            % Get grouping information
            if isempty(opts.GroupVars)
                % No grouping - single plot per x variable
                utils.obsolete_lmeHelper.plotWithoutGrouping(data, y_var, x_vars, opts);
            else
                % With grouping - multiple subplots
                utils.obsolete_lmeHelper.plotWithGrouping(data, y_var, x_vars, opts);
            end
        end

        function plotWithoutGrouping(data, y_var, x_vars, opts)
            % Simple plot without grouping variables
            n_predictors = length(x_vars);
            n_cols = min(3, n_predictors);
            n_rows = ceil(n_predictors / n_cols);

            figure('Position', [100, 100, opts.FigSize(1), opts.FigSize(2)]);

            for i = 1:n_predictors
                subplot(n_rows, n_cols, i);

                x = data.(x_vars{i});
                y = data.(y_var);

                % Remove NaN values
                valid = ~isnan(x) & ~isnan(y);
                x = x(valid);
                y = y(valid);

                utils.obsolete_lmeHelper.plotLinearityPanel(x, y, x_vars{i}, y_var, '', opts);
            end

            if ~isempty(opts.sgTitleSuffix)
                sgtitle(sprintf('Linearity Check: %s %s', y_var, opts.sgTitleSuffix), 'FontSize', 14, 'FontWeight', 'bold');
            else
                sgtitle(sprintf('Linearity Check: %s', y_var), 'FontSize', 14, 'FontWeight', 'bold');
            end
            if opts.SaveFigs
                filename = [opts.SavePath, sprintf('linearity_%s_overall.png', y_var)];
                saveas(gcf, filename);
                filename = [opts.SavePath, sprintf('linearity_%s_overall.fig', y_var)];
                saveas(gcf, filename);
                fprintf('Saved: %s\n', filename);
            end
        end

        function plotWithGrouping(data, y_var, x_vars, opts)
            % Plot with grouping variables (e.g., group x visit)

            % Get unique combinations of grouping variables
            group_data = data(:, opts.GroupVars);
            [unique_combos, ~, combo_idx] = unique(group_data, 'rows');
            n_combos = size(unique_combos, 1);

            % Determine subplot layout
            n_cols = min(4, n_combos);
            n_rows = ceil(n_combos / n_cols);

            % Create one figure per x variable
            for x_idx = 1:length(x_vars)
                x_var = x_vars{x_idx};

                figure('Position', [100, 100, opts.FigSize(1), opts.FigSize(2)]);

                for combo = 1:n_combos
                    subplot(n_rows, n_cols, combo);

                    % Filter data for this combination
                    idx = combo_idx == combo;
                    x = data.(x_var)(idx);
                    y = data.(y_var)(idx);

                    % Remove NaN values
                    valid = ~isnan(x) & ~isnan(y);
                    x = x(valid);
                    y = y(valid);

                    % Create subplot title from group combination
                    title_parts = cell(1, length(opts.GroupVars));
                    for g = 1:length(opts.GroupVars)
                        val = unique_combos.(opts.GroupVars{g})(combo);
                        % Convert to string, handling different data types
                        if iscategorical(val) || isstring(val) || ischar(val)
                            title_parts{g} = char(val);
                        else
                            title_parts{g} = num2str(val);
                        end
                    end
                    combo_title = strjoin(title_parts, ' - ');

                    utils.obsolete_lmeHelper.plotLinearityPanel(x, y, x_var, y_var, combo_title, opts);
                end

                if ~isempty(opts.sgTitleSuffix)
                    sgtitle(sprintf('Linearity Check: %s vs %s (%s)', y_var, x_var,opts.sgTitleSuffix), ...
                        'FontSize', 14, 'FontWeight', 'bold');
                else
                    sgtitle(sprintf('Linearity Check: %s vs %s', y_var, x_var), ...
                        'FontSize', 14, 'FontWeight', 'bold');
                end

                if opts.SaveFigs
                    filename = [opts.SavePath, sprintf('linearity_%s_vs_%s.png', y_var, x_var)];
                    saveas(gcf, filename);
                    filename = [opts.SavePath, sprintf('linearity_%s_vs_%s.fig', y_var, x_var)];                     
                    saveas(gcf, filename);
                    fprintf('Saved: %s\n', filename);
                end
            end
        end

        function plotLinearityPanel(x, y, x_label, y_label, panel_title, opts)
            % Plot a single panel with scatter, linear fit, and smoothed fit

            if isempty(x) || isempty(y)
                text(0.5, 0.5, 'No data', 'HorizontalAlignment', 'center');
                title(panel_title);
                return;
            end

            % Scatter plot
            scatter(x, y, opts.MarkerSize, 'filled', 'MarkerFaceAlpha', opts.Alpha);
            hold on;

            % Linear fit
            if length(unique(x)) > 1
                p = polyfit(x, y, 1); %find the best least-squares linear fit between x and y
                x_fit = linspace(min(x), max(x), 100);
                y_fit = polyval(p, x_fit);
                plot(x_fit, y_fit, 'r-', 'LineWidth', 2, 'DisplayName', 'Linear fit');

                % Calculate R-squared
                y_pred = polyval(p, x);
                ss_res = sum((y - y_pred).^2);
                ss_tot = sum((y - mean(y)).^2);
                r_squared = 1 - (ss_res / ss_tot);

                % Add smoothed fit if enough unique points
                if length(unique(x)) >= opts.MinPoints
                    try
                        [f, ~] = fit(x, y, 'smoothingspline');
                        plot(f, 'k--', 'LineWidth', 1.5);
                        legend('Data', 'Linear fit', 'Smoothed', 'Location', 'best');
                    catch
                        legend('Data', 'Linear fit', 'Location', 'best');
                    end
                else
                    legend('Data', 'Linear fit', 'Location', 'best');
                end

                % Add R² to title
                if ~isempty(panel_title)
                    title(sprintf('%s (R² = %.3f)', panel_title, r_squared));
                else
                    title(sprintf('R² = %.3f', r_squared));
                end
            else
                title(panel_title);
            end

            xlabel(x_label);
            ylabel(y_label);
            grid on;
            hold off;
        end
        
        function [slopes,fs]= plot3WaySlopesWithPairwise(lme, data, contVarNames, C1name, C2name)
            % Automatically computes and plots simple slopes for X1 and X2
            % across C1 x C2 combinations in a linear mixed-effects model
            %
            % Inputs:
            %   lme      - fitted linear mixed-effects model
            %   data     - table containing C1, C2, and Participant columns
            %   X1name   - string, name of first continuous predictor (centered)
            %   X2name   - string, name of second continuous predictor (centered)
            %
            % Outputs:
            %   slopesX1 - table with C1, C2, slope, CI_lower, CI_upper, pValue
            %   slopesX2 - same for X2
            C1levels = categories(data.(C1name));
            C2levels = categories(data.(C2name));
            coefNames = lme.CoefficientNames;
            b = fixedEffects(lme);
            ci = coefCI(lme);

            %% Compute slopes and p-values for slope=0
            %define the function handle
            computeSlope = @(varName, c1, c2) utils.obsolete_lmeHelper.computeSimpleSlope(lme, b, ci, coefNames, varName, char(c1), char(c2), C1name, C2name);
            
            slopes = cell(1,numel(contVarNames));
            for k = 1:numel(contVarNames)   
                currSlopes = table();
                for i = 1:numel(C1levels)
                    for j = 1:numel(C2levels)
                        [slope, ciL, ciU, p] = computeSlope(contVarNames{k}, C1levels(i), C2levels(j));
                        currSlopes = [currSlopes; table(C1levels(i), C2levels(j), slope, ciL, ciU, p)];
                    end
                end
                currSlopes.Properties.VariableNames = {'C1','C2','Slope','CI_Lower','CI_Upper','pValue'};
                slopes{k}.slope = currSlopes;
            end
            
            %% Pairwise comparisons
            for k  = 1:numel(contVarNames) 
                [slopes{k}.PairwiseP,slopes{k}.PairwiseContrast] = utils.obsolete_lmeHelper.pairwiseSlopeTest(lme, coefNames, b, ci, contVarNames{k}, C1levels, C2levels, C1name, C2name);
            end

            %% Plot simple slopes with significance from slope=0
            for k  = 1:numel(contVarNames) 
                fs(k) = utils.obsolete_lmeHelper.plotSlopes(slopes{k}.slope, contVarNames{k}, C1name, C2name);
            end
        end

            %% ----------------- Helper functions -----------------

        function [slope, ciL, ciU, p] = computeSimpleSlope(lme, b, ci, coefNames, contVarName, c1, c2, c1VarName, c2VarName)
            L = zeros(1, length(coefNames));
            idx_main = strcmp(coefNames,contVarName);
%             idx_C1   = strcmp(coefNames,[c1VarName '_' c1 ':' contVarName]);
%             idx_C2   = strcmp(coefNames,[c2VarName '_' c2 ':' contVarName]);
%             idx_3way = strcmp(coefNames,[c1VarName '_' c1 ':' c2VarName '_' c2 ':' contVarName]);
            idx_C1 = ismember(coefNames, utils.obsolete_lmeHelper.build2wayContrast(c1VarName, c1, contVarName,[]));                    
            idx_C2 = ismember(coefNames, utils.obsolete_lmeHelper.build2wayContrast(c2VarName, c2, contVarName,[]));        
            idx_3way = ismember(coefNames, utils.obsolete_lmeHelper.build3wayContrast(c1VarName, c1, c2VarName, c2, contVarName));
            L([idx_main | idx_C1 | idx_C2 | idx_3way]) = 1;
            slope = sum(b(logical(L)));
            ciL = sum(ci(logical(L),1)); %not sure if I trust this.
            ciU = sum(ci(logical(L),2));
            fprintf('Compute simple slope for: %s.\n',strjoin(coefNames(logical(L)),'+'));
            p = coefTest(lme, L);
        end

        function [PairwiseP,pairwiseContr] = pairwiseSlopeTest(lme, coefNames, b, ci, varName, C1levels, C2levels,c1VarName,c2VarName)
            %get the coef test of each contrast vs the other, do all of
            %them,  I can proabbly skip a few, only care about same row or
            %same column
            n = numel(C1levels)*numel(C2levels);
            PairwiseP = nan(n);
            pairwiseContr = {};
            % Compute contrast vectors for all slopes
            Lmat = zeros(n,length(coefNames));
            count = 0;
            for i = 1:numel(C1levels)
                for j = 1:numel(C2levels)
                    count = count+1;
                    idx_main = strcmp(coefNames,varName);
                    %TODO: var name order is weird
%                     idx_C1   = strcmp(coefNames,[c1VarName '_' char(C1levels(i)) ':' varName]) | strcmp(coefNames,[varName ':' c1VarName '_' char(C1levels(i))]);
%                     idx_C2   = strcmp(coefNames,[c2VarName '_' char(C2levels(j)) ':' varName]);
%                     idx_3way = strcmp(coefNames,[c1VarName '_' char(C1levels(i)) ':' c2VarName '_' char(C2levels(j)) ':' varName]) | ...
%                         strcmp(coefNames,[c1VarName '_' char(C1levels(i)) ':' varName ':' c2VarName '_' char(C2levels(j))]) | ...
%                         strcmp(coefNames,[c2VarName '_' char(C2levels(j)) ':' varName ':' c1VarName '_' char(C1levels(i))]);
                    idx_C1 = ismember(coefNames, utils.obsolete_lmeHelper.build2wayContrast(c1VarName, C1levels{i}, varName,[]));                    
                    idx_C2 = ismember(coefNames, utils.obsolete_lmeHelper.build2wayContrast(c2VarName, C2levels{j}, varName,[]));
                    idx_3way = ismember(coefNames, utils.obsolete_lmeHelper.build3wayContrast(c1VarName, C1levels{i}, c2VarName, C2levels{j}, varName));
                    L = zeros(1,length(coefNames));
                    L([idx_main | idx_C1 | idx_C2 | idx_3way]) = 1;
                    coefNames(logical(L))
                    Lmat(count,:) = L;
                end
            end

            % Pairwise contrasts, i only care about pairs that share the
            % at least one C
%             for i = 1:C1levels
%                 idx_C1   = strcmp(coefNames,[c1VarName '_' char(C1levels(i)) ':' varName]);
%                 pairsToComp = find(Lmat(:,idx_C1)); %contrast everything that has C1
%                 pairsToComp = nchoosek(pairsToComp,2); %generate all possible pairs of 2 combinations
%                 for j = 1:size(pairsToComp,1)
%                     Ldiff = Lmat(pairsToComp(j,1),:) - Lmat(pairsToComp(2),:);
%                     PairwiseP(i,j) = coefTest(lme,Ldiff);
%                     pairwiseContr{i,j} = coefNames(Ldiff);
%                 end
%             end
%             for i = 1:numel(C1levels)
%                 validCon = false(numel(C1levels),numel(C2levels);
%                 validCon(i,:) = true;
%                 for j = 1:numel(C2levels)
%                     validCon(:,j) = true;
%                     validCon = find(validCon);
%                     validCon = nchoosek(validCon,2);
%                     for ii = 1:size(validCon,2)
%                         Ldiff = Lmat(validCon(ii,1),:) - Lmat(validCon(ii,2),:);
%                         pairwiseContr{i,j} = [coefNames{logical(Lmat(i,:))} '-' coefNames{logical(Lmat(j,:))}];
%                         PairwiseP(i,j) = coefTest(lme,Ldiff);
%                         PairwiseP(j,i) = PairwiseP(i,j); % symmetric
%                     end
%                 end
%             end
            
            %used to have
            %i need1vs234; this gives me contrast i dont't care about,
            %%TODO: seems all is needed to cover all comps
            for i = 1:n
                for j = i+1:n
                    Ldiff = Lmat(i,:) - Lmat(j,:);
                    pairwiseContr{i,j} = [coefNames{logical(Lmat(i,:))} '-(' strjoin(coefNames(logical(Lmat(j,:))),'+') ')'];
                    PairwiseP(i,j) = coefTest(lme,Ldiff);
                    PairwiseP(j,i) = PairwiseP(i,j); % symmetric
                end
            end
        end
     
        function contrast_3way = build3wayContrast(c1VarName, c1, c2VarName, c2, contVarName)
            %build all possible contrast with all possible orders
            perm3way = perms(1:3);
            vars = {[c1VarName '_' c1],[c2VarName '_' c2],contVarName};
            for i = 1:size(perm3way,1)
                contrast_3way{i} = strjoin(vars(perm3way(i,:)),':');
            end
        end
        
        function contrast_2way = build2wayContrast(c1VarName, c1, c2VarName, c2)
            if isempty(c2) || nargin < 4 %c2 has no levels, it's continuous only
                vars = {[c1VarName '_' c1],c2VarName};
            else
                vars = {[c1VarName '_' c1],[c2VarName '_' c2]};
            end
            %build all possible contrast with all possible orders
            contrast_2way{1} = strjoin(vars(1:2),':');
            contrast_2way{2} = strjoin(vars([2,1]),':');
        end
        
        function f = plotSlopes(slopes, varName, c1Name, c2Name)
            f = figure; hold on
            n = height(slopes);
            for i = 1:n
                errorbar(i, slopes.Slope(i), slopes.Slope(i)-slopes.CI_Lower(i), slopes.CI_Upper(i)-slopes.Slope(i), 'o','LineWidth',2)
                if slopes.pValue(i) < 0.05
%                     plot(i,slopes.Slope(i),'*','MarkerSize',20)
                    text(i, slopes.CI_Upper(i)+0.05, '*','HorizontalAlignment','center','FontSize',25)
                end
            end
            xticks(1:n)
            xticklabels(strcat(cellstr(slopes.C1),'x',cellstr(slopes.C2)))
            xlabel([c1Name 'X' c2Name ' combination'])
            ylabel(['Slope of ' varName ' → Y'])
            title(['Simple slopes for ' varName ' across C1 × C2, * = p<0.05'])
            ylim([min(slopes.CI_Lower) - 0.1 max(slopes.CI_Upper) + 0.1])
            grid on
        end
    end
    
    methods(Static, Access = private)
        function validateVariables(data, y_var, x_vars, group_vars)
            % Check if all variables exist in the table
            all_vars = [y_var, x_vars, group_vars];
            missing_vars = {};

            for i = 1:length(all_vars)
                if ~ismember(all_vars{i}, data.Properties.VariableNames)
                    missing_vars{end+1} = all_vars{i};
                end
            end

            if ~isempty(missing_vars)
                error('Variables not found in data: %s', strjoin(missing_vars, ', '));
            end
        end
    end
end

