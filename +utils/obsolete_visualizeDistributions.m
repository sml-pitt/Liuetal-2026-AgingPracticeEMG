function stats = obsolete_visualizeDistributions(data, var_names, varargin)
% obsolete_visualizeDistributions - Comprehensive visualization of variable distributions
%
% Syntax:
%   stats = obsolete_visualizeDistributions(data, var_names)
%   stats = obsolete_visualizeDistributions(data, var_names, 'Name', Value)
%
% Inputs:
%   data      - Table containing all variables
%   var_names - Cell array of variable names to visualize
%
% Optional Name-Value Pairs:
%   'NBins'         - Number of histogram bins (default: 50)
%   'ShowStats'     - Display statistics on plots (default: true)
%   'GroupBy'       - Variable name to group by (e.g., 'group')
%   'SaveFigs'      - Logical, whether to save figures (default: false)
%   'SavePath'      - String, path to save figures, could include a save prefix, 
%                       will not add filesep by default (e.g. this argument 
%                       could be: C:\Documents\myfig_ (default: pwd)
%   'FigSize'       - [width, height] in pixels (default: [1400, 900])
%   'PlotTypes'     - Cell array of plot types to include
%                     Options: 'histogram', 'qqplot', 'boxplot', 'violin'
%                     (default: {'histogram', 'qqplot', 'boxplot'})
%   'sgTitleSuffix'    - string of the sgtitle suffix
%
% Outputs:
%   stats - Structure containing descriptive statistics for each variable
%
% Example:
%   stats = obsolete_visualizeDistributions(data, {'EarlyAda', 'Reactive', 'Contextual'});
%
% Example with grouping:
%   stats = obsolete_visualizeDistributions(data, {'EarlyAda', 'Reactive'}, ...
%       'GroupBy', 'group', 'SaveFigs', true);
%
% Example with custom plot types:
%   stats = obsolete_visualizeDistributions(data, {'EarlyAda'}, ...
%       'PlotTypes', {'histogram', 'qqplot', 'boxplot', 'violin'});
%
% Author: Claude

    % Parse inputs
    p = inputParser;
    addRequired(p, 'data', @istable);
    addRequired(p, 'var_names', @iscell);
    addParameter(p, 'NBins', 50, @isnumeric);
    addParameter(p, 'ShowStats', true, @islogical);
    addParameter(p, 'GroupBy', '', @ischar);
    addParameter(p, 'SaveFigs', false, @islogical);
    addParameter(p, 'SavePath', pwd, @ischar);
    addParameter(p, 'FigSize', [1400, 900], @isnumeric);
    addParameter(p, 'PlotTypes', {'histogram', 'qqplot', 'boxplot'}, @iscell);
    addParameter(p, 'sgTitleSuffix', pwd, @ischar);
    
    parse(p, data, var_names, varargin{:});
    opts = p.Results;
    
    % Validate variables
    if isempty(var_names)
        var_names = data.Properties.VariableNames;
    end
    for i = 1:length(var_names)
        if ~ismember(var_names{i}, data.Properties.VariableNames)
            error('Variable "%s" not found in data table', var_names{i});
        end
    end
    
    % Compute statistics for all variables
    stats = computeStatistics(data, var_names, opts.GroupBy);
    
    % Display statistics table
    if opts.ShowStats
        displayStatsTable(stats);
    end
    
    % Create visualizations
    if isempty(opts.GroupBy)
        createOverallPlots(data, var_names, stats, opts);
    else
        createGroupedPlots(data, var_names, stats, opts);
    end
end

function stats = computeStatistics(data, var_names, group_var)
    % Compute descriptive statistics for each variable
    stats = struct();
    
    for i = 1:length(var_names)
        var_name = var_names{i};
        x = data.(var_name);
        
        % Remove NaN values for computation
        x_clean = x(~isnan(x));
        
        if isempty(group_var)
            % Overall statistics
            stats.(var_name).n = length(x_clean);
            stats.(var_name).mean = mean(x_clean);
            stats.(var_name).median = median(x_clean);
            stats.(var_name).std = std(x_clean);
            stats.(var_name).min = min(x_clean);
            stats.(var_name).max = max(x_clean);
            stats.(var_name).q25 = quantile(x_clean, 0.25);
            stats.(var_name).q75 = quantile(x_clean, 0.75);
            stats.(var_name).iqr = iqr(x_clean);
            stats.(var_name).skewness = skewness(x_clean);
            stats.(var_name).kurtosis = kurtosis(x_clean);
            stats.(var_name).n_missing = sum(isnan(x));
        else
            % Grouped statistics
            group_vals = data.(group_var);
            
            % Handle categorical, string, or numeric groups
            if iscategorical(group_vals)
                groups = categories(group_vals);
            elseif isstring(group_vals) || iscellstr(group_vals)
                groups = unique(group_vals);
            else
                groups = unique(group_vals);
            end
            
            stats.(var_name).groups = groups;
            
            for g = 1:length(groups)
                % Get current group value
                current_group = groups(g);
                if iscell(current_group)
                    current_group = current_group{1};
                end
                
                % Create valid field name
                grp_name = matlab.lang.makeValidName(char(current_group));
                
                % Index matching - handle different data types
                if iscategorical(group_vals)
                    idx = group_vals == current_group;
                elseif isstring(group_vals)
                    idx = group_vals == string(current_group);
                elseif iscellstr(group_vals)
                    idx = strcmp(group_vals, current_group);
                else
                    idx = group_vals == current_group;
                end
                
                x_grp = x(idx);
                x_grp_clean = x_grp(~isnan(x_grp));
                
                stats.(var_name).(grp_name).n = length(x_grp_clean);
                stats.(var_name).(grp_name).mean = mean(x_grp_clean);
                stats.(var_name).(grp_name).median = median(x_grp_clean);
                stats.(var_name).(grp_name).std = std(x_grp_clean);
                stats.(var_name).(grp_name).min = min(x_grp_clean);
                stats.(var_name).(grp_name).max = max(x_grp_clean);
                stats.(var_name).(grp_name).skewness = skewness(x_grp_clean);
                stats.(var_name).(grp_name).kurtosis = kurtosis(x_grp_clean);
            end
        end
    end
end

function displayStatsTable(stats)
    % Display statistics in a formatted table
    var_names = fieldnames(stats);
    
    fprintf('\n========== DESCRIPTIVE STATISTICS ==========\n\n');
    
    for i = 1:length(var_names)
        var_name = var_names{i};
        fprintf('Variable: %s\n', var_name);
        fprintf('%s\n', repmat('-', 1, 70));
        
        if isfield(stats.(var_name), 'groups')
            % Grouped statistics
            groups = stats.(var_name).groups;
            fprintf('%-12s %8s %10s %10s %10s %10s %10s\n', ...
                'Group', 'N', 'Mean', 'Median', 'SD', 'Skew', 'Kurt');
            fprintf('%s\n', repmat('-', 1, 70));
            
            for g = 1:length(groups)
                grp_name = char(groups(g));
                s = stats.(var_name).(grp_name);
                fprintf('%-12s %8d %10.3f %10.3f %10.3f %10.3f %10.3f\n', ...
                    grp_name, s.n, s.mean, s.median, s.std, s.skewness, s.kurtosis);
            end
        else
            % Overall statistics
            s = stats.(var_name);
            fprintf('  N:           %d\n', s.n);
            fprintf('  Missing:     %d\n', s.n_missing);
            fprintf('  Mean:        %.4f\n', s.mean);
            fprintf('  Median:      %.4f\n', s.median);
            fprintf('  Std Dev:     %.4f\n', s.std);
            fprintf('  Min:         %.4f\n', s.min);
            fprintf('  Max:         %.4f\n', s.max);
            fprintf('  Q25:         %.4f\n', s.q25);
            fprintf('  Q75:         %.4f\n', s.q75);
            fprintf('  IQR:         %.4f\n', s.iqr);
            fprintf('  Skewness:    %.4f', s.skewness);
            if abs(s.skewness) > 1
                fprintf(' (highly skewed)');
            elseif abs(s.skewness) > 0.5
                fprintf(' (moderately skewed)');
            end
            fprintf('\n');
            fprintf('  Kurtosis:    %.4f', s.kurtosis);
            if s.kurtosis > 3
                fprintf(' (heavy-tailed)');
            elseif s.kurtosis < 3
                fprintf(' (light-tailed)');
            end
            fprintf('\n');
        end
        fprintf('\n');
    end
end

function createOverallPlots(data, var_names, stats, opts)
    % Create plots without grouping
    n_vars = length(var_names);
    n_plot_types = length(opts.PlotTypes);
    
    % Determine subplot layout
    n_cols = n_plot_types;
    n_rows = n_vars;
    
    fig = figure('Position', [100, 100, opts.FigSize(1), opts.FigSize(2)]);
    
    for i = 1:n_vars
        var_name = var_names{i};
        x = data.(var_name);
        x_clean = x(~isnan(x));
        
        for j = 1:n_plot_types
            subplot(n_rows, n_cols, (i-1)*n_cols + j);
            
            switch opts.PlotTypes{j}
                case 'histogram'
                    plotHistogram(x_clean, var_name, stats.(var_name), opts);
                    
                case 'qqplot'
                    plotQQPlot(x_clean, var_name);
                    
                case 'boxplot'
                    plotBoxPlot(x_clean, var_name);
                    
                case 'violin'
                    plotViolinPlot(x_clean, var_name);
            end
        end
    end
    
    if ~isempty(opts.sgTitleSuffix)
        sgtitle(['Distribution Analysis ' opts.sgTitleSuffix], 'FontSize', 14, 'FontWeight', 'bold');
    else
        sgtitle('Distribution Analysis', 'FontSize', 14, 'FontWeight', 'bold');
    end
    
    if opts.SaveFigs
        filename = [opts.SavePath, 'distribution_overall.png'];
        saveas(fig, filename);
        filename = [opts.SavePath, 'distribution_overall.fig'];
        saveas(fig, filename);
        fprintf('Saved: %s\n', filename);
    end
end

function createGroupedPlots(data, var_names, stats, opts)
    % Create plots with grouping
    group_var = opts.GroupBy;
    group_vals = data.(group_var);
    
    % Handle categorical, string, or numeric groups
    if iscategorical(group_vals)
        groups = categories(group_vals);
    elseif isstring(group_vals) || iscellstr(group_vals)
        groups = unique(group_vals);
    else
        groups = unique(group_vals);
    end
    
    n_groups = length(groups);
    
    for i = 1:length(var_names)
        var_name = var_names{i};
        
        fig = figure('Position', [100, 100, opts.FigSize(1), opts.FigSize(2)]);
        n_plot_types = length(opts.PlotTypes);
        
        % Overall plots (top row)
        x_all = data.(var_name);
        x_all_clean = x_all(~isnan(x_all));
        
        for j = 1:n_plot_types
            subplot(n_groups + 1, n_plot_types, j);
            
            switch opts.PlotTypes{j}
                case 'histogram'
                    plotHistogram(x_all_clean, var_name, stats.(var_name), opts);
                    title(sprintf('%s - Overall', var_name));
                    
                case 'qqplot'
                    plotQQPlot(x_all_clean, sprintf('%s - Overall', var_name));
                    
                case 'boxplot'
                    % For overall boxplot with groups
                    boxplot(data.(var_name), data.(group_var));
                    ylabel(var_name);
                    xlabel(group_var);
                    title('Boxplot by Group');
                    grid on;
                    
                case 'violin'
                    plotViolinPlot(x_all_clean, sprintf('%s - Overall', var_name));
            end
        end
        
        % Group-specific plots
        for g = 1:n_groups
            % Get current group value
            current_group = groups(g);
            if iscell(current_group)
                current_group = current_group{1};
            end
            
            % Create valid field name and display name
            grp_name = matlab.lang.makeValidName(char(current_group));
            grp_display = char(current_group);
            
            % Index matching - handle different data types
            if iscategorical(group_vals)
                idx = group_vals == current_group;
            elseif isstring(group_vals)
                idx = group_vals == string(current_group);
            elseif iscellstr(group_vals)
                idx = strcmp(group_vals, current_group);
            else
                idx = group_vals == current_group;
            end
            
            x_grp = data.(var_name)(idx);
            x_grp_clean = x_grp(~isnan(x_grp));
            
            for j = 1:n_plot_types
                subplot(n_groups + 1, n_plot_types, (g)*n_plot_types + j);
                
                switch opts.PlotTypes{j}
                    case 'histogram'
                        plotHistogram(x_grp_clean, grp_display, ...
                            stats.(var_name).(grp_name), opts);
                        
                    case 'qqplot'
                        plotQQPlot(x_grp_clean, grp_display);
                        
                    case 'boxplot'
                        plotBoxPlot(x_grp_clean, grp_display);
                        
                    case 'violin'
                        plotViolinPlot(x_grp_clean, grp_display);
                end
            end
        end
        
        if ~isempty(opts.sgTitleSuffix)
            sgtitle(sprintf('Distribution Analysis: %s %s', var_name, opts.sgTitleSuffix), ...
                'FontSize', 14, 'FontWeight', 'bold');
        else
            sgtitle(sprintf('Distribution Analysis: %s', var_name), ...
                'FontSize', 14, 'FontWeight', 'bold');
        end
        if opts.SaveFigs
            filename = [opts.SavePath, sprintf('distribution_%s.png', var_name)];
            saveas(fig, filename);
            filename = [opts.SavePath, sprintf('distribution_%s.fig', var_name)];
            saveas(fig, filename);
            fprintf('Saved: %s\n', filename);
        end
    end
end

function plotHistogram(x, label, stat_struct, opts)
    % Plot histogram with statistics overlay
    h = histogram(x, opts.NBins, 'Normalization', 'probability');
    hold on;
    
    % Add mean and median lines
    yl = ylim;
    if isfield(stat_struct, 'mean')
        plot([stat_struct.mean, stat_struct.mean], yl, 'r-', 'LineWidth', 2);
        plot([stat_struct.median, stat_struct.median], yl, 'b--', 'LineWidth', 2);
        legend('Data', 'Mean', 'Median', 'Location', 'best');
    end
    
    xlabel(label);
    ylabel('Probability');
    title(label);
    grid on;
    
    % Add statistics text
    if opts.ShowStats && isfield(stat_struct, 'mean')
        text(0.02, 0.98, sprintf('Mean: %.3f\nSD: %.3f\nSkew: %.3f\nKurtosis: %.3f', ...
            stat_struct.mean, stat_struct.std, stat_struct.skewness,stat_struct.kurtosis), ...
            'Units', 'normalized', 'VerticalAlignment', 'top', ...
            'FontSize', 8, 'BackgroundColor', 'white');
    end
    hold off;
end

function plotQQPlot(x, label)
    % QQ plot with reference line
    qqplot(x);
    title(sprintf('QQ Plot - %s', label));
    grid on;
end

function plotBoxPlot(x, label)
    % Single variable boxplot
    boxplot(x, 'Orientation', 'vertical');
    ylabel(label);
    title(sprintf('Boxplot - %s', label));
    grid on;
end

function plotViolinPlot(x, label)
    % Simple violin plot approximation using kernel density
    [f, xi] = ksdensity(x);
    
    % Mirror the density for violin shape
    plot([f, -f], [xi, xi], 'b-', 'LineWidth', 1.5);
    hold on;
    
    % Add boxplot overlay
    boxplot(x, 'Orientation', 'horizontal', 'Positions', mean(xlim), ...
        'Widths', max(f)*0.3, 'Colors', 'r');
    
    ylim([min(x), max(x)]);
    xlabel('Density');
    ylabel(label);
    title(sprintf('Violin Plot - %s', label));
    grid on;
    hold off;
end