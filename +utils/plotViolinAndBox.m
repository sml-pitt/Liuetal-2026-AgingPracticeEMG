function f = plotViolinAndBox(data,dataNames,numSubPltRows, numSubPltCols, subPltLocs, ...
    sgtitleStr,saveResAndFigure,resDir, saveFileName, refMean, refSD, f)
    %Plot violin and box plots for all columns in data and arrange the
    %subplots by the input args.
    % 
    % [Prerequisite]: this function calls the utils.ViolinandBoxplot, need
    %   to have that function available on the path
    %
    % [OUTPUTARGS]:
    %   - f: figure handle
    %
    % [INPUTARGS]:
    %   - data: double matrix, subjects x types of data to plot 
    %   - dataNames: cell array of the names of the types of data in the
    %       data matrix (1 name per column), will be used as the ylabels
    %       for the figures
    %   - numSubPltRows: integer, total number of rows to layout the subplots
    %   - numSubPltCols: integer, total number of columns to layout the subplots 
    %   - subPltLocs: cell array of where to place the subplot for each
    %       data column to plot. Cell array size: 1xnum columns in the data. If
    %       one type of data will occupy multiple slot can give a integer
    %       array. e.g., {[1 5], 2, [3,4],6,7} will plot data in column 1 in
    %       position [1,5], data in column2 in position 2, data in column3 in
    %       position [3,4] etc.
    %   - sgtitleStr: string to use as the whole plot title.
    %   - saveResAndFigure: boolean, whether or not to save the figures
    %       automatically
    %   - resDir: string of the directory/path to save the figure.
    %   - saveFileName: string of the file name to save the figure, will
    %       save to [resDir filesep saveFileName '.png']
    %   - refMean: OPTIONAL. if provided empty or nan will not plot it. 
    %       If provided double, will plot the provided population mean as a reference
    %   - refSD: OPTIONAL. if provided empty or nan will not plot it. 
    %       If provided double, will plot the provided population SD as a reference 
    %
    % Examples: 
    %     utils.plotViolinAndBox(rbansVars,rbansNames,2, 4, subPltLocs, ...
    %     'RBANS (General Cognition) Score Distributions (40-155)',saveResAndFigure,...
    %     resDir, 'RBANS_distribution', 100, 15)
    % 
    % $Author: Shuqi Liu $	$Date: 2025/09/11 11:03:18 $	$Revision: 0.1 $
    % Copyright: Sensorimotor Learning Laboratory 2025

    if nargin < 12 || isempty(f)
        f = figure('units','normalized','outerposition',[0 0 1 1]);%('Position', get(0, 'Screensize'));
    end
    for varIdx = 1:length(dataNames)
        subplot(numSubPltRows,numSubPltCols,subPltLocs{varIdx}); hold on;
        utils.ViolinandBoxplot(data(:,varIdx),PlotHelper.colorOrder(varIdx,:)); 
        ylabel(dataNames{varIdx});
        if nargin>10 && (~isempty(refMean)) && (~isnan(refMean)) %plot only if mean is provided
            plot([1.6,1.6],refMean+[-refSD,refSD],'k-','DisplayName','RefSD','LineWidth',2) %population norm mean = 100, SD=15
            yline(refMean,'--','DisplayName','RefMean','LineWidth',1.5)
        end
    end
    legend() %show legend only once
    
    sgtitle(sgtitleStr)
    set(findall(gcf,'-property','FontSize'),'FontSize',15)
    % linkaxes

    if saveResAndFigure
        set(gcf,'renderer','painters')
        saveas(f, [resDir saveFileName '.fig'])
        saveas(f, [resDir saveFileName '.png'])
    end
end