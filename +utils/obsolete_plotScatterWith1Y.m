function f = obsolete_plotScatterWith1Y(xdata, ydata, xdataNames, ydataName, numSubPltRows, numSubPltCols, subPltLocs, sgtitleStr,saveResAndFigure,resDir, saveFileName)
    %Plot scatter plots for each columns in x against y
    %
    % [OUTPUTARGS]:
    %   - f: figure handle
    %
    % [INPUTARGS]:
    %   - xdata: double matrix, subjects x types of data to plot on the
    %       x-axis
    %   - ydata: column vector of doubles, subjects x 1 to plot on the
    %       y-axis
    %   - xdataNames: cell array of the names of the types of data in the
    %       xdata matrix (1 name per column), will be used as the ylabels
    %       for the figures
    %   - ydataName: a string of the ydata name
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
    %
    % Examples: 
    %         utils.obsolete_plotScatterWith1Y(rbansVars,mainData.improvementsNorm.EarlyAdaptation(1,:)',...
    %         rbansNames,'SavingIndex(normalized)',2, 4, subPltLocs, ...
    %         'RBANS (General Cognition) vs Savings in OA',saveResAndFigure,...
    %         resDir, 'RBANS_vsSavings')
    % 
    % $Author: Shuqi Liu $	$Date: 2025/09/11 11:03:18 $	$Revision: 0.1 $
    % Copyright: Sensorimotor Learning Laboratory 2025

    f = figure('units','normalized','outerposition',[0 0 1 1]);%('Position', get(0, 'Screensize'));
    for varIdx = 1:length(xdataNames)
        subplot(numSubPltRows,numSubPltCols,subPltLocs{varIdx}); hold on;
        scatter(xdata(:,varIdx),ydata,40,PlotHelper.colorOrder(varIdx,:),'filled')
        axis square
        ylabel(ydataName)
        xlabel(xdataNames{varIdx});
    end
    
    sgtitle(sgtitleStr)
    set(findall(gcf,'-property','FontSize'),'FontSize',15)

    if saveResAndFigure
        set(gcf,'renderer','painters')
        saveas(f, [resDir saveFileName '.fig'])
        saveas(f, [resDir saveFileName '.png'])
    end
end