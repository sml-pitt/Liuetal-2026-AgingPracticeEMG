function [dataTbl,rmByGrpStats_all] = rmOutliersAndNansFromTbl(dataTbl, contVars, outlierRmMethod, groupingVars, saveResAndFigure, savePath)
    %Remove from the data table rows that contain outliers or nan 
    %values in the data columns contVars.
    %Input:
    %   - dataTbl: a table of data including all the variabels in
    %       contVars that we will check for nan and outliers (per
    %       columns).
    %   - contVars: cell array of strings of variable names that
    %       are continuous and should be checked for outlier and nan,
    %       any data row that contains >=1 or >=1 outlier will have the entire row removed.
    %       the regression model won't be able to use any row that
    %       contains some nan anyway.
    %   - outlierRmMethod: ENUM for how the outlier should be
    %       removed, required type is a enum from emgAnalysis.rmOutlierMtd
    %       
    %Output:
    %   - dataTbl: the data table with the rows that contains nan
    %       or outliers in any of the contVars removed.

    curData = dataTbl{:,contVars};
    nanRows = (any(isnan(curData),2));
    fprintf('\n Before outlier removal. Removing rows with nan data already = %d, %.2f of total.',sum(nanRows),sum(nanRows)./height(dataTbl))
    dataTbl(nanRows,:) = []; 

    %get the data again with the new demension
    curData = dataTbl{:,contVars};
    if outlierRmMethod == emgAnalysis.rmOutlierMtd.hardCut3
        rmLoc = abs(curData) > 3;
    elseif outlierRmMethod == emgAnalysis.rmOutlierMtd.threeMAD
        rmLoc = isoutlier(curData);
    elseif outlierRmMethod == emgAnalysis.rmOutlierMtd.threeSD
        rmLoc = isoutlier(curData,'mean');
    else
        rmLoc = false(size(curData));
    end
    curData(rmLoc) = nan;
    dataTbl{:,contVars} = curData; %set those locations to nan

    %get a sense of how much data is removed, per col and total
    percRemoved = array2table([sum(rmLoc),sum(rmLoc)./height(dataTbl)],'VariableNames',[strcat(contVars,'Rmvd'),strcat(contVars,'%Rmvd')],...
        'RowNames',{'Removed'})
    %check if data removal is particularly high in certain groups.
%     figure();
    rmByGrpStats_all = {};
    for gpIdx = 1:numel(groupingVars)
        gpvals = unique(dataTbl.(groupingVars{gpIdx}));
        rmByGrpStats = nan(numel(gpvals),size(rmLoc,2)*3); %#removed by gp, then contributing % of total removed
        for gpvalIdx = 1:numel(gpvals)
            if iscategorical(gpvals)
                rmByGrpStats(gpvalIdx, 1:size(rmLoc,2)) = sum(rmLoc(dataTbl.(groupingVars{gpIdx}) == gpvals(gpvalIdx),:));
                rmByGrpStats(gpvalIdx, size(rmLoc,2)+1:size(rmLoc,2)*2) = rmByGrpStats(gpvalIdx, 1:size(rmLoc,2))./sum(dataTbl.(groupingVars{gpIdx}) == gpvals(gpvalIdx));
            elseif iscell(gpvals)
                rmByGrpStats(gpvalIdx, 1:size(rmLoc,2)) = sum(rmLoc(ismember(dataTbl.(groupingVars{gpIdx}),gpvals{gpvalIdx})));
                rmByGrpStats(gpvalIdx, size(rmLoc,2)+1:size(rmLoc,2)*2) = rmByGrpStats(gpvalIdx, 1:size(rmLoc,2))./sum(ismember(dataTbl.(groupingVars{gpIdx}),gpvals{gpvalIdx}));
            end
            %in total removed per column, %contribution from this gpval
            rmByGrpStats(gpvalIdx, size(rmLoc,2)*2+1:end) = rmByGrpStats(gpvalIdx, 1:size(rmLoc,2))./sum(rmLoc);
        end
        if outlierRmMethod ~= emgAnalysis.rmOutlierMtd.none
            rmByGrpStats = array2table(rmByGrpStats,'VariableNames',[contVars,...
                strcat(contVars,['rmdPercFromEachGrp']),...
                strcat('rmPercFrom',contVars)],...
                'RowNames',cellstr(gpvals))
            f(gpIdx) = figure();
    %         subplot(2,ceil(numel(groupingVars)/2),gpIdx);
            plot(rmByGrpStats{:,size(rmLoc,2)*2+1:end},'.','MarkerSize',50);
            legend(contVars);
            xticks(1:numel(gpvals));
            xticklabels(cellstr(gpvals));
            xtickangle(60)
            rmByGrpStats_all{gpIdx} = rmByGrpStats;
        end
    end
    
    %prep the data by taking out rows that have any nan because won't be able
    %to fit a model with a nan anywhere
    nanRows = (any(isnan(curData),2));
    fprintf('\n After outlier removal. Removing rows with nan due to outlier = %d, %.2f of total.',sum(nanRows),sum(nanRows)./height(dataTbl))
    dataTbl(nanRows,:) = []; %remove the outlier locations
    
    if saveResAndFigure
        for i = 1:numel(groupingVars)
            saveas(f(i),[savePath 'rmvdBy_' groupingVars{i}],'png')
            saveas(f(i),[savePath 'rmvdBy_' groupingVars{i}],'fig')
        end
    end
end