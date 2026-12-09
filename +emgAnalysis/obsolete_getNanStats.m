function rmStats=obsolete_getNanStats(commonMuscles,data)
    % Helper function to data removal status, count, % and by age group
    % 
    % [OUTPUTARGS] 
    %   - rmStats: table of removal stats: row = muscles, column = total,
    %       %, count and % by age group
    % [InputArgs]
    %   - commonMuscle: cell array of the common msucle names between old
    %       and young
    %   - data: the data tble
    % 
    % $Author: Shuqi Liu $	$Date: 2026/03/12 11:01:20 $  
    rmStats = nan(numel(commonMuscles),6);
    if iscategorical(commonMuscles)
        commonMuscles = cellstr(commonMuscles);
    end
    %first filter out noncommon muscles for the stats total to be accurate
    %of the total data used/reported in the table.
    data = data(ismember(data.muscleNameOnly,commonMuscles),:);
    for m = 1:numel(commonMuscles)
        d = data(ismember(data.muscleNameOnly,commonMuscles{m}),:);
        yaLoc = ismember(d.group,'YA');
        nanLoc = any(isnan(d{:,{'Reactive','Contextual','EarlyAda'}}),2);
        rmStats(m,:) = [sum(nanLoc), sum(nanLoc)/height(d),...
            sum(nanLoc&yaLoc),sum(nanLoc&yaLoc)/sum(yaLoc),...
            sum(nanLoc&(~yaLoc)),sum(nanLoc&(~yaLoc))/sum(~yaLoc)];
    end
    rmStats(m+1,:) = mean(rmStats);
    yaLoc = ismember(data.group,'YA');
    rmStats(m+2,:) = sum(rmStats(1:m,:)); %sum the actual data only
    %the %summary is incorrect
    rmStats(m+2,[2,4,6]) = rmStats(m+2,[1,3,5])./[height(data),sum(yaLoc),sum(~yaLoc)];
    %display the table
    rmStats = array2table(rmStats,'RowNames',[commonMuscles;'Mean';'Sum'],...
        'VariableNames',{'NanPerMuscle','NanRatioPerMuscle','YANanPerMuscle','YANanRatioPerMuscle','OANanPerMuscle','OANanRatioPerMuscle'});
end