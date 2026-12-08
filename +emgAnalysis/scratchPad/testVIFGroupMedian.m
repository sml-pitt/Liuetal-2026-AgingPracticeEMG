close all; clc
for suffix = {'','OGBaseRmd','TMBaseRmd'}
    groups = unique(dataTblAll.group);
    all_vif = nan(2,numel(commonMuscles)); %2 groups x muscles
    for g = 1:numel(groups)
        for m = 1:numel(commonMuscles)
            curr_data = dataTblAll(dataTblAll.group == groups(g) & dataTblAll.visitFormatted =='Pre' & ...
                dataTblAll.muscleNameOnly == commonMuscles(m),:);
            re_sv = reshape(curr_data.(['Reactive' suffix{1}]),12,[]); %intervals x subjects
            curr_data = dataTblAll(dataTblAll.group == groups(g) & dataTblAll.visitFormatted =='Post' & ...
                dataTblAll.muscleNameOnly == commonMuscles(m),:);
            co_sv = reshape(curr_data.(['Contextual' suffix{1}]),12,[]);
            re_sv = median(re_sv,2,'omitnan'); %median over person
            co_sv = median(co_sv,2,'omitnan');
            r_val = corr(re_sv,co_sv);
            all_vif(g,m) = 1 / (1 - r_val^2);
        end
    end

    %% plot
    figure
    for g = 1:numel(groups)
        subplot(1,2,g);
        bar(all_vif(g,:));
        xticks(1:numel(commonMuscles));
        xticklabels(char(commonMuscles));
        title(char(groups(g)));
        hold on;
        yline(5,'r');
    end
    sgtitle('Group Median VIF between regressors');
    fprintf('For %s Total VIF > threshold = %d, which is proportion of total = %.2f\n',suffix{1},sum(all_vif(:) > vif_threshold),sum(all_vif(:) > vif_threshold)./numel(all_vif))
end

% very similar, bad for raw, OGBase removed and way better for GMBase
% removed