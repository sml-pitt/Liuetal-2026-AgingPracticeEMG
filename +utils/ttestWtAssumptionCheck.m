classdef ttestWtAssumptionCheck 
    %Main method is the public static methods runttest, runs unpaired
    %t-test
    %unpaired t-test assumptions: independence of samples, continuous outcome variables, normality,
    %homoscedasticity.
    %paired t-test: continuous sample, independent observations, paired
    %difference is normal, and no extreme outliers.
    %
    % Examples: 
    %[~,p,stats,statVal,ps_normal,p_vartest] = utils.ttestWtAssumptionCheck.runttest([OAData,YAData]',...
    %        false, {'OA','YA'}, [dataLabels{dataIdx} ' ' taskNames{taskIdx}], false, [],[],subplot(2,length(dataLabels), dataIdx + length(dataLabels) * (taskIdx-1)));   
    %
    % See also: @secondaryAnalysis.step7_AnalysisSec_DTYAvsOA 
    %
    % $Author: Shuqi Liu $	$Date: 2025/09/04 11:12:41 $	$Revision: 0.1 $
    % Copyright: Sensorimotor Learning Laboratory 2025
    
    properties (Constant)
        
    end
    
    methods (Static)
        function [h,p,stats,statVal,ps_normal,p_vartest] = runttest(data, paired,...
                xlabels, ylabelString, saveResAndFigure, saveDir, subIDs, f, ...
                foutlier, alpha, runOutlier)
            % Run t-test paired or unpaired on the data after checking for
            % assumptions. Visualize the data in bar graph with SD, and
            % plot normality, homoscedasticity check figures when
            % appropriate.
            %
            % [OUTPUTARGS] 
            %   - h: whether or not the reject the null hypothesis (the 2
            %           samples in the data don't have equal mean, or don't have
            %           equal median if normality violated)
            %   - p: p-vale associated with the sample t or signed rank or rank sum test.
            %   - stats: the test result object
            %   - statVal: the key stats value, t-stat for t tests, or zval
            %       for the rank oor sign tests
            %   - ps_normal: array of normality test results p-values from
            %       SWtest for each group in data (per row)
            %   - p_vartest: equal variance test results p-value from
            %       LeveneAbsolute test. NaN if doing a paired test as this
            %       is not a relevant assumption for paired test.
            %
            % [INPUTARGS]: OPTIONAL values can be skipped or give []
            %   - data: 2D matrix data in groups x subjects, if paired, can
            %       provide the paired difference already, so will be
            %       1xsubjects. Or the code will calculate the difference.
            %   - paired: boolean, true for paired t-test, false for
            %       unpaired
            %   - xlabels: cell array of xlabels, length = # of groups in
            %       the data (or # of rows)
            %   - ylabelString: string for the y-axis label or what kind of data
            %       is in the input data matrix (e.g., SLA or age of PFC
            %       t-stats)
            %   - saveResAndFigure: boolean, whether or not to save results.
            %   - saveDir: directory or leading file path to save the
            %       results. if saveResAndFigure = true, saveDir must be provided.
            %   - subIDs: OPTIONAL. array of participant IDs, defeault ''
            %       if paired just 1D array (1xsubjects), 
            %       if unpaired, can provided 2xsubjects cell array, used to 
            %       print out who is the outlier, and also for figure
            %       legend. If not provided will not plot individual dots.
            %   - f: OPTIONAL. figure of subplot handle to plot the data on. if not
            %   	rovided a new figure will be provided.
            %   - alpha: OPTIONAL. threshold for type i error in normality, vartest and t-test, default
            %        0.05.
            %   - runOutlier: OPTIONAL. Default true. If there is outlier
            %       (checked by MATLAB default isoutlier), run the test again
            %       after removing the outliers (this is run only once, to
            %       avoid the issue where there is more outliers after removing
            %       outliers and we may end up in an infinite loop.
       
            if nargin < 7 || isempty(subIDs) %not provided, default to empty
                subIDsLegend = {};
                subIDs = {};
            else
                if ~paired %unpaired, use fake IDs bc the barplot function doesn't support show legend per group, can only show 1 group's legend as if they are paired
                    subIDsLegend = subIDs(1,:); %use 1st col for IDs bc the dots need to be provided per ID
                else
                    subIDsLegend = subIDs;
                end
            end
            if nargin < 8 || isempty(f)
                f = figure('units','normalized','outerposition',[0 0 1 1]);
            end
            if nargin < 9 || isempty(foutlier)
                foutlier = figure('units','normalized','outerposition',[0 0 1 1]);
            end         
            if nargin < 10 || isempty(alpha) || isnan(alpha)
                alpha = 0.05;
            end
            if nargin < 11 || isempty(runOutlier) || isnan(runOutlier)
                runOutlier = true; %default run another version with outlier.
            end
            
            fprintf(['\n\n......... Running corresponding ttest after checking assumptions for: y = %s, xs = '...
                repmat('%s ',1,numel(xlabels)) '.............\n'],...
                ylabelString,xlabels{:});
            
            sym = []; %symmetry check only needed for paired data when normality is violted, default to empty
            if paired %check outlier and normality on the paired difference.
                fprintf('....Checking assumptions for paired test for %s ....\n',ylabelString)
                [outliersRmvedData, outlierPresent] = utils.ttestWtAssumptionCheck.step1_checkOutliers(diff(data,1,1), subIDs);
                %make the outlierRmd data back into the original dimension,
                %but set outlier to nan.
                outliersRmvedDataOrg = data; outliersRmvedDataOrg(:,isnan(outliersRmvedData)) = nan;
                outliersRmvedData = outliersRmvedDataOrg;
                ps_normal = utils.ttestWtAssumptionCheck.step2_checkNormality(diff(data,1,1), saveResAndFigure, saveDir, ylabelString, xlabels, alpha);
                if ps_normal < alpha %violated normality
                %TODO:
                    %signed rank assumptions: ordinal dependent var,
                    %independent observations, and distribution is symmetric
                    %around median %if failed use Sign Test
                    sym =  utils.ttestWtAssumptionCheck.checkSymmetry(diff(data,1,1), ylabelString, saveResAndFigure, saveDir);
                end
                p_vartest = nan; %to have a value to pass for the runtest call later.
            else
                fprintf('....Checking assumptions for unpaired 2-sample test for %s ....\n',ylabelString)
                [outliersRmvedData, outlierPresent] = utils.ttestWtAssumptionCheck.step1_checkOutliers(data, subIDs);
                ps_normal = utils.ttestWtAssumptionCheck.step2_checkNormality(data, saveResAndFigure, saveDir, ylabelString, xlabels, alpha);
                [p_vartest] = utils.ttestWtAssumptionCheck.homoscedasticity(data, alpha);
            end
            
            %bring main figure handle back
            if isgraphics(f, 'figure')
                figure(f);
            elseif isgraphics(f, 'axes')
                axes(f);
            end
            [p,h,stats,statVal,testType] = utils.ttestWtAssumptionCheck.runTest(data, paired, ps_normal, sym, p_vartest, alpha);
            utils.ttestWtAssumptionCheck.visualizeData(data, subIDsLegend, xlabels, ylabelString, p, testType, statVal, ...
                paired, f, saveResAndFigure, saveDir);

            %Now run without outlier to compare
            if runOutlier && outlierPresent
                if isgraphics(foutlier, 'figure')
                    figure(foutlier);
                elseif isgraphics(foutlier, 'axes')
                    axes(foutlier);
                end
                [p_outlierRmd,h_outlierRmd,stats_outlierRmd,statVal_outlierRmd,testType_outlierRmd] = ...
                    utils.ttestWtAssumptionCheck.runTest(outliersRmvedData, paired, ps_normal, sym, p_vartest, alpha);
                utils.ttestWtAssumptionCheck.visualizeData(outliersRmvedData, subIDsLegend, xlabels, ...
                    [ylabelString ' OutlierRmved'], p_outlierRmd, testType_outlierRmd, statVal_outlierRmd, ...
                    paired, foutlier, saveResAndFigure, [saveDir 'outlierRmved_']);
            end
        end
    end
    
    methods (Static, Access = private)
        
        function visualizeData(data, subIDsLegend, xlabels, ylabelString, ttestp, ...
                testType, statVal, paired, f, saveResAndFigure, saveDir)
            %visualize the data, don't save yet, and plot in all grey color
            %dots
            % PlotHelper.barPlotWithIndiv(data,subIDsLegend,xlabels,ylabelString,'',...
            %     false,[],f,[],[0.3 0.3 0.3],false,false) 
            % connect lines = paried (connect if paired, otherwise don't
            % connect)
            PlotHelper.barPlotWithIndiv(data,subIDsLegend,xlabels,ylabelString,'',...
                false,[],f,[],[],paired,false) 
            
            %add test results on figure and save figure
            if ttestp < 0.05
                textColor = 'r';
            else
                textColor = 'k';
            end
            txtY = ylim;
            text(1.3,txtY(2)-range(txtY)*0.05,sprintf('%s\n, t=%.3f\np=%.3f',testType,statVal,ttestp),'FontSize',18,'Color',textColor);
            
            if ~paired %unpaired clearr the legend, 
                s = findobj('type','legend'); delete(s)
            end
            
            if saveResAndFigure
                set(findall(gcf,'-property','FontSize'),'FontSize',20)
                set(gcf,'renderer','painters')
                saveas(f,[saveDir ylabelString '_' testType])
                saveas(f,[saveDir ylabelString '_' testType], 'png')
            end
        end
        
        function [p,h,stats,statVal,testType] = runTest(data, paired, ps_normal, sym, p_vartest, alpha)
            %run corresponding test
            %first remove nan from the data (remove all pairs from the
            %corresponding sub if any involved is nan.
            data(:,any(isnan(data),1)) = [];
            if paired
                if any (ps_normal < alpha) %violation of normality
                     if sym
                        testType = 'SignRank';
                        fprintf('...Violatoin of normality, Running Wilcoxon signed rank test......\n')
                        [p,h,stats] = signrank(diff(data,1,1));
                    else
                        testType = 'SignTest';
                        fprintf('...Violation of normality and symmetry, so running sign test......\n')
                        [p,h,stats] = signtest(diff(data,1,1));%it's very common for the z to be nan here. i'm not sure why
                        %Notice the stats here returns zvol = nan if not
                        %using a normal approximation, with n < 100, it
                        %alwasy uses exact and will give stats = nan
                     end
                    if isfield(stats,'zval')
                        statVal= stats.zval;
                    else
                        statVal = nan; %not provided, this happens when n <=15 for sign rank
                    end
                else
                    testType = 'Tpaired';
                    if size(data,1) > 1
                        fprintf('...Running paired t-test with 2 rows of data......\n')
                        [h,p,~,stats] = ttest(data(1,:),data(2,:)); %run paired t-test
                    else %given diff data already
                        fprintf('...Running paired t-test with diff of the data already calculated......\n')
                        [h,p,~,stats] = ttest(data(1,:)); %run paired t-test
                    end
                    statVal = stats.tstat;
                end
            else
                if any (ps_normal < alpha) %violation of normality
                    %not-normal do ranksum
                    %Wilcoxon rank-sum test, also known as the Mann-Whitney U test assumptions:
                    %random sampling from each population and that the measurement scale is at least ordinal
                    testType = 'RankSum'; %no need to print norm failed, since we are doing ransum for all if any norm failed.
                    fprintf('...Running Wilcoxon rank-sum test because violation of normality ......\n');
                    [p,h,stats] = ranksum(data(1,:),data(2,:));
                    if isfield(stats,'zval')
                        statVal= stats.zval;
                    else
                        statVal = nan; %not provided, this happens if min(nx,ny) < 10 and nx + ny < 20
                    end
                else
                    if p_vartest < alpha %violate variance type
                        testType = 'T2sampleUnequalVar';
                        fprintf('...Running 2-sample t-test with unequal variance ......\n');
                        [h,p,~,stats] = ttest2(data(1,:),data(2,:),'VarType','unequal');
                    else
                        testType = 'T2sampleEqualVar';
                        fprintf('...Running 2-sample t-test with equal variance ......\n');
                        [h,p,~,stats] = ttest2(data(1,:),data(2,:),'VarType','equal');
                    end
                    statVal = stats.tstat;
                end
            end  
            fprintf('     Test Results: test performed: %s, reject null (0not reject) = %d, p = %.4f,  test stats = %.4f\n', testType, h,p,statVal);
        end
        
        function [outliersRmvedData, outlierPresent] = step1_checkOutliers(data, subIDs)
            %Check existence of outliers for data per cell using 3MAD
            %
            % [OUTPUTARGS] 
            %   - outliersRmvedData: same dimension as data but with outliers
            %       masked as missing, used later to run sensitivity
            %       analysis
            %   - outlierPresent: boolean if outlier is present
            % 
            % [INPUTARGS]
            %   - data: 2D matrix data in groups x subjects
            %   - subIDs: cell array of participant IDs in size: group x subjects. OPTIONAL. if provided
            %       will printout who is the outlier, if not provided will 
            %            
            outliers = isoutlier(data'); %operate per column
            outlierPresent = any(outliers,'all');
            if outlierPresent
                if ~isempty(subIDs)
                    fprintf('      Outliers is present in data: %s\n', strjoin(subIDs(outliers)))
                else
                    fprintf('      Outliers is present in data: %s\n', sprintf('%d ', find(outliers'))); %find in the original data dimension
                end
            end
            outliersRmvedData = data';
            outliersRmvedData(outliers) = missing;
            outliersRmvedData = outliersRmvedData'; %transpose back.
        end
        
        function ps = step2_checkNormality(data, saveResAndFigure, savePathPrefix, dataLabel, groupLabels, alpha)
            %Check normality of data. Also plot the QQ plot and histogram for normality
            %visualization. 
            % 
            % [OUTPUTARGS]: 
            %   - ps: matrix of p-values from the sw-test, row = btw
            %   factors, col = within factors.
            % 
            % [INPUTARGS]
            %   - data: 2D or 1D vector of data, group x subjects (1D is
            %       paired)
            %   - saveResAndFigure: boolean whether or not to save figure
            %   - savePathPrefix: string of directory and file prefix to
            %       save figure (e.g.,X:/Results/epoch1_, should append the
            %       suffix we needed right after, e.g., [savePathPrefix
            %       'normFig.png']
            %   - dataLabel: a string prefix to use in the normality plot
            %       figure to know what data is being plotted. 
            %   - groupLables: cell string of the group labels for eeach
            %       rows in the data, used in the norm plot figure to identify
            %       what data from what group is being plotted
            %   - alpha: significance threshold to reject normality. 
            %       OPTIONAL, default 0.05 
            
            if nargin < 6
                alpha = utils.autoStudyConst.alpha_val; %default to 0.05
            end
            f = figure('units','normalized','outerposition',[0 0 1 1]);%('Position', get(0, 'Screensize'));   
            ps = nan(1,size(data,1));
            for i = 1:size(data,1) %per group
                [~,ps(i)] = utils.normalityTestWithFig(data(i,:), ...
                    [dataLabel ' ' groupLabels{i}], subplot(2,size(data,1), i), ...
                        subplot(2,size(data,1), i+size(data,1)), alpha); %row 2 for qq plot
            end
            
            if saveResAndFigure
                set(gcf,'renderer','painters')
                set(findall(gcf,'-property','FontSize'),'FontSize',15)
                saveas(f,[savePathPrefix 'normCheck_' dataLabel])
                saveas(f,[savePathPrefix 'normCheck_' dataLabel '.png'])
            end
        end
        
        function [p_vartest] = homoscedasticity(data, alpha)
            % Helper method to check homoscedasticity for data from the 2
            % groups (applicable for unpaired test only)
            % 
            % [OUTPUTARGS] 
            %   - p_vartest: the varience test p-value
            % 
            % [INPUTARGS]
            %   - data: the 2D matrix input of data.
            %
            
            %vartestn runs equal var test on column, so tranpose first
            p_vartest = vartestn(data','TestType','LeveneAbsolute'); %p>0.05 means not reject null (equal variance), aka it's good
            if p_vartest < alpha
                fprintf('\n') %starts a new line for the warning
                warning('     Data failed equal variance test (no hemogeneity) between the 2 groups, p = %.4f',p_vartest)
            else
                fprintf('     Data pass hemogeneity between the 2 groups, p = %.4f\n',p_vartest)
            end
        end
        
        function sym = checkSymmetry(data, datalabel, saveResAndFigure, savePathPrefix)
            % Helper method to check symmetry of the data round the median
            % (assumption for signed rank test)
            % 
            % [OUTPUTARGS] 
            %   - p_vartest: the varience test p-value
            % 
            % [INPUTARGS]
            %   - data: 1D data (the paired difference)
            %

            f = figure('units','normalized','outerposition',[0 0 1 1]);
            subplot(1,2,1);hold on;
            histogram(data - median(data,'omitnan'),'binwidth',range(data)/10); %see if the middle is at 0?
            xlabel(datalabel)
            ylabel('Count')
            subplot(1,2,2);
            boxplot(data - median(data,'omitnan')); %see if the middle is at 0?
            hold on;
            plot(ones(1,length(data))+0.25,data - median(data),'o');
            % sym = questdlg({'Is the distribution symmetric around the median (0)?'},''); 
            % sym = isequal(sym,'Yes');
            sym = abs(median(data,'omitnan') - 0) < range(data) * 0.1;% treat this as close enough to 0 (+-0.1)
            sgtitle([datalabel ' symmetry around 0 check'])
            if saveResAndFigure
                figure(f)
                set(gcf,'renderer','painters')
                set(findall(gcf,'-property','FontSize'),'FontSize',15)
                saveas(f,[savePathPrefix 'signedRankCheckSym_' dataLabel])
                saveas(f,[savePathPrefix 'signedRankCheckSym_' dataLabel '.png'])
            end
        end
    end
end