classdef twoWayMixedAnova 
    %Main method is the public static methods runWthSensitivity
    %Which runs 2-way mixed anova with full data, and with data after
    %removing outliers.
    %
    % Examples: 
    %     t = table([repmat('OA',length(OAIds),1);repmat('YA',length(OAIds),1)],...
    %     rawPerformance{strcmp(rawPerformance.cond,'S2'),'RCRT'},...
    %     rawPerformance{strcmp(rawPerformance.cond,'S3'),'RCRT'},...
    %     rawPerformance{strcmp(rawPerformance.cond,'W2'),'RCRT'},...
    %     rawPerformance{strcmp(rawPerformance.cond,'W3'),'RCRT'},...
    %     'VariableNames',{'AgeGp','S2','S3','W2','W3'});
    %     t.AgeGp = categorical(cellstr(t.AgeGp));
    %     withinVariable = table([1:4]','VariableNames',{'Task'});
    %     [results_rate, results_rmOutlier_rate] = utils.twoWayMixedAnova.runModelWthSensitivity(t,...
    %         'Correct Alphabet Rate (#/s)', [OAIds,YAIds]', withinVariable, 'W3,W2,S3,S2~AgeGp', saveResAndFigure, [resDir 'alphaRate_']);
    %
    % See also: @secondaryAnalysis.step7_AnalysisSec_DTYAvsOA and @secondaryAnalysis.Step6_AnalysisSec_KinematicsYAvsOA.m
    % $Author: Shuqi Liu $	$Date: 2025/09/04 11:12:41 $	$Revision: 0.1 $
    % Copyright: Sensorimotor Learning Laboratory 2025
    
    properties (Constant)
    end
    
    methods (Static)       
        
        %Main function to call.
        function [results, results_rmOutlier] = runModelWthSensitivity(t, dataName, Ids, withinVariable, rmMdlEqn, saveResAndFigure, resDir, alpha, checkResNoOutlier)
            % Check assumptions (normality per cell, equal variance of each cell,
            % sphericity, and no significant outliers using 3MAD) of 2-way mixed anova, then
            % perform 2-way mixed anova to get main effect and interactions.
            % If outliers present, will run a sensitivity analysis right away to
            % compare effects of removing outliers.
            % 
            % When severe violations of normality is present, will save a
            % data to run Aligned Rank Test (non-parametric anova) in R.
            % The data will be saved in [resDir 'dataForR.csv']
            %
            % [OUTPUTARGS] 
            %   - results: struct including fields for rm, ranovatbl, and
            %       ranovatblBtw if no severe violation of assumptions
            %       if severe violations, will be a stats object from
            %       anova of fitlme
            %           - rm: the model object for the repeated measure model
            %           - ranovatbl: the 2-way mixed anova table for the within effect and
            %                interactions
            %           - ranovatblBtw: the table object to interpret the btw factor effect.
            %           - posthoc: struct with fields for post-hoc comparison tables
            %           - outlierPresent: boolean indicating if outliers are
            %               present in the dataset input in t
            %           - severeResidNormViolation: boolean, indicating if severe
            %               assumption violation occured. If so, the results will be a
            %               stats object and fitlme will be run.
            %           - rank_severeResidNormViolation: boolean, indicate if severe
            %               residual normality violation occured. 
            %           - p_vartest: boolean, indicating if homoskedasticity is
            %               violated.
            %   - results_rmOutlier: similar as results but for the
            %       sensitivity analysis where outliers are removed. Will
            %       be [] if there was no outlier to begin with.
            %
            % [INPUTARGS]
            %   - t: a table with the data to run 2-way mixed ANOVA, should have 1st
            %       column as the btw btwIdx factor, which should be a categorical variable,
            %       column2-n are data for each of the within subject factor
            %       rows = participants from btwIdx 1, then participants from btwIdx
            %       2,etc. #of rows = # of total participants in all btwIdxs. 
            %       e.g., t = [AgeGp, Pre, Post; OA, 0, 1; OA -0.29597     -0.17327; ....; YA 0.5
            %           0.25; YA 0.115 0.35; ...]
            %   - dataName: string of what kind of data is being plotted
            %       (e.g., SLA, used in graph labels)
            %   - Ids: cell array of strings forthe subjectIds for each row in the table t.
            %   - withinVariable: a table that defines the levels for the facotr that's
            %       within. e.g., withinVariable = table([0
            %       1]','VariableNames',{'Session'}); the withinVariable is a table
            %       with 1 column 2 rows with value 0,1 corresonding to 2 sessions.
            %   - rmMdlEqn: string in Wilkinson notation of regression equation to run
            %       for the repeated measure model. withinIdx ~ btwIdx + covariates e.g., 'Pre,Post~AgeGp'.
            %   - lmeEqn: the full equation for running a general linear
            %       mixed effect model if normality is violated?  e.g.,
            %       ('Response ~ BetweenFactor * WithinFactor + (1|SubjectID)')
            %   - saveResAndFigure: boolean, whether to save results
            %       automatically or not
            %   - resDir: string of the directory to save the figures,
            %       which could also be a directory with file suffix. e.g.,
            %       Results/gait_, so results will be saved as
            %       Results/gait_normalitycheck, etc.
            %   - alpha: OPTIONAL. double representing the reference alpha
            %       value, default 0.05. Overall alpha without worrying
            %       about multiple comparisons.
            %   - checkResNoOutlier: OPTIONAL. boolean representing if should also
            %       run a sensitivity analysis after removing outlier when
            %       outlier is present, default true.
            %       
            % Examples:
            %    t = table([repmat('OA',OAnum,1);repmat('YA',YAnum,1)],[kinData{epoch,2}(:,1);kinData{epoch,3}(:,1)],...
            %         [kinData{epoch,2}(:,2);kinData{epoch,3}(:,2)],...
            %         'VariableNames',{'AgeGp','Pre','Post'});
            %     t.AgeGp = categorical(cellstr(t.AgeGp));
            %     withinVariable = table([0 1]','VariableNames',{'Session'});
            %     [rm, ranovatbl, ranovatblBtw,rm_rmOutlier, ranovatbl_rmOutlier, ranovatblBtw_rmOutlier] = utils.twoWayMixedAnova.runWthSensitivity(t,[OAIds,YAIds]', withinVariable, 'Pre,Post~AgeGp');
            % 
            
            if nargin < 8 || isempty(alpha) || isnan(alpha) 
                alpha = 0.05;
            end
            
            if nargin < 9 || isempty(checkResNoOutlier) || isnan(checkResNoOutlier) 
                checkResNoOutlier = false; %default true
            end
            
            fprintf('\n\n ........................Running 2-way mixed ANOVA for %s ...................\n',dataName)
            
            [results, outliersRmvedData] = utils.twoWayMixedAnova.runModel(t, dataName, Ids, withinVariable, rmMdlEqn, saveResAndFigure, resDir, alpha, true); %last arg: runpost-hoc
                        
            %Run after removing outlier
            if results.outlierPresent && checkResNoOutlier
                fprintf('\n\n       ................Removing outliers now....................')
                resDir = [resDir 'rmdOutlier' filesep]; %start a new directory for the outlier removed results
                if saveResAndFigure && (~isfolder(resDir)) 
                    mkdir(resDir) %create the folder is not exists
                end
                [results_rmOutlier,~] = utils.twoWayMixedAnova.runModel(outliersRmvedData, dataName, Ids, withinVariable, rmMdlEqn, ...
                    saveResAndFigure, resDir, alpha, true); %don't run post-hoc
            else
                results_rmOutlier = [];
            end
        end
    
        %Main helper
        function [results, outliersRmvedData] = runModel(t, dataName, Ids, withinVariable, rmMdlEqn, saveResAndFigure, resDir, alpha, shouldRunPosthoc)
            % Run a 2-way repeated anova model, first check assumptions,
            % then run the model. This runs only the main model, without
            % running the sensitivity analysis where outlier is removed.
            % When severe violations of normality is present, will save a
            % data to run Aligned Rank Test (non-parametric anova) in R.
            % The data will be saved in [resDir 'dataForR.csv']
            % 
            % [OUTPUTARGS] 
            %   - results: struct including fields for rm, ranovatbl, and
            %       ranovatblBtw if no severe violation of assumptions
            %       if severe violations, will be a stats object from
            %       anova of fitlme
            %           - rm: the model object for the repeated measure model
            %           - ranovatbl: the 2-way mixed anova table for the within effect and
            %                interactions
            %           - ranovatblBtw: the table object to interpret the btw factor effect.
            %           - posthoc: post hoc analysis tables for effects
            %                that are significant
            %           - outlierPresent: boolean indicating if outliers are
            %               present in the dataset input in t
            %           - severeResidNormViolation: boolean, indicating if severe
            %               assumption violation occured. If so, the results will be a
            %               stats object and fitlme will be run.
            %           - rank_severeResidNormViolation: boolean, indicate if severe
            %               residual normality violation occured. 
            %           - p_vartest: boolean, indicating if homoskedasticity is
            %               violated.
            %   - outliersRmvedData: data table, same format as t but with
            %       values set to missing for outliers
            %
            % [INPUTARGS] see @ twoWayMixedAnova.runWthSensitivity
            %   - shouldRunPosthoc: boolean to run post-hoc analysis or not.
            %       
            
            if nargin < 9 || isempty(shouldRunPosthoc) || isnan(shouldRunPosthoc)
                shouldRunPosthoc = false; %default false.
            end
            
            if nargin < 8 || isempty(alpha) || isnan(alpha) 
                alpha = 0.05;
            end
            
            %initialize return variables.
            results = struct();
            
            utils.twoWayMixedAnova.step1_visualizeData(t, dataName, saveResAndFigure, resDir);
            [outliersRmvedData, results.outlierPresent] = utils.twoWayMixedAnova.step2_checkOutliers(t, Ids);
            
            fprintf('\n') %create a gap in print out to see normality results now.
            %first make a new directory for the normality plot results
            normalityResDir = [resDir 'normCheck' filesep];
            if saveResAndFigure && (~isfolder(normalityResDir))
                mkdir(normalityResDir);
            end
            p_norm = utils.twoWayMixedAnova.step3_checkNormality_perCell(t, saveResAndFigure, [normalityResDir dataName 'raw_'],'rawData');
%             p_norm = utils.twoWayMixedAnova.step3_checkNormality_subMean_pairWiseDiff(t, saveResAndFigure, resDir);
            fprintf('\n') %create a gap in print out to see homogeneity results now.
            results.p_vartestPercell = utils.twoWayMixedAnova.step4_homoscedasticity_perCell(t);
            fprintf('Homoscedasticity test p=%.4f\n',results.p_vartestPercell);
%             p_vartest = utils.twoWayMixedAnova.step4_homoscedasticity_subMeans(t); 

            fprintf('\n.......Running classic ANOVA first to check for residual normality.......\n')
            [results.rm, results.ranovatbl, results.ranovatblBtw, results.tbl_mauchly, results.posthoc, results.residual] = utils.twoWayMixedAnova.step5_anovaAndSphericity(t, withinVariable, rmMdlEqn, alpha, shouldRunPosthoc); 
            p_norm_res = utils.twoWayMixedAnova.step3_checkNormality_perCell(results.residual, saveResAndFigure, [normalityResDir dataName 'residual_'],'residual'); %save with residual_ tag, and last arg: figure title residual
            
            if any(p_norm < 0.01,'all')
                fprintf('.......Severe (p < 0.01) violation of normality in the raw data per cell.\n')
            else
                fprintf('.......No severe (p < 0.01) violation of normality in the raw data per cell.\n')
            end
            
            %for now ignore vartest results since we have balanced design
            % if any(p_norm < 0.01)% || p_vartest < 0.01 %handle severe deviations of normality, 
            if any(p_norm_res < 0.01,'all')
                % this threshold is rather arbitrary and is different than
                % the alphae for significance comparison later. use a
                % smaller alpha for "severe" deviation
                results.severeResidNormViolation = true;
                fprintf('\n\n.......Severe (p < 0.01) violation of normality in the classic ANOVA residual per cell.\n......... So will run LME and Rank model now.......\n\n')
                %Aligned Rank Transform (ART) procedure then performs an ANOVA
                %no native way to do it in matlab. So prepare data to run
                %it in R
                dataTable = utils.prepDataForR(t, Ids', saveResAndFigure, resDir,'');
                                
                %Attempt to run LME which is more robust to normality
                %violations
                results.lme = fitlme(dataTable,'data ~ btwLabel * withinLabel + (1|subjectId)');
                %The output is interpreated as: intercept = control group
                %mean at time point 0 (e.g., OA pre)
                %btwLabel_1: difference between group1 vs group0 (ref
                %group) at time 0 (e.g., OA vs YA at pre)
                %btwLabel_2: difference btw group 2 vs group0 at time 0
                %....
                %withinLabel_1: time 1 vs time 0 in the reference group
                %(e.g., OA pre vs OA train1)
                %....
                %btwLabel_1:withinLabel_1: the added effect of group1 vs
                %reference group at time point1 (e.g., btwLabel_YA:withinLabel_Train1 
                % represents the difference of YA train1 vs OA (reference group) train 1)
                %If any btwLabel_1:withinLabel_1 is significant, means the
                %time trajectory differs btw the 2 groups (interaction)
                %However, if non of btwLabel_1:withinLabel_1 term is
                %significant, it's possible the anova below will still give
                %a significant interaction results, which means that no
                %single interaction is significant but the interaction is
                %distributed across multiple time contrast (there is difference across the whole set of parameters
                %or whole trajectory but not at a specific parameter). 
                results.lmeAnova = anova(results.lme);
                %can interpret output here for main effect within, btw, and
                %interaction, and compare if this is consistent with the
                %classic ANOVA.
                                               
                %Attemp to do rank-based ANOVA
                %(following come from chatgpt not sure if it's correct)
                dataRank = tiedrank(dataTable.data);
                %put the rank back into the original table
                t_ranked = t;
                t_ranked{:,2:end} = reshape(dataRank,length(Ids),[]);
                [results.rank_rm, results.rank_ranovatbl, results.rank_ranovatblBtw, results.tbl_mauchly, results.rank_posthoc, results.rank_residual] = utils.twoWayMixedAnova.step5_anovaAndSphericity(t_ranked, withinVariable, rmMdlEqn, alpha, shouldRunPosthoc); 
                p_norm_res_rank = utils.twoWayMixedAnova.step3_checkNormality_perCell(results.rank_residual, saveResAndFigure, [normalityResDir dataName 'residual_rank_'],'residual rank');
                results.rank_severeResidNormViolation = any(p_norm_res_rank < 0.01,'all');
            else
                % if deviation but > 0.01, assume robustness of the methods
                % and do regular anova still.
                results.severeResidNormViolation = false;
                fprintf('.......No severe (p < 0.01) violation of normality in the classic ANOVA residual per cell\n')
            end
        end
        
        function f = step1_visualizeData(t, dataName, saveResAndFigure, savePathPrefix)
            %Visualize the data first to see what kind of effects we are
            %looking at. Plot the box plot per cell of data, and connecting
            %lines for within subject factors
            %
            %[OUTPUTARGS]: f = figure handle
            %
            %[INPUTARGS]
            % - t: data table. 
            % - dataName: string of the data name used in y-axis label
            % - saveResAndFigure: boolean whether or not to save figure
            % - savePathPrefix: string of directory and file prefix to
            %       save figure (e.g.,X:/Results/epoch1_, should append the
            %       suffix we needed right after, e.g., [savePathPrefix
            %       'normFig.png']
            %
            % see @runWthSensitivity
            %
            f(1) = figure('units','normalized','outerposition',[0 0 1 1]);%('Position', get(0, 'Screensize'));
            sgtitle([dataName ' ByBtwFactor']);
            btwLabels = unique(t{:,1}); %categorical
            withinLabels = t.Properties.VariableNames(2:end);
            %prepare data into the format desired to create boxplotbygroup,
            %1xm array for m boxes per group, within each cell is n column
            %= n groups, i.e., supply data across groups per cell and
            %requires same sample size for 1st bar of each group (seems
            %like a weird way to feed the data)
            data = cell(1,length(withinLabels)); 
            for j = 1:length(withinLabels)
                d = [];
                for i = 1:length(btwLabels)
                    d(:,i) = t{t{:,1} == btwLabels(i),j+1}; %find sections of data that are for a given group
                    %get all columns except for col1 (labels)
                    %use {} to get matrix instead of table
                end
                data{j} = d;
            end
            boxplotGroup(data, 'primaryLabels',withinLabels,'secondaryLabels',cellstr(btwLabels));
            
            %now find data to do scatter
            hold on; jitter = 0.1;
            dataPerGp = cell(1,length(btwLabels));
            for i = 1:length(btwLabels)
                dataPerGp{i} = t{t{:,1} == btwLabels(i),2:end}; %sub x within
                %they are in location 1:7, then 9:16 with a gap of 1 in btw
                plot([1:length(withinLabels)]+jitter + (i-1) * (length(withinLabels)+1),dataPerGp{i}','.-','Color',[0.7 0.7 0.7],'MarkerSize',20);
            end
            
            f(2) = figure('units','normalized','outerposition',[0 0 1 1]);%('Position', get(0, 'Screensize'));
            boxplotGroup(dataPerGp, 'primaryLabels',cellstr(btwLabels),'secondaryLabels',withinLabels);
            sgtitle([dataName ' ByWithinFactor']);

            for fIdx = 1:numel(f)
                figure(f(fIdx)); %bring to focus
                ylim([min(t{:,2:end},[],'all'), max(t{:,2:end},[],'all')])
                ylabel(dataName)
                set(findall(gcf,'-property','FontSize'),'FontSize',15)
            end
            if saveResAndFigure
                figure(f(1));
                set(gcf,'renderer','painters')
                saveas(f(1),[savePathPrefix 'boxPlotByBtwFactor'])
                saveas(f(1),[savePathPrefix 'boxPlotByBtwFactor.png'])
                
                figure(f(2));
                set(gcf,'renderer','painters')
                saveas(f(2),[savePathPrefix 'boxPlotByWithinFactor'])
                saveas(f(2),[savePathPrefix 'boxPlotByWithinFactor.png'])
            end
        end
        
        function [outliersRmvedData, outlierPresent] = step2_checkOutliers(t, Ids)
            %Check existence of outliers for data per cell using 3MAD
            %
            % [OUTPUTARGS] 
            %   - outliersRmvedData: same dimension as t but with outliers
            %       masked as missing, used later to run sensitivity
            %       analysis
            %   - outlierPresent: boolean if outlier is present
            % 
            % [INPUTARGS]
            %   - see twowayMixedAnova.runWthSensitivity
            %   - t: data table
            %   - Ids: cell array of IDs for all the data, 1 per row in the
            %         table
            
            btwLabels = unique(t{:,1});
            withinLabels = t.Properties.VariableNames(2:end);
            outlierPresent = false;
            
            outliersRmvedData = t;
            for btwIdx = 1:length(btwLabels)
                btwFactor = btwLabels(btwIdx);
                rowIdx = t{:,1}==btwFactor;
                for withinIdx = 1:length(withinLabels)                    
                    data = t{rowIdx,withinIdx+1}; %categorical comparison can use ==, column index offset by 1 since column1 is btw labels.
                    outliers = isoutlier(data); %offset column by 1, to never rmv col1
                    if any(outliers)
                        outlierPresent = true;
                        outlierIds = Ids(rowIdx); %first get current group and session id
                        outlierIds = outlierIds(outliers); %indexing within them to get the outlier id
                        fprintf('      Outliers is present in data for btwFactor: %s, withinFactor: %s, outlier: %s\n',btwFactor, withinLabels{withinIdx}, strjoin(outlierIds))

                        outlierLocInT = false(height(t),1); %find the index of these outliers in the original table dimension so we can mask them out as missing.
                        outlierLocInT(rowIdx) = outliers;
                        outliersRmvedData{outlierLocInT,withinIdx+1} = missing; %set the outlier data as missing
                    end
               end
            end
        end
        
        function ps = step3_checkNormality_perCell(t, saveResAndFigure, savePathPrefix, titlePrefix)
            %Check normality of data per cell.
            %Also plot the QQ plot and histogram for normality
            %visualization. 
            %1 figure per group, each subplot is for each within levels
            % 
            % [OUTPUTARGS]: 
            %   - ps: matrix of p-values from the sw-test, row = btw
            %   factors, col = within factors.
            % 
            % [INPUTARGS]
            %   - t: data table
            %   - saveResAndFigure: boolean whether or not to save figure
            %   - savePathPrefix: string of directory and file prefix to
            %       save figure (e.g.,X:/Results/epoch1_, should append the
            %       suffix we needed right after, e.g., [savePathPrefix
            %       'normFig.png']
            %   - titlePrefix: a string prefix to use in the normality plot
            %       figure to know what data is being plotted. OPTIONAL,
            %       default ''
            %
            % [see also] @twowayMixedAnova.runWthSensitivity
            
            if nargin < 4
                titlePrefix = ''; %default no figure title prefix
            end
            
            btwLabels = unique(t{:,1});
            withinLabels = t.Properties.VariableNames(2:end);
            ps = nan(length(btwLabels),length(withinLabels));
            
            for btwIdx = 1:length(btwLabels)
                btwFactor = btwLabels(btwIdx);
                rowIdx = t{:,1}==btwFactor;
                fs(btwIdx) = figure('units','normalized','outerposition',[0 0 1 1]);%('Position', get(0, 'Screensize'));
                
                for withinIdx = 1:length(withinLabels)                    
                    data = t{rowIdx,withinIdx+1}; %categorical comparison can use ==, column index offset by 1 since column1 is btw labels.
                    [~,ps(btwIdx,withinIdx)] = utils.normalityTestWithFig(data, [titlePrefix ' ' char(btwLabels(btwIdx)) ' ' withinLabels{withinIdx}], subplot(2,length(withinLabels), withinIdx), ...
                        subplot(2,length(withinLabels), length(withinLabels) + withinIdx)); %row 2 for qq plot
                end
                
                sgtitle([titlePrefix ' ' char(btwFactor)])
                if saveResAndFigure
                    set(gcf,'renderer','painters')
                    set(findall(gcf,'-property','FontSize'),'FontSize',15)
                    saveas(fs(btwIdx),[savePathPrefix 'normCheck_byCell_' char(btwFactor)])
                    saveas(fs(btwIdx),[savePathPrefix 'normCheck_byCell_' char(btwFactor) '.png'])
                end
            end
        end
        
        function ps = step3_checkNormality_subMean_pairWiseDiff(t, saveResAndFigure, savePathPrefix)
            %Check normality of data residual by first check normality of subject means 
            %across all levels of the within subject factor, check for each
            %level in between subject factor.
            %Then check normality for subject-pair wise difference for each
            %pari across all levels in groups (B1 vs B2, B1 vs B3, etc.)
            %Also plot the QQ plot and histogram for normality
            %visualization. One figure per group, each figures has 2 rows where 1 row is histogram and
            %2nd row is QQ plot, 1 column per within subject factor.
            %Run this to get arguments needed for the homoskedasticity step
            % 
            % [OUTPUTARGS]: 
            %   - ps: vector of p-values from the sw-test, first for the
            %       subject mean per btw factor, then pair-wise
            %       difference per btw facotr.
            % 
            % [INPUTARGS]
            %   - t: data table
            %   - saveResAndFigure: boolean whether or not to save figure
            %   - savePathPrefix: string of directory and file prefix to
            %       save figure (e.g.,X:/Results/epoch1_, should append the
            %       suffix we needed right after, e.g., [savePathPrefix
            %       'normFig.png']
            %
            % [see also] @twowayMixedAnova.runWthSensitivity
            
            btwLabels = unique(t{:,1});
            withinLabels = t.Properties.VariableNames(2:end);
            ps = [];
            %will have # levels in A + b chooses 2 number of data to check
            %for.
            fs(1) = figure('units','normalized','outerposition',[0 0 1 1]);%('Position', get(0, 'Screensize'));
            sgtitle('SubMean Normality per leve in Btw Factor')
            totalCols = length(btwLabels);
            for btwIdx = 1:length(btwLabels)
                btwFactor = btwLabels(btwIdx);
                rowIdx = t{:,1}==btwFactor;
                %get subject mean for this group (I.e., btw factor)
                data = mean(t{rowIdx,2:end},2);
                [hn_sw,ps(btwIdx)] = utils.normalityTestWithFig(data, [char(btwFactor) ' SubMean'], ...
                    subplot(2,totalCols, btwIdx),subplot(2,totalCols, totalCols+btwIdx)); %row 2 for qq plot
            end     
            
            pairwiseOpts = nchoosek(1:length(withinLabels) ,2);
            figNum = 2; fs(figNum) = figure('units','normalized','outerposition',[0 0 1 1]);%('Position', get(0, 'Screensize'));
            sgtitle('PairWise Difference Normality')
            totalCols = 8;
            for pairIdx = 1:size(pairwiseOpts,1)                   
                data = t{:,pairwiseOpts(pairIdx,:)+1}; %categorical comparison can use ==, column index offset by 1 since column1 is btw labels.
                data = diff(data,1,2);
                if pairIdx > totalCols*(figNum-1) %start a new figure
                    figNum = figNum+1; fs(figNum) = figure('units','normalized','outerposition',[0 0 1 1]);%('Position', get(0, 'Screensize'));
                    sgtitle('PairWise Difference Normality')
                end
                [hn_sw,ps(end+1)] = utils.normalityTestWithFig(data, ['Pair' num2str(pairwiseOpts(pairIdx,:))], ...
                    subplot(2,totalCols, mod(pairIdx-1,totalCols)+1),subplot(2,totalCols, totalCols+mod(pairIdx-1,totalCols)+1)); %row 2 for qq plot
            end

            if saveResAndFigure
                for f = 1:length(figNum)
                    figure(fs(f));
                    set(gcf,'renderer','painters')
                    set(findall(gcf,'-property','FontSize'),'FontSize',15)
                    if f == 1
                        saveas(fs(f),[savePathPrefix 'normCheck_btwnFac_subMean'])
                        saveas(fs(f),[savePathPrefix 'normCheck_btwnFac_subMean.png'])
                    else
                        saveas(fs(f),[savePathPrefix 'normCheck_withinFac_pairwise_set' num2str(f)])
                        saveas(fs(f),[savePathPrefix 'normCheck_withinFac_pairwise_set' num2str(f) '.png'])
                    end
                end
            end
        end
        
        function [p_vartest] = step4_homoscedasticity_perCell(t)
            % Helper method to check homoscedasticity for all pair-wise
            % difference across levels in groups
            % 
            % [OUTPUTARGS] 
            %   - p_vartest: the varience test p-value
            % 
            % [INPUTARGS]
            %   - t: data table
            %
            % [see also] @twowayMixedAnova.runWthSensitivity
            
            %Now test for equal variance, assume equal sample size.
            btwLabels = unique(t{:,1});
            withinLabels = t.Properties.VariableNames(2:end);
            data = []; %subId x (within x group), 1 column = data per cell
            for btwIdx = 1:length(btwLabels)
                btwFactor = btwLabels(btwIdx);
                rowIdx = t{:,1}==btwFactor;
                for withinIdx = 1:length(withinLabels)                    
                    data(:,end+1) = t{rowIdx,withinIdx+1}; %categorical comparison can use ==, column index offset by 1 since column1 is btw labels.
                end
            end
            
            p_vartest = vartestn(data,'TestType','LeveneAbsolute'); %p>0.05 means not reject null (equal variance), aka it's good
            if p_vartest < 0.05
                warning('     Data failed equal variance test (no hemogeneity) per cell, p = %.4f',p_vartest);
            else
                fprintf('     Data pass hemogeneity per cell, p = %.4f\n',p_vartest)
            end
        end   
        
        function [p_vartest] = step4_homoscedasticity_subMeans(t)
            % Helper method to check homoscedasticity of subject means
            % 
            % [OUTPUTARGS] 
            %   - p_vartest: the varience test p-value
            % 
            % [INPUTARGS]
            %   - t: data table
            %
            % [see also] @twowayMixedAnova.runWthSensitivity
            
            %Now test for equal variance, assume equal sample size.
            btwLabels = unique(t{:,1});
            data = [];
            for btwIdx = 1:length(btwLabels)
                btwFactor = btwLabels(btwIdx);
                rowIdx = t{:,1}==btwFactor;
                %get subject mean for this group (I.e., btw factor)
                data(:,btwIdx) = mean(t{rowIdx,2:end},2);
            end   
            
            p_vartest = vartestn(data,'TestType','LeveneAbsolute'); %p>0.05 means not reject null (equal variance), aka it's good
            if p_vartest < 0.05
                warning('     Data failed equal variance test (no hemogeneity) for subject means across all within factor levels, p = %.4f',p_vartest);
            else
                fprintf('     Data pass hemogeneity for subject means across all within factor levels, p = %.4f\n',p_vartest)
            end
        end     
        
        function [rm, ranovatbl, ranovatblBtw, tbl_mauchly, posthoc, residual] = step5_anovaAndSphericity(t, withinVariable, rmMdlEqn, alpha, shouldRunPosthoc)
            % Helper method to perform 2-way mixed anova to get main effect and interactions.
            % 
            % [OUTPUTARGS] 
            %   - rm: the model object for the repeated measure model
            %   - ranovatbl: the 2-way mixed anova table for the within effect and
            %       interactions
            %   - ranovatblBtw: the table object to interpret the btw factor effect.
            %   - posthoc: struct with table for multiple comparisons for
            %       post-hoc. Fields could include: if there is sig interaction, will have interacWtnByBtw, interactBtwByWithin
            %       if sig main effect of wthin factor will have: mainWithin
            %       if sig main effect of btw factor will have: mainBtw
            %       posthocRan: boolean indicating if the post was ran. if
            %       true and other fields empty, means nothing significant.
            %   - residual: residuals (predicted vs actual y value per
            %       cell), organized in the same format as the input table t 
            %       (1st column = group, 2nd-nth=residual of yhat-y in those cells.
            %
            % [INPUTARGS]
            %   - t, withinVariable, rmMdlEqn: see twowayMixedAnova.runWthSensitivity
            
            if nargin < 4
                alpha = 0.05; %default, this is the overall alpha without worrying about the multiple comparisons
            end
            
            if nargin < 5
                shouldRunPosthoc = false; %default no post-hoc to save time
            end
            % Analysis 1.5.3. Now run the model for 2 way mixed ANOVA
            rm = fitrm(t,rmMdlEqn,'WithinDesign',withinVariable);

            %residual is not implemented
            yhat = predict(rm, t);
            residual = t; %follow the same table format as the data.
            residual{:,2:end} = t{:,2:end} - yhat;
            
            %Perform Mauchly’s Test of Sphericity: The regular p-value calculations in the repeated measures anova (ranova) are accurate 
            %if the theoretical distribution of the response variables have compound symmetry. 
            %This means that all response variables have the same variance, and each pair of response 
            %variables share a common correlation
            tbl_mauchly = mauchly(rm);
            if tbl_mauchly.W
%                 fprintf('\n') %start a new line for the warning, warning will by default have \n in the end but not in the beginning. So after the warning we will have an empty line bc I always start the print message with a \n
                warning('Sphericity violated, p = %.4f. Should look at the corrected p-value',tbl_mauchly.pValue);
            else
                fprintf('Sphericity passed, p = %.4f\n',tbl_mauchly.pValue)
            end

            % Run the 2-way mixed anova to look at main (within) effect and
            % interaction
            fprintf('\nLook at the following table for the main within subject effect and interaction.')
            ranovatbl = ranova(rm) 
            % The example online seems weird. The best interpretation I came up is
            % below
            %this prints out the main test for interactions. Can interprate the p-value here for Age:Session
            %If interaction is significant, should proceed to test for simple main effects (btwIdx difference while fixing the value of the other category)
            %If interaction not significant, can interpret (Intercept):Session as
            %the main effect for within subject facotr (session)
            %the interaction test is equivalent to unpaired t-test of the difference:
            %(pvalue should be the same and t-stat and F-stats are related through a conversion equaiton)
            % [h,p,ci,tstat] = ttest2(kinData{epoch,2}(:,1) - kinData{epoch,2}(:,2),kinData{epoch,3}(:,1)-kinData{epoch,3}(:,2))
                
            %then look at the between subject factor
            fprintf('\nLook at the following table for the between subject factor main effect.')
            ranovatblBtw = ranova(rm,'WithinModel',withinVariable.Properties.VariableNames{1}) 
            %focus on the row for AgeGp that would be the p-value for the main effect of age, notice that the (Intercept):Session and
            %AgeGp:Session will have different values but don't read these p-values, they are not present in SPSS or python (ignore bottom 3 rows)

            %if there is an interaction, now report simple main effects (compare btwIdxs
            %at each withinIdx point, or withinIdx within each btwIdx, the Session effect calculated from the mixed 2way
            %anova model now becomes inaccurate, not sure why)
            %in my example, simple mean effect is for each withinIdx point: 
            % [h,p,ci,tstat]=ttest2(kinData{epoch,2}(:,2),kinData{epoch,3}(:,2))
            % [h,p,ci,tstat]=ttest2(kinData{epoch,2}(:,1),kinData{epoch,3}(:,1))
           
            if shouldRunPosthoc
                posthoc = utils.twoWayMixedAnova.runPosthoc(t, rm, ranovatbl, ranovatblBtw, withinVariable, tbl_mauchly, alpha);
                posthoc.posthocRan = true;
            else
                posthoc = struct(); %return empty
                posthoc.posthocRan = false;
            end
        end
        
        function posthoc = runPosthoc(t, rm, ranovatbl, ranovatblBtw, withinVariable, tbl_mauchly, alpha)
            %Perform post-hoc comparisons based on what effects were
            %significant
            %adj_p if nan means they are rejected and adjsuted value not
            %computed (early stopping)
            if tbl_mauchly.W %sphericity violated look at corrected one
                inter_p = ranovatbl.pValueGG(2); %row2 is interaction, row 1 is within effect
                within_p = ranovatbl.pValueGG(1);        
                btw_p = ranovatblBtw.pValueGG(2); %row 2 is the group effect
            else
                inter_p = ranovatbl.pValue(2); %row2 is interaction, row 1 is within effect
                within_p = ranovatbl.pValue(1);        
                btw_p = ranovatblBtw.pValue(2); %row 2 is the group effect
            end
            
            posthoc = struct();
            if inter_p < alpha %significant interaction do post-hoc per level, all pairs in both A and B
                %this line does for each btw level, compare all pairs for
                %within, e.g. multcompare(rm,'Session','By','AgeGp')
                posthoc.interacWtnByBtw = multcompare(rm,withinVariable.Properties.VariableNames{1},'By',t.Properties.VariableNames{1},'ComparisonType','lsd'); 
                %Use Least significant difference (LSD) to get uncorrected p-value since I will be doing corrections for them later on manually
                %otherwise I will be overcorrecting the results.
                
                %now this does for each session, compare age groups (btw
                %factors) e.g.,multcompare(rm,,'AgeGp','By','Session','By')
                posthoc.interactBtwByWithin = multcompare(rm,t.Properties.VariableNames{1},'By',withinVariable.Properties.VariableNames{1},'ComparisonType','lsd');
                p_valsAll = [posthoc.interacWtnByBtw.pValue;posthoc.interactBtwByWithin.pValue];
            else
                p_valsAll = [];
                %check for main effect only if no significant interactions
                if within_p < alpha && height(withinVariable) > 2 %sig within and more than 2 groups
                    posthoc.mainWithin = multcompare(rm,withinVariable.Properties.VariableNames{1},'ComparisonType','lsd'); %the output table has repeats. session0vs1, then 1 vs0
                    p_valsAll = [p_valsAll;posthoc.mainWithin.pValue];
                end
                btwLevels = unique(t{:,1});
                if btw_p < alpha && length(btwLevels) > 2 %sig btw and more than 2 groups
                    posthoc.mainBtw = multcompare(rm,t.Properties.VariableNames{1},'ComparisonType','lsd'); %use header of column1 (group name labels), the output table has repeats, gp1 vs 2, then gp2 vs 1
                    p_valsAll = [p_valsAll;posthoc.mainBtw.pValue];
                end
            end    

            % Apply Holm-Bonferroni (family wise error rate FWER) and
            % Benjamini-Hochberg (false discovery rate, FDR)
            %both of these will stop early, check adjsuted values at the stop criteria and have the others
            %as nan or not significant.
            %HB: only continue if p < threshold, otherwise exist (the
            %1st time where p >= threshold, we will exist)
            %BH: the max k where adjusted < threshold, anything above
            %is considered accepted (even if the adjusted >=
            %threshold), anything after the k is considered rejected.
            [p_sorted, idx] = sort(p_valsAll); %default sorts from min to max.
            m = numel(p_valsAll);
            adj_p = nan(size(p_valsAll));
            adj_p_bh = adj_p;           
            
            %Do Holm-Bonferroni 
            %Control for family-wise error rate (FWER) at alpha, 
            %(risk of one or more false positive = type I error is at most alpha).
            %or risk of making any mistake of false positive is at most alpha
            %Similar to simple bonferroni, but with lower increase in Type II
            %error (false negative)
            %for m tests, adjusted significance level if alpha/m,
            %alpha/(m-1) from smallest to max p. Compare small to
            %larger p with sequentially less tringent adjsuted values
            %(smallest p, most strict threshold). 
            for k = 1:m
                %k = 1, min p is corrected by m; k = m, max p is
                %corrected by 1
                adj_p(idx(k)) = p_sorted(k) * (m - k + 1);
                if adj_p(idx(k)) >= alpha %exist
                    break
                end
            end

            % Do Benjamini-Hochberg (false discovery rate, FDR)
            %Control for false discovery rate, proportion of false
            %positives is controlled at alpha (can make many mistakes
            %as long as it's < alpha%)
            %sort p from min to max, critical value is (k/m) * alpha
            %where k = rank, m = total # of ps.
            %adjuted p = pm/k where m = total # of comparisons, and k =
            %current ranking. Find the ps <= k/m * alpha, control for
            %porportion of false positive at alpha among all tests
            for k = 1:m
                %k=1, min p corrected by m, k = m, max p corrected by 1
                adj_p_bh(idx(k)) = p_sorted(k) * m/k;
            end
            kmax = find(adj_p_bh(idx) < alpha,1,'last');
            adj_p_bh(idx(kmax+1:end)) = nan; %set the ones above the cut off to nan.
               
            % Attach corrected p-values back to tables
            if inter_p < alpha 
                posthoc.interacWtnByBtw.adjpFWER = adj_p(1:height(posthoc.interacWtnByBtw));
                posthoc.interactBtwByWithin.adjpFWER = adj_p(height(posthoc.interacWtnByBtw)+1:end);
                posthoc.interacWtnByBtw.adjpFDR = adj_p_bh(1:height(posthoc.interacWtnByBtw));
                posthoc.interactBtwByWithin.adjpFDR = adj_p_bh(height(posthoc.interacWtnByBtw)+1:end);
            else
                if within_p < alpha && height(withinVariable) > 2 %sig within and more than 2 groups
                    posthoc.mainWithin.adjpFWER = adj_p(1:height(posthoc.mainWithin));
                    posthoc.mainWithin.adjpFDR = adj_p_bh(1:height(posthoc.mainWithin));
                end
                btwLevels = unique(t{:,1});
                if btw_p < alpha && length(btwLevels) > 2 %sig btw and more than 2 groups
                    posthoc.mainBtw.adjpFWER = adj_p(height(posthoc.mainWithin)+1:end);
                    posthoc.mainBtw.adjpFDR = adj_p_bh(height(posthoc.mainWithin)+1:end);
                end
            end
            posthoc.alpha = alpha;
        end
        
%         @obsolete
        function [outliersRmvedData, cellIds] = step2_checkNormalityOutliers_perCell_obsolete(t, Ids, saveResAndFigure, savePathPrefix)
            %Check normality of data residual by first check normality of subject means 
            %across all levels of the within subject factor, check for each
            %level in between subject factor.
            %Then check normality for subject-pair wise difference for each
            %pari across all levels in groups (B1 vs B2, B1 vs B3, etc.)
            %Check existence of outliers for data per cell using 3MAD
            %Also plot the QQ plot and histogram for normality
            %visualization. One figure per group, each figures has 2 rows where 1 row is histogram and
            %2nd row is QQ plot, 1 column per within subject factor.
            %Run this to get arguments needed for the homoskedasticity step
            % 
            % [OUTPUTARGS] 
            %   - outliersRmvedData: same dimension as t but with outliers
            %       masked as missing, used later to run sensitivity
            %       analysis
            %   - cellIds: 2D matrix of integer Ids to distinguish data from different
            %       cells, used in equalvar test (factor1xfactor2 combinations), same size as t
            %       without the 1st column (btw factor labels), will be
            %       used in the next step to run equal var test
            % 
            % [INPUTARGS]
            %   - see twowayMixedAnova.runWthSensitivity
            % 

            btwLabels = unique(t{:,1});
            withinLabels = t.Properties.VariableNames(2:end);
            
            outliersRmvedData = t;
            cellIds = nan(height(t),size(t,2)-1); %1:n for each cell (within x btw combinations) to test for equal variance across all group combinations)
            cellId = 1; %start at one, this behaves like a counter
            for btwIdx = 1:length(btwLabels)
                btwFactor = btwLabels(btwIdx);
                rowIdx = t{:,1}==btwFactor;
                f = figure('units','normalized','outerposition',[0 0 1 1]);%('Position', get(0, 'Screensize'));
                
                for withinIdx = 1:length(withinLabels)                    
%                     [h_normality,p_normality] = swtest(data);
%                     if h_normality %0 is normal, 1 is reject = not normal
%                         warning('\nData not normal for btwFactor: %s, withinFactor: %s, p = %.4f',btwFactor, withinLabels{withinIdx},p_normality)
%                     else
%                         fprintf('\nData pass normal for btwFactor: %s, withinFactor: %s, p = %.4f',btwFactor, withinLabels{withinIdx},p_normality)
%                     end

                    data = t{rowIdx,withinIdx+1}; %categorical comparison can use ==, column index offset by 1 since column1 is btw labels.
                    [hn_sw,p_sw] = utils.normalityTestWithFig(data, [withinLabels{withinIdx}], subplot(2,length(withinLabels), withinIdx), ...
                        subplot(2,length(withinLabels), length(withinLabels) + withinIdx)); %row 2 for qq plot
                    
                    outliers = isoutlier(data); %offset column by 1, to never rmv col1
                    if any(outliers)
                        outlierIds = Ids(rowIdx); %first get current group and session id
                        outlierIds = outlierIds(outliers); %indexing within them to get the outlier id
                        fprintf('      Outliers is present in data for btwFactor: %s, withinFactor: %s, outlier: %s\n',btwFactor, withinLabels{withinIdx}, strjoin(outlierIds))

                        outlierLocInT = false(height(t),1); %find the index of these outliers in the original table dimension so we can mask them out as missing.
                        outlierLocInT(rowIdx) = outliers;
                        outliersRmvedData{outlierLocInT,withinIdx+1} = missing; %set the outlier data as missing
                    end

                    %populate a cell ID that will later be used to distinguish data
                    %from different cells (rowxcol combinations) and we will test
                    %equal variance.
                    cellIds(rowIdx, withinIdx) = cellId;
                    cellId = cellId +1; %increment to move on to next group.
                end
                
                sgtitle(char(btwFactor))
                if saveResAndFigure
                    set(gcf,'renderer','painters')
                    saveas(f,[savePathPrefix 'normCheck_' char(btwFactor)])
                    saveas(f,[savePathPrefix 'normCheck_' char(btwFactor) '.png'])
                end
            end
        end
        
        %@obsolete
        function [rm, ranovatbl, ranovatblBtw] = homoscedasticitySpherecityAnova_perCell_obsolete(t, withinVariable, rmMdlEqn, cellIds)
            % Helper method to check remaining assumptions (equal variance of each cell, sphericity) then
            % perform 2-way mixed anova to get main effect and interactions.
            % If outliers present, will run a sensitivity analysis right away to
            % compare effects of removing outliers.
            % 
            % [OUTPUTARGS] 
            %   - rm: the model object for the repeated measure model
            %   - ranovatbl: the 2-way mixed anova table for the within effect and
            %       interactions
            %   - ranovatblBtw: the table object to interpret the btw factor effect.
            % 
            % [INPUTARGS]
            %   - see twowayMixedAnova.runWthSensitivity
            %   - cellIds: 2D matrix of integer Ids to distinguish data from different
            %       cells, used in equalvar test (factor1xfactor2 combinations), same size as t
            %       without the 1st column (btw factor labels)
            % 
            
            %Now test for equal variance. since different sample size, put them all
            %into a column vector and provide another array for btwIdx assignment.
            data = reshape(t{:,2:end},[],1); %1 column of data
            cellIds = reshape(cellIds,[],1);
            p_vartest = vartestn(data,cellIds,'TestType','LeveneAbsolute'); %p>0.05 means not reject null (equal variance), aka it's good
            if p_vartest < 0.05
                warning('     Data failed equal variance test (no hemogeneity), p = %.4f\n',p_vartest);
            else
                fprintf('     Data pass hemogeneity, p = %.4f\n',p_vartest)
            end

            % Analysis 1.5.3. Now run the model for 2 way mixed ANOVA
            rm = fitrm(t,rmMdlEqn,'WithinDesign',withinVariable)

            %Perform Mauchly’s Test of Sphericity: The regular p-value calculations in the repeated measures anova (ranova) are accurate 
            %if the theoretical distribution of the response variables have compound symmetry. 
            %This means that all response variables have the same variance, and each pair of response 
            %variables share a common correlation
            tbl_mauchly = mauchly(rm);
            if tbl_mauchly.W
                warning('Sphericity violated, p = %.4f. Should look at the corrected p-value',tbl_mauchly.pValue);
            else
                fprintf('Sphericity passed, p = %.4f\n',tbl_mauchly.pValue)
            end

            % Run the 2-way mixed anova to look at main (within) effect and
            % interaction
            ranovatbl = ranova(rm) 
            % The example online seems weird. The best interpretation I came up is
            % below
            %this prints out the main test for interactions. Can interprate the p-value here for Age:Session
            %If interaction is significant, should proceed to test for simple main effects (btwIdx difference while fixing the value of the other category)
            %If interaction not significant, can interpret (Intercept):Session as
            %the main effect for within subject facotr (session)
            %the interaction test is equivalent to unpaired t-test of the difference:
            %(pvalue should be the same and t-stat and F-stats are related through a conversion equaiton)
            % [h,p,ci,tstat] = ttest2(kinData{epoch,2}(:,1) - kinData{epoch,2}(:,2),kinData{epoch,3}(:,1)-kinData{epoch,3}(:,2))

            %then look at the between subject factor
            ranovatblBtw = ranova(rm,'WithinModel',withinVariable.Properties.VariableNames{1}) 
            %focus on the row for AgeGp that would be the p-value for the main effect of age, notice that the (Intercept):Session and
            %AgeGp:Session will have different values but don't read these p-values, they are not present in SPSS or python (ignore bottom 3 rows)

            %if there is an interaction, now report simple main effects (compare btwIdxs
            %at each withinIdx point, or withinIdx within each btwIdx, the Session effect calculated from the mixed 2way
            %anova model now becomes inaccurate, not sure why)
            %in my example, simple mean effect is for each withinIdx point: 
            % [h,p,ci,tstat]=ttest2(kinData{epoch,2}(:,2),kinData{epoch,3}(:,2))
            % [h,p,ci,tstat]=ttest2(kinData{epoch,2}(:,1),kinData{epoch,3}(:,1))

        end
    end
end
