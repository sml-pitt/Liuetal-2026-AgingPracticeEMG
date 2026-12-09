function [figHandle,dataTable_sensi, f_sensi, dataPerM_sensi, dataAllM_sensi] = obsolete_runSensitivityAnalysis(...
    dataPerM_main, dataAllM_main, ...
    sensiDataDir, dataName, msNames, bothLegName, ...
    saveResAndFigure, resDir, sensiDataName,...
    plotRawAnovaBar, linkDataEfYs, sensiCond, sensiStart, sensiEnd)
    
    %the direcotry to load sensitivity analysis output data, 
    %last 3 arg OPTIONAL, but if plotRawAnovaBar = true, they need to be
    %provided.
    %sensitivity analysis goal, does the choice in analysis method drastically impact our overall conclusion

    %for each set of sensitivity alysis, will plot 2rows x 3 columns, row1 =
    %betas, row2 = effect size (need to interpret with caution bc sensitivity analysis
    % results do not have accurate error estimation); column1 = interaction, 2 = main group, 3= main
    %session
    %  Within each panel x= main analysis results, y = sensitivity. 1 dot = per muscle,
    % Color by muscle and also label them, fast = filled, slow = open. 
    % overlay a line of y= x focus on deviation from the y=x line, 
    % if consistently above the line: results from the sensitivity analysis always have higher effect size.
    %Patterns to look for: 
    %  - Do we see overall patterns: all dots above or below y =x would mean sensitivity analysis model consistently have higher effect size
    %  - Do we see patterns between filled vs open (is fast/slow consistently different)
    %  - Do we see specific colors are doing something consistently different
    
    %Types of sensitivity analysis to run:
    % 1. Compare ANOVA with low-vif models from stage1 only vs all model from
    %   stage1 (here should focus on betas bc effect size is inaccuarte)
    % 2. TODO: Compare bootstrap mean vs observed; (beta estimate and effect size both will differ a bit), 
    %   here perhaps makes the most sense to compare the betas bc that’s the accurate measure
    % 3. Compare var per cell model vs same variance model: 
    %   row1 = betas (should be the same bc beta point estimate is accurate), 
    %   and row2= effect size should be different bc assumption violation would impact error estimation
    %   in the model assuming equal variance, but hopefully still consistent. 
    % 4. Compare betas and effect size of early ada vs baseline (null condition), 
    %   again focus on betas bc the null condition won’t be bootstrapped, and expect the betas to be close to 0 (null effect for the baseline condition), if early ada is at x-axis, baseline is y, expect y to be around 0 regardless of X location and X can be positive or negative (should be away from 0) 

    if nargin < 11 || isempty(linkDataEfYs)
        linkDataEfYs = []; %default
    end
    
    if plotRawAnovaBar %not all types have data have new raw data to plot, 
        %only applicable to null distribution (tmfast late) and all VIF
        %models, other sensitivity analysis was generated using the same
        %data as the main analysis just run the model differently 
        if nargin < 12 || isempty(sensiCond) || isempty(sensiStart) || isempty(sensiEnd)
            sensiCond = []; sensiStart = []; sensiEnd = []; %use default in next level
        end
        useBootPermData = false; %plot observed only (no permutation run)
        %add a description in the title about the sensi data name
        %figTitlePrefix = sensiDataName to differentiate it from the
        %regular plot with the dataName
        if ~strcmpi(bothLegName,'RESERVED_regbeta')
            %call default function
            %TODO: check the sensiDataDir is correct (under
            %anova2wayMixed/correcedfor_##/sensitivity/
            [dataTable_sensi, f_sensi, dataPerM_sensi, dataAllM_sensi] = emgAnalysis.plotRes2WayMixedAnovaFromR(...
                dataName, msNames,bothLegName,saveResAndFigure, sensiDataDir,...
                sensiDataName, linkDataEfYs, useBootPermData,sensiCond, sensiStart, sensiEnd);
        else %regbeta is the reserved string to use to indicate we should call the plotRes2WayMixedAnovaFromR_msRandEffMdl fcn
            % call default to get the perM data
            %pass no bothleg name to avoid looking for both leg params,
            %it needs to call a separate fcn
            [dataTable_sensi, f_sensi{1}, dataPerM_sensi, ~] = ...
                emgAnalysis.plotRes2WayMixedAnovaFromR(...
                dataName, msNames,[],saveResAndFigure, sensiDataDir,...
                sensiDataName, linkDataEfYs,useBootPermData,sensiCond, sensiStart, sensiEnd);
            % call special fcn to get the all M data
            [~, f_sensi{2}, dataAllM_sensi] = ...
                emgAnalysis.plotRes2WayMixedAnovaFromR_msRandEffMdl(...
                dataName, msNames, saveResAndFigure, sensiDataDir,...
                useBootPermData,[],[],sensiDataName, linkDataEfYs, sensiCond, sensiStart, sensiEnd);
        end

    else % get the data directly without plotting
        %here expected input is varPerCell, might be able to support other
        %data type too in the future
        %initialize the struct for return
        dataTable_sensi = []; f_sensi = [];
        dataPerM_sensi = struct(); dataAllM_sensi = struct();
        if ~isempty(msNames)
            nMuscle = numel(msNames);
            perMRDataDir = [sensiDataDir filesep 'perMs' filesep 'sensitivity' filesep];
            for m = 1:nMuscle 
                fprintf('\nGetting data from R for ms %s, %d/%d',msNames{m},m,nMuscle);
                %args: getEMGNormStats_fromR(muscle_name, ...
                % dataType, RfileDir (directory to load R data), n_boot, n_perm, printRes, plotRes)
                %will load a file in this format
                %('r_%s_%s_%s.csv', 'beta', dataType, muscle_name));
                %e.g., r_betas_emgnorm_fGlu here dataType = 'emgNorm',
                %muscle_name = 'fGLU
                %the muscleName arg is then populated in each data field
                %struct for a muscleNameColumn
                %Here the sensiDataName has to be varPerCell otherwise it
                %won't load
                %TODO: update arugments here
                 [dataPerM_sensi.betas(m), dataPerM_sensi.effect_sizes(m), ~,~]= ...
                    emgAnalysis.aiUtils.getEMGNormStats_fromR(...
                    [msNames{m} '_' sensiDataName], dataName, ...
                    perMRDataDir);
            end
        end
        if ~isempty(bothLegName)
            allMRDataDir = [sensiDataDir filesep 'allMs' filesep 'sensitivity' filesep];
            %Now load the allms
            %need to load r_betas_emgnorm_allMs_avgNormBothLegs_varPerCell
            %so dataType = emgnorm_allMs, muscle_name = avgNormBothLegs_varPerCell
            fprintf('\nGetting data from R for all muscles with dataTable column name: %s',bothLegName);
            if strcmpi(bothLegName,'RESERVED_regbeta')
                %load the proper file name, sprintf('r_%s_%s_%s.csv', loadFileType, dataType, muscle_name)
                %e.g., r_betas_dataName_allMs_varPerCell
                %where loadFileType = 'betas', and dataType = [dataName
                %'_allMs'],
                %muscle_name = sensiDataName = varPerCell, 
                [dataAllM_sensi.betas_allMs, dataAllM_sensi.effect_sizes_allMs, ...
                    ~, ~] = emgAnalysis.aiUtils.getEMGNormStats_fromR(...
                    [sensiDataName], ...
                    [dataName '_allMs'], ...
                    allMRDataDir);
            else
                [dataAllM_sensi.betas_allMs, dataAllM_sensi.effect_sizes_allMs, ...
                    ~, ~] = emgAnalysis.aiUtils.getEMGNormStats_fromR(...
                    [bothLegName '_' sensiDataName], ...
                    [dataName '_allMs'], ...
                    allMRDataDir);
            end
        end
    end

    figHandle = emgAnalysis.obsolete_plotSensitivityAnalysis(dataPerM_main, ...
        dataPerM_sensi,dataAllM_main, dataAllM_sensi,...
        msNames,sensiDataName, saveResAndFigure, resDir);

end