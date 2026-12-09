function figHandle = obsolete_plotSensitivityAnalysis(dataPerM_main,dataPerM_sensivity, ...
    dataAllM_main, dataAllM_sensivity, msNames, sensiDataName, saveResAndFigure, reDir, ...
    effectSizeToPlot)

    if nargin < 9 || isempty(effectSizeToPlot)
        effectSizeToPlot = 'eta_sq'; %default, other options are cohens_f, omega_sq
    end
   
    %set fig saving directory
    if saveResAndFigure
        figSaveDir = [reDir filesep 'anova2wayMixed' filesep 'sensitivity' filesep];
    else
        figSaveDir = '';
    end

    if nargin < 3 || isempty(dataAllM_main) || (isstruct(dataAllM_main) && isempty(fieldnames(dataAllM_main)))|| ...
            nargin < 4 || isempty(dataAllM_sensivity) || (isstruct(dataAllM_sensivity) && isempty(fieldnames(dataAllM_sensivity)))
        %no all M data
        dataType = {'perMs'}; %only one type (perM)
    else
        dataType = {'perMs','allMs'}; %two tpes (perM and all M)
    end

    for dt = 1:numel(dataType) %perM, then allM
        if strcmpi(dataType{dt},'perMs')
            sensiDataNameCur = sensiDataName;
            mainDataBeta = dataPerM_main.betas;
            mainDataEs = dataPerM_main.effect_sizes;
            sensDataBeta = dataPerM_sensivity.betas;
            sensDataEs = dataPerM_sensivity.effect_sizes;
            
        elseif strcmpi(dataType{dt},'allMs')
            sensiDataNameCur = [sensiDataName ' allMs'];
            mainDataBeta = dataAllM_main.betas_allMs;
            mainDataEs = dataAllM_main.effect_sizes_allMs;
            sensDataBeta = dataAllM_sensivity.betas_allMs;
            sensDataEs = dataAllM_sensivity.effect_sizes_allMs;
            msNames = {dataAllM_main.betas_allMs.muscle};
        end
        %first get data
        %for main get the bootstrapped data (last arg = true)
        nMuscle = length(mainDataBeta);
        %FIXME: update function signature as needed.
        [effect_size_mean_interaction,effect_size_mean_grp,effect_size_mean_vis,...
            ~,~,~,betas_interaction, betas_grp, betas_vis] = ...
                emgAnalysis.emgRegressionHelper.setupEffctSizeForPlotting(effectSizeToPlot, ...
                nMuscle, mainDataEs, mainDataBeta, true);
        %sensitivity data last arg = false (use observed effect size)
        %FIXME: update function signature as needed.
        [effect_size_mean_interaction_sens,effect_size_mean_grp_sens,effect_size_mean_vis_sens,...
            ~,~,~,betas_interaction_sens, betas_grp_sens, betas_vis_sens] = ...
            emgAnalysis.emgRegressionHelper.setupEffctSizeForPlotting(...
                effectSizeToPlot, ...
                nMuscle, sensDataEs, sensDataBeta, false);
    
        %call the helper to plot it.
        figHandle(dt) = emgAnalysis.aiUtils.obsolete_plotMainVsSensitivity(msNames, ...
            effect_size_mean_interaction, effect_size_mean_grp, effect_size_mean_vis, ...
            betas_interaction, betas_grp, betas_vis, ...
            effect_size_mean_interaction_sens, effect_size_mean_grp_sens, effect_size_mean_vis_sens, ...
            betas_interaction_sens, betas_grp_sens, betas_vis_sens, ...
            effectSizeToPlot, saveResAndFigure, figSaveDir, sensiDataNameCur);
    end
end