function figHandle = obsolete_plotSensitivityAnalysisBootMean(dataPerM_main, ...
    dataAllM_main, dataName, msNames, saveResAndFigure, resDir, ...
    effectSizeToPlot, signEffectSize)
    %Only call this to do sensitivity analysis to compare observed vs
    %bootstrapped beta mean and effect size mean

    %[INPUT]
    %   - dataName: string representing the name of the data of the main
    %       data (e.g., emgnorm or x1_lowvif_react or cos22)

    if nargin < 7 || isempty(effectSizeToPlot)
        effectSizeToPlot = 'eta_sq'; %default, other options are cohens_f, omega_sq
    end
    if nargin < 8 || isempty(signEffectSize)
        signEffectSize = true; %default true;
    end
   
    %set fig saving directory
    if saveResAndFigure
        figSaveDir = [resDir filesep 'anova2wayMixed' filesep 'sensitivity' filesep];
    else
        figSaveDir = '';
    end

    if nargin < 2 || isempty(dataAllM_main) || (isstruct(dataAllM_main) && isempty(fieldnames(dataAllM_main)))
        %no all M data
        dataType = {'perMs'}; %only one type (perM)
    else
        dataType = {'perMs','allMs'}; %two tpes (perM and all M)
    end


    %get the bootstrapped data
    [meas_prefix,~, ~,~,~] = ...
        emgAnalysis.emgRegressionHelper.setupEffectSizePlotParams(effectSizeToPlot);
    if strcmpi(meas_prefix,'eta_sq')
        meas_prefix = 'Eta2';
    elseif strcmpi(meas_prefix,'omega_sq')
        meas_prefix = 'Omega2';
    elseif strcmpi(meas_prefix,'cohens_f')
        meas_prefix = 'Cohens_f';
    end

    for dt = 1:numel(dataType) %perM, then allM
        if strcmpi(dataType{dt},'perMs')
            mainDataBeta = dataPerM_main.betas;
            mainDataEs = dataPerM_main.effect_sizes;
            sensiDataNameCur = ['bootstrapped val'];
        elseif strcmpi(dataType{dt},'allMs')
            mainDataBeta = dataAllM_main.betas_allMs;
            mainDataEs = dataAllM_main.effect_sizes_allMs;
            msNames = {dataAllM_main.betas_allMs.muscle};
            sensiDataNameCur = ['bootstrapped val allMs'];
        end

        %first get data
        %for main get the bootstrapped data (last arg = true)
        %FIXME: update function signature as needed.
        nMuscle = length(mainDataBeta);
        [effect_size_mean_interaction,effect_size_mean_grp,effect_size_mean_vis,...
            ~,~,~,betas_interaction, betas_grp, betas_vis] = ...
                emgAnalysis.emgRegressionHelper.setupEffctSizeForPlotting(effectSizeToPlot, ...
                nMuscle, mainDataEs, mainDataBeta, true);
        
        %convert the prefix into the boot_res tabel format

        effect_size_mean_interaction_sensi = nan(1,nMuscle);
        effect_size_mean_grp_sensi = nan(1,nMuscle);
        effect_size_mean_vis_sensi = nan(1,nMuscle);
        betas_interaction_sensi = nan(1,nMuscle);
        betas_grp_sensi = nan(1,nMuscle);
        betas_vis_sensi = nan(1,nMuscle);

        %in line function to help find index of a effect term
        findTerm = @(terms, name) find(strcmp(terms, name), 1, 'first');
                        
        effnames = {'group:visit','group','visit'};
        betanames = {'group2:visit2','group2','visit2'};
        eff_ = {'interaction','grp','vis'};
        for i=1:numel(eff_)
            idxEff = findTerm(eval(['dataPerM_main.boot_results(1).eff_summary.Term']), effnames{i});
            betaIdx = findTerm(eval(['dataPerM_main.betas(1).term']), betanames{i});
            for m = 1:nMuscle
                if signEffectSize
                    betaSign = sign(dataPerM_main.betas(m).boot_mean(betaIdx));
                else
                    betaSign = 1; %dont change effect size signs
                end
                %get beta
                eval(['betas_' eff_{i} '_sensi(m) = dataPerM_main.betas(m).boot_mean(betaIdx);']);
                
                %make the effect_size_mean a signed effect size and CI,
                %the CI by default is around a positive effect size
                %note here the mean is the observed mean and CI is
                %bootstrapped CI (both are stroed in effect size)
                eval(['effect_size_mean_' eff_{i} '_sensi(m) = betaSign * dataPerM_main.boot_results(m).eff_summary.' meas_prefix '_boot_mean(idxEff);']);
            end
        end

        %call the helper to plot it.
        figHandle(dt) = emgAnalysis.aiUtils.obsolete_plotMainVsSensitivity(msNames, ...
            effect_size_mean_interaction, effect_size_mean_grp, effect_size_mean_vis, ...
            betas_interaction, betas_grp, betas_vis, ...
            effect_size_mean_interaction_sensi, effect_size_mean_grp_sensi, effect_size_mean_vis_sensi, ...
            betas_interaction_sensi, betas_grp_sensi, betas_vis_sensi, ...
            effectSizeToPlot, saveResAndFigure, figSaveDir, sensiDataNameCur);
    end
end