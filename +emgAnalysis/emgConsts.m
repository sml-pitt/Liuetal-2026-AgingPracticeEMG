classdef emgConsts
    %define commonly used constants for the emg analysis
    properties (Constant)
        vif_threshold = 5;
        % resVersion = 'EMGV4_norm_cos_history';
        resVersion = 'EMGV5_norm_reg_fixedBadPerson';
        
        commonMuscles = {'fGLU','sGLU','fBF','sBF','fSEMT','sSEMT',...
            'fVL','sVL','fVM','sVM','fLG','sLG','fMG','sMG','fSOL','sSOL',...
            'fPER','sPER','fTA','sTA'};
        yaMuscleOrder={'TA', 'PER', 'SOL', 'LG', 'MG', 'BF', 'SEMT', 'VM', 'VL', 'GLU'};
        oaMuscleOrder={'TA', 'PER', 'SOL', 'LG', 'MG', 'BF', 'SEMB', 'SEMT', 'VM', 'VL', 'RF', 'TFL', 'GLU', 'HIP'};
        studies = {'AUC','AUF'};
        groupNameFormatted = {'YA','OA'};
        visitNameFormatted = {'Pre','Practice','Post'};
        studyIDYA = 'AUC';
        studyIDOA = 'AUF';
        visitNumYA = {'V01','V02','V03'};
        visitNumOA = {'V01','V02','V03'};
        
        %list of predefined condition name candidate to remove bias from
        %the data
        rmBiasTMBase = 'TMBase';
        rmBiasTMFast = 'TMFast';
        rmBiasTMSlow = 'TMSlow';
        rmBiasOGBase = 'OGBase';
        rmBiasNone = 'NONE';
        
        %a list of predefined sensitivity analysis variable name, some
        %string has to be exact because the variable name is used to
        % determine what file to load and file suffix was set as varPerCell
        % from previous step in R.
        sensiNullName = 'NullDistribution(TMFastLate)';
        sensiVarPerCellName = 'varPerCell';
        sensiBootName = 'bootMean';

        %define key epoch of interest condition name, start and end stride
        %to get
        condition_adaptation = 'Adaptation';
        startStride = 6; endStride = 30;
    end
end