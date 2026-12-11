function [groupData,vifs] = appendRegBetas(groupData, muscleLabels, epReact, epContext, unbiasCond, computeExploratory)
    %Compute y~react + context +1 for every single stride. 
    %Also compute y~react + 1 and y~context + 1 for comparisons. Will also
    %get cos(data,react) and cos(data,context) in case we decide to drop
    %regrssors. (Note cos and regresson with 1 var is similar but cosine
    %was on direction only and on non-centered data).
    %
    %The regression is run on the normalized data for every stride using the 12 interval time
    %seires per muscle, or for all muscles, or per leg. Then the fitted
    %beta parameters are saved into a parameter seires in the adapt data.
    %Append a parameter for each muscle, for each leg, then for both legs combined
    %Note that is a cross session parameters, and assume each session's data has been properly normalized.
    %Assumes the react and contextual has been identified properly. 
    %The calculation will only be done on normalized (percentUnit)
    %TODO/Improvement: append a parameter for the asym per muscle, and asym between
    %legs. Can add this for raw unit data, won't do for now since those parameters are not
    %used right now.
    %If want to remove bias, will remove bias on the normalized data (12
    %intervals), then run regression with y,x1,x2 all unbiased.
    % Examples: 
    % 
    % [Prerequisite]
    %
    % [OUTPUTARGS]
    %   - groupData: struct of groupAdaptationData object with the new EMG norm parameters
    %       added. It's up to the caller fnction to save the file.
    %   - vifs: 2d array of subs x muscles of the vif
    %
    % [INPUTARGS]
    %   - groupData: a struct of groupAdaptationData objects for each visits to add parameters for all
    %   adaptData, assume the groupData will have fields, Post which
    %   contains a condition Adaptation and has at least 45 strides
    %   - muscleLabels: cell array of strings that represent the
    %       muscleLabels, contains unique muscle names only including the f/s. e.g., 
    %       {'fBF'	'fGLU'	'sLG'	'sMG'}. All muscle names provided here
    %       will have a cosine computed 
    %   - epReact/epContext: a dataset indicating when is the reactive and contextual epoch
    %   - unbiasCond: (optional) condition used to remove bias. Default
    %       emgConsts.rmBiasNone (no bias removal).
    %   - computeExploratory: (optional, default false) also compute and
    %       append the exploratory parameters (univariate x1-only/x2-only
    %       fits, nested F-tests, cosines, partial correlations, Fisher-z,
    %       M1 and the log-scale decomposition, and their low-VIF copies).
    %       When false only the full-model coef/se/pval (all and lowvif),
    %       R2 and VIF are appended. See multi_regress for the list.
    %   
    %       
    % See also: 
    %
    % $Author: Shuqi Liu $	$Date: 2026/04/30 11:44:22 $	$Revision: 0.1 $
    % Copyright: Sensorimotor Learning Laboratory 2026
       
    %% Check inputs msut have pre and post because those are where the regression terms come from
    assert(isfield(groupData,'Post'), ...
            'Post must be a field from the input groupData structs.');

    assert(isa(groupData.Post,'groupAdaptationData'), ...
            'input groupData.Post must be a groupAdaptationData objects');

    assert(isfield(groupData,'Pre'), ...
            'Pre must be a field from the input groupData structs.');

    assert(isa(groupData.Pre,'groupAdaptationData'), ...
            'input groupData.Pre must be a groupAdaptationData objects');

    if nargin < 5 || isempty(unbiasCond)
        unbiasCond = emgAnalysis.emgConsts.rmBiasNone; %default don't remove
    end
    if nargin < 6 || isempty(computeExploratory)
        computeExploratory = false; %default: main parameters only
    end

    %% et up parameters that are not changing
    if ~strcmpi(emgAnalysis.emgConsts.rmBiasNone,unbiasCond)
        repToLoop = 2; %first do biased, then do unbiased parameter calculation
    else
        repToLoop = 1; %do biased parameter calculation only.
    end

    %normalized data in format NormsTA_s 1
    newLabelPrefix = strcat('Norm',muscleLabels,'_s');
    vif_threshold = 5; %default

    %% Extract data and compute cosine per sub in the struct
    
    %for each subject, allocate a large array to store the new data
    initSize = 2000; %should be just enough (100 new param per muscle)

    numSub = numel(groupData.Post.ID);
    vifs = nan(repToLoop, numSub, numel(muscleLabels));
    dataField = fields(groupData);
    dataField = setdiff(dataField,{'Post','Pre'}); %find non pre/post data field
    for s = 1:numSub
        for rep = 1:repToLoop
            %extract post and pre first (can also do pre and post, order
            %doesn't amtter, both need to be there)
            adaptDataPost = groupData.Post.adaptData{s};
            idWithoutVisit = groupData.Post.ID{s}(1:5); %take first 5 digits only without the V0#
            if rep == 2 && (~strcmpi(emgAnalysis.emgConsts.rmBiasNone,unbiasCond))
                fprintf('\nRunning regression and appending regression beta data to subject: %s Removing bias: %s',idWithoutVisit,unbiasCond);
            else
                fprintf('\nRunning regression and appending regression beta data to subject: %s',idWithoutVisit);
            end
            
            %find the same person in Pre, use name search in case the index is
            %not aligned
            subIdx = contains(groupData.Pre.ID, idWithoutVisit);
            if any(subIdx)
                adaptDataPre = groupData.Pre.adaptData{subIdx};
                newData = {nan(size(adaptDataPre.data.Data,1),initSize),nan(size(adaptDataPost.data.Data,1),initSize)};
            else
                adaptDataPre = [];
                %insert a filler for pre
                newData = {nan(1,1),nan(size(adaptDataPost.data.Data,1),initSize)};
                fprintf('\n') %start a new line for warning
                warning(['Data exist for post but not for pre. ' ...
                    'Skip, will not compute new reg beta params in %s......'],idWithoutVisit);
                % continue; %if missing post or pre no regression can be run, simply skip rest of the loop.
            end
    
            %for each subject, allocate a large array to store the new data
            %allocate cell arrays where each cell is for each visit
            %newData will create empty matrix match the # of strides per
            %session
            newLabels = {cell(1,initSize),cell(1,initSize)};
            newDescp = {cell(1,initSize),cell(1,initSize)};
            newDataCol = {0,0}; %counter, start at 0 becuase will append length(data) each time instead of 1 element at a time
    
            adaptDataOtherVs = {}; %store adapt data for this person in other visits.
            for df = 1:numel(dataField) %allocate for the other field (visits)
                newLabels{df+2} = cell(1,initSize);
                newDescp{df+2} = cell(1,initSize);
                newDataCol{df+2} = 0; %counter
                %for each field, find the corresponding adaptData
                %search for subject ID instead of using the index s incase
                %each field has diff number of subjects (e.g., YA pre will
                %have 20 subs but post has 21)
                subIdx = contains(groupData.(dataField{df}).ID, idWithoutVisit);
                if any(subIdx)
                    adaptDataOtherVs{df} = groupData.(dataField{df}).adaptData{subIdx};
                    %allocate to have rows = strides in this session
                    newData{df+2} = nan(size(adaptDataOtherVs{df}.data.Data,1),initSize); 
                else
                    %in Post since data is present, add nan array
    
                    %also check if other fied is there, if so also add nan
                    %array to keep parameter count consistent
                    warning(['Data exist for post and pre but not in %s. ' ...
                        'Will not add params for subjec: %s in %s.........'], ...
                        dataField{df}, idWithoutVisit,dataField{df});
                end
            end
            
            %do remove bias if we are at rep 2 and there is a ref condition
            %given
            if rep == 2 && (~strcmpi(emgAnalysis.emgConsts.rmBiasNone,unbiasCond))
                %save a copy of the original data, I only want to populate
                %unbiased parameters for the muscle but I don't want to
                %save a whole adapt object that's unbiased.
                adaptDataPostOrig = adaptDataPost;
                adaptDataPost = adaptDataPost.removeBias(unbiasCond); %use this to remove bias for all types of conditions (including OG)
                %TODO: make this support OG and TM different bias removal
                %cond.
                if ~isempty(adaptDataPre)
                    adaptDataPreOrig = adaptDataPre;
                    adaptDataPre = adaptDataPre.removeBias(unbiasCond);
                end
                for i = 1:numel(adaptDataOtherVs)
                    if ~isempty(adaptDataOtherVs{i}) 
                        adaptDataOtherVsOrig{i} = adaptDataOtherVs{i}; %save a copy of the original data with all parameter biased/raw data.
                        adaptDataOtherVs{i} = adaptDataOtherVs{i}.removeBias(unbiasCond);
                    end
                end
            end

            for m = 1:numel(muscleLabels)
                %1st get x1 and x2 data
                %returns 12x1 (12labels for 12 intervals)
                %always exists bc the for loop is build around post
                [x2_context, ~, ~] = adaptDataPost.getPrefixedEpochData(newLabelPrefix{m}, epContext,true); %pad with nans
                if ~isempty(adaptDataPre)
                    [x1_react, ~, ~] = adaptDataPre.getPrefixedEpochData(newLabelPrefix{m}, epReact,true); %pad with nans
                    %only add data for pre if it exists.
                    [newData{1}, newLabels{1}, newDescp{1}, newDataCol{1}] = appendNewDataPerM(newData{1}, ...
                        newLabels{1}, newDescp{1}, newDataCol{1},newLabelPrefix,muscleLabels,m, ...
                        adaptDataPre,x1_react, x2_context, vif_threshold, computeExploratory);
                else
                    %if pre dodesn't exists, will append nan for every other
                    %sessions to keep parameter count consistent
                    x1_react = nan(size(x2_context));
                end
                vifs(rep, s,m) = getVIF(x1_react,x2_context);
    
                %add params for post
                [newData{2}, newLabels{2}, newDescp{2}, newDataCol{2}] = appendNewDataPerM(newData{2}, ...
                    newLabels{2}, newDescp{2}, newDataCol{2},newLabelPrefix,muscleLabels,m, ...
                    adaptDataPost,x1_react, x2_context, vif_threshold, computeExploratory);
    
                %now compute the cosine for all the other sessions
                for i = 1:numel(adaptDataOtherVs)
                    if ~isempty(adaptDataOtherVs{i}) %if there is params file, compute the cosine
                        [newData{i+2}, newLabels{i+2}, newDescp{i+2}, newDataCol{i+2}] = appendNewDataPerM(newData{i+2}, ...
                            newLabels{i+2}, newDescp{i+2}, newDataCol{i+2},newLabelPrefix,muscleLabels,m,...
                            adaptDataOtherVs{i},x1_react, x2_context, vif_threshold, computeExploratory);
                    end
                end
            end
    
            %won't run model for both legs, we want to focus on per leg
            %regressions. Both leg analysis can be done at stage2 is desired.
            if rep == 2 && (~strcmpi(emgAnalysis.emgConsts.rmBiasNone,unbiasCond))
                %update label name
                for i = 1:numel(newLabels)
                    newLabels{i} = strcat(newLabels{i},['_unbiasedBy' unbiasCond]);
                end
            end

            %append all the data for all muscles and put them back into the
            %struct of the group data
            %first do pre and post, post can use regular s bc s was referenced
            %from post
            if rep == 2 && (~strcmpi(emgAnalysis.emgConsts.rmBiasNone,unbiasCond))
                %append the new unbiased muscle regression results into the
                %original data that contains the biased regression, and
                %biased other raw data (muscle per interval, SLA ,etc.)
                adaptDataPost = addParamsToAdaptData(adaptDataPostOrig,newData{2},newLabels{2},newDescp{2},newDataCol{2});
            else
                adaptDataPost = addParamsToAdaptData(adaptDataPost,newData{2},newLabels{2},newDescp{2},newDataCol{2});
            end
            groupData.Post.adaptData{s} = adaptDataPost;
            
            if ~isempty(adaptDataPre)
                if rep == 2 && (~strcmpi(emgAnalysis.emgConsts.rmBiasNone,unbiasCond))
                    adaptDataPre = addParamsToAdaptData(adaptDataPreOrig,newData{1},newLabels{1},newDescp{1},newDataCol{1});
                else
                    adaptDataPre = addParamsToAdaptData(adaptDataPre,newData{1},newLabels{1},newDescp{1},newDataCol{1});
                end
                %pre should search for where to put the data
                subIdx = contains(groupData.Pre.ID, idWithoutVisit); %no need to check again, if it's not empty, this will return something just need to locate where to insert the data
                groupData.Pre.adaptData{subIdx} = adaptDataPre;
            end
    
            %then do the other visits
            for i = 1:numel(adaptDataOtherVs)
                if ~isempty(adaptDataOtherVs{i}) %if there is params file, compute the cosine
                    if rep == 2 && (~strcmpi(emgAnalysis.emgConsts.rmBiasNone,unbiasCond))
                        adaptData = addParamsToAdaptData(adaptDataOtherVsOrig{i},newData{i+2},newLabels{i+2},newDescp{i+2},newDataCol{i+2});
                    else
                        adaptData = addParamsToAdaptData(adaptDataOtherVs{i},newData{i+2},newLabels{i+2},newDescp{i+2},newDataCol{i+2});
                    end
                    subIdx = contains(groupData.(dataField{i}).ID, idWithoutVisit); %no need to check again, if it's not empty, this will return something just need to locate where to insert the data
                    groupData.(dataField{i}).adaptData{subIdx} = adaptData;
                end
            end
        end
    end
   

    %% local function
    function [newData, newLabels, newDescp, newDataCol] = appendNewDataPerM(newData, newLabels,...
            newDescp, newDataCol,newLabelPrefix,muscleLabels,m,adaptData, x1,x2, vif_threshold, computeExploratory)
        % Extract the current muscle's per-interval columns from adaptData, run
        % multi_regress on them against (x1, x2), and append the resulting
        % statistics -- with labels prefixed by the muscle's normalized-data
        % name and matching descriptions -- into the preallocated newData /
        % newLabels / newDescp buffers. newDataCol is advanced to the last
        % filled column so the next call appends after it.
        %
        % [OUTPUTARGS]
        %   - newData: numeric buffer with this muscle's results written in.
        %   - newLabels: label buffer with the new column labels written in.
        %   - newDescp: description buffer with matching descriptions.
        %   - newDataCol: updated pointer to the last filled column.
        %
        % [INPUTARGS]
        %   - newData, newLabels, newDescp: preallocated buffers to append into.
        %   - newDataCol: current pointer to the last filled column (start 0).
        %   - newLabelPrefix: cell array of per-muscle label prefixes, e.g.
        %       'Norm<muscle>_s'; column labels become '<prefix>_<var_name>'.
        %   - muscleLabels: cell array of muscle names (used in the description).
        %   - m: index into newLabelPrefix / muscleLabels for the current muscle.
        %   - adaptData: adaptData object supplying the response columns
        %       (per-interval series matching the muscle's normalized labels).
        %   - x1, x2: predictor vectors passed through to multi_regress.
        %   - vif_threshold: scalar VIF threshold passed to multi_regress.
        %   - computeExploratory: logical passed to multi_regress.
        %
        % See also: multi_regress, addParamsToAdaptData
        %
        
        %Finding the columns of the data
        dataColIdx=(cellfun(@(x) ~isempty(x),regexp(adaptData.data.labels,['^' newLabelPrefix{m} '[ ]?\d+$'])));
        curdata = adaptData.data.Data(:,dataColIdx); %nxcol
        [results, var_names] = multi_regress(curdata', x1, x2, vif_threshold, computeExploratory);
        %index is 1:length() + [curPointer]
        newData(:,newDataCol+1:newDataCol + length(var_names)) = results;
        newLabels(:,newDataCol+1:newDataCol + length(var_names)) = cellstr([newLabelPrefix{m} '_'] + var_names);
        newDescp(:,newDataCol+1:newDataCol + length(var_names)) = cellstr(var_names + ['Regression model fit results: ' ...
            'y ~ reactive + contextual + intercept' ...
            'for muscle ' muscleLabels{m} ...
            '. Regression is run on data that has been normalized to percent unit.' ...
            'The reactive comes from pre and contextual comes from post. This is a cross visits parameter.']);
        newDataCol = newDataCol +length(var_names);
    end

    function adaptData = addParamsToAdaptData(adaptData,newData,newLabels,newDescp,newDataCol)
        % Trim the preallocated buffers to the columns actually filled
        % (1 : newDataCol), drop any pre-existing parameters that share a label
        % with the new ones (so a re-run replaces rather than duplicates them),
        % and append the new parameters to adaptData.data. newDataCol points at
        % the last filled column, so columns after it are discarded first.
        %
        % [OUTPUTARGS]
        %   - adaptData: input object with the trimmed new parameters appended
        %       (existing same-named parameters removed first).
        %
        % [INPUTARGS]
        %   - adaptData: adaptData object to append parameters to.
        %   - newData: numeric buffer of new parameter values (over-allocated).
        %   - newLabels: label buffer for the new parameters (over-allocated).
        %   - newDescp: description buffer (over-allocated).
        %   - newDataCol: pointer to the last filled column; columns after it
        %       are discarded before appending.
        %
        % See also: appendNewDataPerM
        %
         newData(:,newDataCol+1:end) = [];
        newLabels(:,newDataCol+1:end) = [];
        newDescp(:,newDataCol+1:end) = [];
        
        %if the parameter exists already first delete them.
        labelToKeep = adaptData.data.labels;
        labelToKeep(ismember(labelToKeep,newLabels)) = []; %keep all labels except for the new ones (will recreate)
        adaptData = adaptData.reduce(labelToKeep);
        %popuate new data (as a replacement)
        adaptData.data = adaptData.data.appendData(newData,newLabels,newDescp);
    end

    function [results, var_names] = multi_regress(y, x1, x2, vif_threshold, computeExploratory)
        % Per-column OLS regression of y on {1, x1, x2}, with the two univariate
        % fits, nested F-tests, uncentered cosine similarities, partial
        % correlations, a Frisch-Waugh-Lovell (FWL) residual-magnitude
        % decomposition, and a VIF filter. For each column j of y the three
        % models
        %       Full :       y_j ~ 1 + x1 + x2
        %       Reduced 1 :  y_j ~ 1 + x1
        %       Reduced 2 :  y_j ~ 1 + x2
        % are fit on the same valid-row subset, so the two nested F-tests (full
        % vs. each reduced) are well defined. A single VIF for (x1, x2) is
        % computed once for the column.
        %
        % By FWL, coef_all_x_k = partial_corr_x_k * M1_x_k exactly (per row),
        % where M1_x_k = ||e_y|| / ||e_x_k|| residualizes on the OTHER regressor
        % and the intercept. Hence log|coef| = log|partial_corr| + log M1, an
        % additive per-row identity that is asserted at runtime and that lets the
        % level-2 shape/magnitude decomposition be additive; aggregate the log
        % columns to session level by their MEAN to preserve it. The sign is
        % carried by partial_corr (M1 >= 0).
        %
        % NaN handling: per column j, valid = ~isnan(x1) & ~isnan(x2) &
        % ~isnan(y(:,j)). With nj = sum(valid): nj <= 2 leaves all regression
        % results NaN; nj == 3 fits the univariate models but leaves the full
        % model and F-tests NaN. The shared mask keeps the reduced and full
        % models on identical rows, as the nested F-test requires.
        %
        % Nested F-test: with SSres_full and SSres_red on the same nj rows and
        % q = 1 dropped parameter,
        %       F = ((SSres_red - SSres_full) / q) / (SSres_full / (nj - 3))
        %       p = 1 - fcdf(F, q, nj - 3).
        % With q = 1, F equals the squared t-statistic on the dropped
        % coefficient, so pval_full_vs_x1only equals pval_all_x2context (and
        % symmetrically) -- a useful sanity check.
        %
        % VIF filter: the *_lowvif columns (full-model coef/se/pval, cols 4-6 /
        % 10-12 / 16-18, and the gated Step-2/Step-3 decomposition copies, cols
        % 53-60) are set to NaN when VIF > vif_threshold, else they mirror the
        % ungated columns. All ungated columns (full-model coef/se/pval,
        % univariate fits, R^2, F-tests, cosines, partial_corr, M1, and the
        % ungated log/z columns) are always populated: those quantities are not
        % ill-defined by x1/x2 collinearity the way the raw full coefficients are.
        %
        % EXPLORATORY section: everything after column 20 (univariate fits,
        % F-tests, cosines, partial correlations, Fisher-z, M1, the log
        % decomposition, their low-VIF copies, and the FWL identity check) is
        % only computed when computeExploratory is true. By default only
        % columns 1-20 are returned.
        %
        % Examples:
        %   [res, names] = multi_regress(Y, x1, x2, 5);         % 20 columns
        %   [res, names] = multi_regress(Y, x1, x2, 5, true);   % 60 columns
        %   T = array2table(res, 'VariableNames', cellstr(names));
        %
        % [Prerequisite]
        %   - getVIF(x1, x2) (local function) for the scalar VIF.
        %   - Statistics Toolbox: tcdf, fcdf.
        %
        % [OUTPUTARGS]
        %   - results: n-by-V numeric matrix (V = 20, or 60 with
        %       computeExploratory). Row j holds every
        %       statistic for column j of y; column meaning is given by
        %       var_names, laid out as:
        %         Full model (y ~ 1 + x1 + x2)
        %           1-3    coef_all_{intercept, x1react, x2context}
        %           4-6    coef_lowvif_{...}         % NaN when VIF > threshold
        %           7-9    se_all_{...}
        %           10-12  se_lowvif_{...}
        %           13-15  pval_all_{...}
        %           16-18  pval_lowvif_{...}
        %           19     R2                          % full-model R^2
        %           20     VIF                         % scalar, broadcast per row
        %         ---- columns 21-60: EXPLORATORY, only if computeExploratory ----
        %         Univariate y ~ 1 + x1
        %           21-22  coef_x1only_{intercept, x1react}
        %           23-24  se_x1only_{...}
        %           25-26  pval_x1only_{...}
        %           27     R2_x1only
        %         Univariate y ~ 1 + x2
        %           28-29  coef_x2only_{intercept, x2context}
        %           30-31  se_x2only_{...}
        %           32-33  pval_x2only_{...}
        %           34     R2_x2only
        %         Nested F-tests (1 numerator df, nj - 3 denominator df)
        %           35     F_full_vs_x1only    % does adding x2 to {1,x1} help?
        %           36     pval_full_vs_x1only
        %           37     F_full_vs_x2only    % does adding x1 to {1,x2} help?
        %           38     pval_full_vs_x2only
        %         Cosine similarities (uncentered, on valid rows)
        %           39     cos_y_x1 = (y'*x1) / (||y||*||x1||)
        %           40     cos_y_x2 = (y'*x2) / (||y||*||x2||)
        %         Partial correlations (ungated; control for the other regressor)
        %           41     partial_corr_y_x1react   = t_x1 / sqrt(t_x1^2 + df_full)
        %           42     partial_corr_y_x2context = t_x2 / sqrt(t_x2^2 + df_full)
        %         Fisher-z of the partial correlations (shape response, ungated)
        %           43     z_partial_corr_y_x1react   = atanh(partial_corr_y_x1react)
        %           44     z_partial_corr_y_x2context = atanh(partial_corr_y_x2context)
        %         Residual-magnitude ratio and log-scale decomposition (ungated)
        %           45     M1_x1react   = ||e_y|x2|| / ||e_x1|x2||   (>= 0)
        %           46     M1_x2context = ||e_y|x1|| / ||e_x2|x1||   (>= 0)
        %           47     logAbsCoef_x1react          = log|coef_all_x1react|
        %           48     logAbsCoef_x2context        = log|coef_all_x2context|
        %           49     logAbsPartialCorr_x1react   = log|partial_corr_y_x1react|
        %           50     logAbsPartialCorr_x2context = log|partial_corr_y_x2context|
        %           51     logM1_x1react   = log(M1_x1react)
        %           52     logM1_x2context = log(M1_x2context)
        %         VIF-gated copies of the Step-2/Step-3 responses (NaN when
        %         VIF > vif_threshold, else identical to the ungated column), so
        %         the level-2 code can use the low-VIF sample directly with no
        %         R-side VIF filtering:
        %           53     z_partial_corr_lowvif_y_x1react
        %           54     z_partial_corr_lowvif_y_x2context
        %           55     logAbsCoef_lowvif_x1react
        %           56     logAbsCoef_lowvif_x2context
        %           57     logAbsPartialCorr_lowvif_x1react
        %           58     logAbsPartialCorr_lowvif_x2context
        %           59     logM1_lowvif_x1react
        %           60     logM1_lowvif_x2context
        %   - var_names: 1-by-V string array of column labels for results.
        %
        % [INPUTARGS]
        %   - y: v_obs-by-n response matrix. Each column is fit independently;
        %       NaNs are dropped row-wise per column.
        %   - x1, x2: v_obs-by-1 predictor vectors. May contain NaN; rows with
        %       NaN in either predictor are excluded from every fit for that
        %       column.
        %   - vif_threshold: scalar. If VIF(x1, x2) > vif_threshold the *_lowvif
        %       columns are returned as NaN; otherwise they mirror the ungated
        %       columns.
        %   - computeExploratory: (optional, default false) also compute
        %       columns 21-60.
        %
        % See also: regress, fitlm, tcdf, fcdf, getVIF, fit_ols
        %
        
        saveResidAndXs = false; %default false, to save time and space (saving x1 and residuals will add 60 params per muscle)
        if nargin < 5 || isempty(computeExploratory)
            computeExploratory = false;
        end

        [ninterval, n]  = size(y);
        p_full  = 3;  % intercept, x1, x2
        p_uni   = 2;  % intercept, x

        % --- Full model storage (always computed) ---
        coefs_all   = nan(n, p_full);
        coef_se_all = nan(n, p_full);
        coef_p_all  = nan(n, p_full);
        R2          = nan(n, 1);

        if saveResidAndXs
            resid_full  = nan(n, ninterval);
            resid1      = nan(n, ninterval); % only filled when computeExploratory
            resid2      = nan(n, ninterval); % only filled when computeExploratory
        end

        if computeExploratory
            % ============ EXPLORATORY parameters: storage ============
            % --- Univariate y ~ 1 + x1 ---
            coefs_x1   = nan(n, p_uni);
            coef_se_x1 = nan(n, p_uni);
            coef_p_x1  = nan(n, p_uni);
            R2_x1      = nan(n, 1);

            % --- Univariate y ~ 1 + x2 ---
            coefs_x2   = nan(n, p_uni);
            coef_se_x2 = nan(n, p_uni);
            coef_p_x2  = nan(n, p_uni);
            R2_x2      = nan(n, 1);

            % --- Nested F-tests ---
            F_full_vs_x1only = nan(n, 1);  % tests whether x2 adds to a model with x1
            p_full_vs_x1only = nan(n, 1);
            F_full_vs_x2only = nan(n, 1);  % tests whether x1 adds to a model with x2
            p_full_vs_x2only = nan(n, 1);

            % --- Cosine similarities, this is similar to pearson's
            % corrrelation r = sqrt(r2) but without centering the data---
            cos_y_x1 = nan(n, 1);
            cos_y_x2 = nan(n, 1);

            % --- Partial correlations (shape/direction agreement of y with one
            % regressor while controlling for the other; magnitude ignored,
            % offset removed by the intercept). Bounded in [-1,1]. NOT VIF-gated.
            partial_corr_x1 = nan(n, 1);  % r_partial(y, x1 | x2)
            partial_corr_x2 = nan(n, 1);  % r_partial(y, x2 | x1)

            % --- Fisher-z of the partial correlations (variance-stabilized;
            % the modeling response for the shape analysis). Finite because
            % |partial_corr| < 1 strictly (df_full >= 1).
            z_pcorr_x1 = nan(n, 1);
            z_pcorr_x2 = nan(n, 1);

            % --- Residual-magnitude ratio M1 and the log-scale decomposition
            % responses (level-2 shape/magnitude decomposition). M1 = ||e_y|| /
            % ||e_x_k||, residualizing on the OTHER regressor and the intercept.
            % Positive by construction. By Frisch-Waugh-Lovell,
            %   coef_all_x_k = partial_corr_x_k * M1_x_k   (exact, per row),
            % so log|coef| = log|partial_corr| + log M1. The logAbs*/logM1 columns
            % are the ready-to-model responses; aggregate them to session level by
            % their MEAN to preserve this additive identity (see R notes).
            M1_x1                = nan(n, 1);
            M1_x2                = nan(n, 1);
            logAbsCoef_x1        = nan(n, 1);
            logAbsCoef_x2        = nan(n, 1);
            logAbsPartialCorr_x1 = nan(n, 1);
            logAbsPartialCorr_x2 = nan(n, 1);
            logM1_x1             = nan(n, 1);
            logM1_x2             = nan(n, 1);
        end

        for j = 1:n
            yj    = y(:, j);
            valid = ~isnan(x1) & ~isnan(x2) & ~isnan(yj);
            nj    = sum(valid);
            yv  = yj(valid);
            x1v = x1(valid);
            x2v = x2(valid);
            SStot = sum((yv - mean(yv)).^2);

            if computeExploratory
                % ============ EXPLORATORY: cosines and univariate fits ============
                % ---- Cosine similarities (uncentered) ----
                cos_y_x1(j) = (yv' * x1v) / (norm(yv) * norm(x1v));
                cos_y_x2(j) = (yv' * x2v) / (norm(yv) * norm(x2v));

                if nj <= p_uni %# of sample < # of parameters in the smalelst model
                    % no model is fittable, leave all remaining reg parameter as nan
                    continue
                end

                % ---- Univariate: y ~ 1 + x1 ----
                %residual is per data point (per interval, for each valid
                %interval only)
                if saveResidAndXs
                    [coefs_x1(j, :), coef_se_x1(j, :), coef_p_x1(j, :),R2_x1(j), SSres1, ~, resid1(j,valid)] = ...
                            fit_ols([ones(nj,1), x1v], yv, SStot);
                else
                    [coefs_x1(j, :), coef_se_x1(j, :), coef_p_x1(j, :),R2_x1(j), SSres1, ~, ~] = ...
                        fit_ols([ones(nj,1), x1v], yv, SStot);
                end

                % ---- Univariate: y ~ 1 + x2 ----
                if saveResidAndXs
                    [coefs_x2(j, :), coef_se_x2(j, :), coef_p_x2(j, :), R2_x2(j), SSres2, ~, resid2(j,valid)] = ...
                         fit_ols([ones(nj,1), x2v], yv, SStot);
                else
                    [coefs_x2(j, :), coef_se_x2(j, :), coef_p_x2(j, :), R2_x2(j), SSres2, ~, ~] = ...
                        fit_ols([ones(nj,1), x2v], yv, SStot);
                end
            end

            if nj <= p_full %# of sample < # of parameters in the full model
                 % the full model and the F test cannot be done.
                continue
            end

            % ---- Full model: y ~ 1 + x1 + x2 (always computed) ----
            if saveResidAndXs
                [coefs_all(j, :), coef_se_all(j, :), coef_p_all(j, :), R2(j), SSres_full, df_full, resid_full(j,valid)] = ...
                        fit_ols([ones(nj,1), x1v, x2v], yv, SStot);
            else
                [coefs_all(j, :), coef_se_all(j, :), coef_p_all(j, :), R2(j), SSres_full, df_full, ~] = ...
                    fit_ols([ones(nj,1), x1v, x2v], yv, SStot);
            end

            if ~computeExploratory
                continue
            end

            % ============ EXPLORATORY: F-tests, partial corr, decomposition ============
            % ---- Nested F-tests (q = p_full - p_uni = 1) ----
            q = p_full - p_uni;
            F1 = ((SSres1 - SSres_full) / q) / (SSres_full / df_full);
            F_full_vs_x1only(j) = F1;
            p_full_vs_x1only(j) = 1 - fcdf(F1, q, df_full);

            F2 = ((SSres2 - SSres_full) / q) / (SSres_full / df_full);
            F_full_vs_x2only(j) = F2;
            p_full_vs_x2only(j) = 1 - fcdf(F2, q, df_full);

            % ---- Partial correlations from full-model t-stats ----
            % r_partial(y, x1 | x2) = t_x1 / sqrt(t_x1^2 + df_full), where t_x1
            % is the full-model t-stat on x1. Equals the cosine between the
            % x2-residualized y and x2-residualized x1, i.e. shape/direction
            % similarity after projecting out x2 and the intercept. Its p-value
            % equals p_full_vs_x2only. Deliberately ungated by VIF: it is a
            % bounded correlation (not a slope), so collinearity inflates its
            % variance but does not make it ill-defined, and NaN-gating would
            % delete cases non-randomly w.r.t. group/visit downstream.
            t_x1_full = coefs_all(j,2) / coef_se_all(j,2);
            t_x2_full = coefs_all(j,3) / coef_se_all(j,3);
            partial_corr_x1(j) = t_x1_full / sqrt(t_x1_full^2 + df_full); %this is equivalenet to partialcorr(yv, x2v, x1v)
            partial_corr_x2(j) = t_x2_full / sqrt(t_x2_full^2 + df_full); %equivalenet to partialcorr(yv, x1v, x2v)

            % ---- Fisher-z of the partial corrs (shape modeling response) ----
            z_pcorr_x1(j) = atanh(partial_corr_x1(j));
            z_pcorr_x2(j) = atanh(partial_corr_x2(j));

            % ---- Residual-magnitude ratio (FWL) and log decomposition ----
            % For x1's coefficient residualize y and x1 on [1 x2]; for x2's,
            % residualize on [1 x1]. M1 is the ratio of residual norms, computed
            % directly (not as coef/partial_corr) to stay stable when the
            % partial correlation is near 0.
            Zc1  = [ones(nj,1), x2v];
            ey1  = yv  - Zc1*(Zc1\yv);
            ex1r = x1v - Zc1*(Zc1\x1v);
            M1_x1(j) = norm(ey1) / norm(ex1r);
            Zc2  = [ones(nj,1), x1v];
            ey2  = yv  - Zc2*(Zc2\yv);
            ex2r = x2v - Zc2*(Zc2\x2v);
            M1_x2(j) = norm(ey2) / norm(ex2r);

            % log-scale decomposition responses (sign carried separately by
            % partial_corr_*). Per-row check: logAbsCoef ~= logAbsPartialCorr + logM1.
            logAbsCoef_x1(j)        = log(abs(coefs_all(j,2)));
            logAbsCoef_x2(j)        = log(abs(coefs_all(j,3)));
            logAbsPartialCorr_x1(j) = log(abs(partial_corr_x1(j)));
            logAbsPartialCorr_x2(j) = log(abs(partial_corr_x2(j)));
            logM1_x1(j)             = log(M1_x1(j));
            logM1_x2(j)             = log(M1_x2(j));
        end

        VIF = getVIF(x1, x2);
        lowVif = ~isnan(VIF) && VIF <= vif_threshold;

        % --- Apply VIF filter (full model) ---
        if lowVif
            coefs_lowvif   = coefs_all;
            coef_se_lowvif = coef_se_all;
            coef_p_lowvif  = coef_p_all;
        else
            coefs_lowvif   = nan(n, p_full);
            coef_se_lowvif = nan(n, p_full);
            coef_p_lowvif  = nan(n, p_full);
        end

        VIF_col = repmat(VIF, n, 1);
        x1_col = repmat(x1,1,n)'; %save this value (kind of waste of space, repeated for each stride)
        x2_col = repmat(x2,1,n)';
        results = [coefs_all,         coefs_lowvif, ...
                   coef_se_all,       coef_se_lowvif, ...
                   coef_p_all,        coef_p_lowvif, ...
                   R2,                VIF_col];

        % --- Names ---
        param_labels   = ["intercept", "x1react", "x2context"];
        uni_x1_labels  = ["intercept", "x1react"];
        uni_x2_labels  = ["intercept", "x2context"];
        var_names = [ ...
            "coef_all_"     + param_labels, ...
            "coef_lowvif_"  + param_labels, ...
            "se_all_"       + param_labels, ...
            "se_lowvif_"    + param_labels, ...
            "pval_all_"     + param_labels, ...
            "pval_lowvif_"  + param_labels, ...
            "R2", "VIF"];

        if computeExploratory
            % ============ EXPLORATORY: identity check, VIF gating, output ============
            % ---- Built-in identity check (FWL): coef = partial_corr * M1 ----
            % Verified per row on strides where the full model was fit. M1 >= 0
            % carries magnitude; partial_corr carries the sign. A violation here
            % signals a sample/design mismatch and must be fixed before any Step-2
            % decomposition is interpreted. The relative tolerance is loose enough
            % to absorb finite-precision error at high VIF (ill-conditioned X'X)
            % yet tight enough to catch a genuine bug.
            idChk = ~isnan(coefs_all(:,2)) & ~isnan(partial_corr_x1) & ~isnan(M1_x1);
            if any(idChk)
                relTol = 1e-6;
                lhs1 = coefs_all(idChk,2);  rhs1 = partial_corr_x1(idChk) .* M1_x1(idChk);
                lhs2 = coefs_all(idChk,3);  rhs2 = partial_corr_x2(idChk) .* M1_x2(idChk);
                err1 = max(abs(lhs1 - rhs1) ./ max(1, abs(lhs1)));
                err2 = max(abs(lhs2 - rhs2) ./ max(1, abs(lhs2)));
                assert(err1 <= relTol && err2 <= relTol, ...
                    'multi_regress:identityViolation', ...
                    ['FWL identity coef = partial_corr * M1 failed ' ...
                     '(max rel err: x1react = %g, x2context = %g). ' ...
                     'This signals a sample/design mismatch bug.'], err1, err2);
            end

            % Gated Step-2/Step-3 responses, so the low-VIF sample (as in 1.1)
            % is available WITHOUT any R-side VIF filtering. VIF is one scalar
            % per muscle (x1, x2 are fixed across strides and visits), so gating
            % is all-or-nothing for the muscle, exactly like the coef gating
            % above -- it never breaks the pre/post pairing.
            if lowVif
                z_pcorr_x1_lowvif           = z_pcorr_x1;
                z_pcorr_x2_lowvif           = z_pcorr_x2;
                logAbsCoef_x1_lowvif        = logAbsCoef_x1;
                logAbsCoef_x2_lowvif        = logAbsCoef_x2;
                logAbsPartialCorr_x1_lowvif = logAbsPartialCorr_x1;
                logAbsPartialCorr_x2_lowvif = logAbsPartialCorr_x2;
                logM1_x1_lowvif             = logM1_x1;
                logM1_x2_lowvif             = logM1_x2;
            else
                z_pcorr_x1_lowvif           = nan(n, 1);
                z_pcorr_x2_lowvif           = nan(n, 1);
                logAbsCoef_x1_lowvif        = nan(n, 1);
                logAbsCoef_x2_lowvif        = nan(n, 1);
                logAbsPartialCorr_x1_lowvif = nan(n, 1);
                logAbsPartialCorr_x2_lowvif = nan(n, 1);
                logM1_x1_lowvif             = nan(n, 1);
                logM1_x2_lowvif             = nan(n, 1);
            end

            results = [results, ...
                   coefs_x1,          coef_se_x1,        coef_p_x1,   R2_x1,  ...
                   coefs_x2,          coef_se_x2,        coef_p_x2,   R2_x2,  ...
                   F_full_vs_x1only,  p_full_vs_x1only, ...
                   F_full_vs_x2only,  p_full_vs_x2only, ...
                   cos_y_x1,          cos_y_x2, ...
                   partial_corr_x1,   partial_corr_x2, ...
                   z_pcorr_x1,        z_pcorr_x2, ...
                   M1_x1,             M1_x2, ...
                   logAbsCoef_x1,     logAbsCoef_x2, ...
                   logAbsPartialCorr_x1,  logAbsPartialCorr_x2, ...
                   logM1_x1,          logM1_x2, ...
                   z_pcorr_x1_lowvif,            z_pcorr_x2_lowvif, ...
                   logAbsCoef_x1_lowvif,         logAbsCoef_x2_lowvif, ...
                   logAbsPartialCorr_x1_lowvif,  logAbsPartialCorr_x2_lowvif, ...
                   logM1_x1_lowvif,             logM1_x2_lowvif ] ;

            var_names = [var_names, ...
                "coef_x1only_"  + uni_x1_labels, ...
                "se_x1only_"    + uni_x1_labels, ...
                "pval_x1only_"  + uni_x1_labels, ...
                "R2_x1reactonly" , ...
                "coef_x2only_"  + uni_x2_labels, ...
                "se_x2only_"    + uni_x2_labels, ...
                "pval_x2only_"  + uni_x2_labels, ...
                "R2_x2contextonly",...
                "F_full_vs_x1reactonly",  "pval_full_vs_x1reactonly", ...
                "F_full_vs_x2contextonly",  "pval_full_vs_x2contextonly", ...
                "cos_y_x1react",          "cos_y_x2context", ...
                "partial_corr_y_x1react",  "partial_corr_y_x2context", ...
                "z_partial_corr_y_x1react",  "z_partial_corr_y_x2context", ...
                "M1_x1react",  "M1_x2context", ...
                "logAbsCoef_x1react",  "logAbsCoef_x2context", ...
                "logAbsPartialCorr_x1react",  "logAbsPartialCorr_x2context", ...
                "logM1_x1react",  "logM1_x2context", ...
                "z_partial_corr_lowvif_y_x1react",  "z_partial_corr_lowvif_y_x2context", ...
                "logAbsCoef_lowvif_x1react",  "logAbsCoef_lowvif_x2context", ...
                "logAbsPartialCorr_lowvif_x1react",  "logAbsPartialCorr_lowvif_x2context", ...
                "logM1_lowvif_x1react",  "logM1_lowvif_x2context"];
        end

        if saveResidAndXs
           results = [results, resid_full, x1_col, x2_col,resid1,resid2];
           var_names = [var_names, strcat("resid ", string(1:ninterval)),...
            strcat("regressor_x1react ", string(1:ninterval)),...
            strcat("regressor_x2context ", string(1:ninterval)),...
            strcat("resid_x1reactonly ", string(1:ninterval)),...
            strcat("resid_x2contextonly ", string(1:ninterval))];
        end
    end

    function [b, se, pval, R2, SSres, df, resid] = fit_ols(X, y, SStot)
        % OLS fit of y on X by the normal equations. Assumes X already contains
        % an intercept column if one is wanted, and that all NaN handling has
        % been done by the caller. SStot is passed in (not recomputed) so
        % multiple nested fits on the same y share one R^2 denominator.
        %
        % [OUTPUTARGS]
        %   - b: 1-by-p coefficient estimates (returned transposed as a row so
        %       results stack easily in the caller).
        %   - se: 1-by-p standard errors of b.
        %   - pval: 1-by-p two-sided t-test p-values for H0: b_k = 0.
        %   - R2: 1 - SSres/SStot.
        %   - SSres: residual sum of squares (returned for nested F-tests).
        %   - df: residual degrees of freedom, m - p (returned for F-tests).
        %   - resid: m-by-1 residual vector, y - X*b.
        %
        % [INPUTARGS]
        %   - X: m-by-p design matrix, full column rank; intercept column
        %       included by the caller if wanted.
        %   - y: m-by-1 response.
        %   - SStot: total sum of squares of y, sum((y - mean(y)).^2), passed in
        %       so nested fits on the same y share one R^2 denominator.
        %
        % See also: regress, fitlm, tcdf
        %
        
        [nSample, numParam]  = size(X);
        b       = (X' * X) \ (X' * y);
        resid   = y - X * b;
        SSres   = sum(resid.^2);
        R2      = 1 - SSres / SStot;
        df      = nSample - numParam;
        sigma2  = SSres / df;
        se      = sqrt(sigma2 * diag(inv(X' * X)));
        tstat   = b ./ se;
        pval    = 2 * (1 - tcdf(abs(tstat), df));

        %transpose the return variable so that they can easily be put into
        %the return matrix
        b = b'; se = se'; pval = pval'; 
    end

    function VIF = getVIF(x1,x2)
        % Variance inflation factor for a two-predictor design, VIF = 1/(1-r^2),
        % where r is the Pearson correlation between x1 and x2 over the rows
        % where both are non-NaN. Symmetric in x1/x2 (both predictors share the
        % same VIF in a two-regressor model). Returns NaN if fewer than 2 valid
        % pairs remain.
        %
        % [OUTPUTARGS]
        %   - VIF: scalar variance inflation factor, or NaN if < 2 valid pairs.
        %
        % [INPUTARGS]
        %   - x1, x2: equal-length vectors; rows with NaN in either are dropped.
        %
        % See also: corr
        %
        vmask = ~isnan(x1) & ~isnan(x2);
        if sum(vmask) >= 2
            r   = corr(x1(vmask), x2(vmask));
            VIF = 1 / (1 - r^2);
        else
            VIF = NaN;
        end
    end
end