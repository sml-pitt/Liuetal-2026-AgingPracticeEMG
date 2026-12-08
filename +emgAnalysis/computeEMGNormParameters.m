function adaptData = computeEMGNormParameters(info, inputdataPath, normalizationRefCond, biasRemovalCond)
    %Compute and append EMGnorm parameters to the adaptationData object. The
    %following parameters will be added:
    %   - L2norm of 1) each muscle, 2) all msucles in 1 leg, 3) all muscles in both
    %   legs, 4) asymmetry per muscle, 5) asymmetry for the whole leg.
    %   6) an average norm parameter for the norm per leg or for both legs, and 
    %   asym norm for the whole leg will also be computating by taking
    %   norm/#muscles. The # of muscles representing non-nan  contributing muscles 
    %   (e.g., if 1 muscle is all nan for a stride, the
    %   average will = norm / (total #muscles - 1).
    %   - all the parameters above will be computed in the original voltage unit
    %   - in percentage unit after normalizing data to normalizationRefCond
    %   - after bias removal in original voltage unit
    %   - after bias removal in percentage unit.
    % 
    % Examples: 
    % 
    % Provide sample usage code here
    % 
    % [Prerequisite]
    % This requires the normalization trial to be available
    %   with EMG parameters properly calculated such that we can run the linear
    %   stretchning properly by referencing the min/max from the reference trial
    %   (e.g., TMBase or OGBase).
    %
    % [OUTPUTARGS]
    %   - adaptData: adaptataionData object with the new EMG norm parameters
    %       added. It's up to the caller fnction to save the file.
    %
    % [INPUTARGS]
    %   - info: the c3d2mat info file, this will be used to find relevant
    %       muscle labels
    %   - inputdataPath: a string representing the full datapath to load the adapt data params
    %       file
    %       (e.g.,X:\Shuqi\YANirsAutomaticityStudy\Data\ParamsForGroupPlot\V01\WtoNorm\AUC01V01params.mat)
    %   - normalizationRefCond: string representing the conditon name that will
    %       be used to normalize the EMG data, i.e., all EMG data will be stretched
    %       in reference to the last 40 stirdes (excluding the last 5) of this refcondition such that 100%
    %       = max of the ref condition, 0 = min of the ref condition.
    %   - biasRemovalCond: OPTIONAL. string representing the condition name to
    %       use to compute bias removed EMG norm. if provided, will remove bias using the providec condition and
    %       ignore the trial type (e.g., if provided 'OGBase' will remove
    %       OGBase for all types of trials including TM, etc.)
    %       If not provided, will use default bias removal behavior which looks
    %       for trial type specific baseline (see
    %       labTools\classes\dataStructs\@adaptationData\removeBiasV4.m)
    %       
    % See also: labTools\classes\dataStructs\@adaptationData\removeBiasV4.m
    %
    % $Author: Shuqi Liu $	$Date: 2026/04/02 11:44:22 $	$Revision: 0.1 $
    % Copyright: Sensorimotor Learning Laboratory 2026

    if nargin < 4 || isempty(biasRemovalCond)
        biasRemovalCond = [];
    else
        biasRemovalCond = repmat(biasRemovalCond,1,10); %repeat the same condition for arbitrary # of times to cover all trial types 
        %the trial types can be: TM, OG, TM, TR, NIM (that's what we know so
        %far, and the code in removeBiasV4 will call
        %removebias(biasCond{typeIdx})
    end
    
    %TODO: give user a choice on which reference they would like to use, if not
    %provided, maybe use the one with either the max avg during the last 40
    %strides, the idea being that condition will be the condition with maximum
    %activation, though probbaly better to default to something for consistency
    %across people
    %TODO: ideally we will do this per person per trial, after EMG param is calculated for
    %Baseline refCond, we will retrospectively go back to calculate this
    %parameter for all trials so that the expData and adaptData will both have
    %this information and flush and recompute will work accordingly.
    %For my current usecase, I want either all new params files, or a new group
    %data object file that contains EMGnorm and cosine stride by stride.
    %EMGnorm is standalone per session, so should be part of the params and
    %group data, one thing at a time, for now do this per person per session
    %and recreate params so that this can be easily integrated into labtool.
    %cosine should be a separate data objects because it's cosine against
    %session3 SS. 
    
    %% Load data and normalize the data
    %get last 40 excluding the last 5, and average across strides by nanmean
    refEp = defineEpochs({normalizationRefCond}, {normalizationRefCond},-40,0,5,'nanmean');
    
    groupData=adaptationData.createGroupAdaptData(inputdataPath);
    % groupData = groupData.removeBadStrides;
    
    % In case there is already old parameters that
    %have normalized data, named as Normxx, get them and rename to a
    %nonsense string so that new clean normalized parameters can be created
    %without confusion. This use case is rare because in the current flow
    %we never save the normalized groupAdaptationData
    ss =groupData.adaptData{1}.data.getLabelsThatMatch('^Norm');
    s2 = regexprep(ss,'^Norm','dsjrs'); %this renames Norm xx to dsjrs a
    % nonsense string, to avoid using old Normxx parameters
    groupData=groupData.renameParams(ss,s2);
    
    % Set up muscle labels
    muscleLabels = [info.EMGList1, info.EMGList2];
    muscleLabels = muscleLabels(~(cellfun(@isempty,muscleLabels) | startsWith(muscleLabels,'sync')));
    muscleLabels = unique(cellfun(@(x) x(2:end),muscleLabels,'UniformOutput',false));
    newLabelPrefix = groupData.adaptData{1}.data.labels(startsWith(groupData.adaptData{1}.data.labels,strcat('f',muscleLabels,'_s')) | ...
        startsWith(groupData.adaptData{1}.data.labels,strcat('s',muscleLabels,'_s')));
    newLabelPrefix = unique(cellfun(@(x) x(1:end-2), newLabelPrefix,'UniformOutput',false));
    
    %if no normalizationRefCond provided, look for one now.
    if nargin < 3 || isempty(normalizationRefCond)
        warning('No normalization condition provided. Will look for OGBase, then TMBase, then NIMBase, then TRBase, then TSBase, if none present, will look for trial1 type base');
        ordersToTry = {'OG','TM','NIM','TR','TS',...
            groupData.adaptData{1}.trialTypes{find(~cellfun(@isempty,groupData.adaptData{1}.trialTypes),1)}};
        
        for o = ordersToTry
            normalizationRefCond = groupData.adaptData{1}.metaData.getConditionsThatMatchV2('base', o{1});
            if ~isempty(normalizationRefCond)
                break %found a match break
            end
        end
     end

    fprintf('\nNormalizing the data using %s\n', normalizationRefCond);
    %this function call will create new parameters as NormsTA_s 1 etc. for all
    %muscles with the linearly stretched data.
    groupData = groupData.normalizeToBaselineEpoch(newLabelPrefix,refEp);
    
    %rename the new parameters from NormsTA_s 1 into sTAs 1 etc. for 12
    %intervals and all muscles
    ll=groupData.adaptData{1}.data.getLabelsThatMatch('^Norm');
    l2=regexprep(regexprep(ll,'^Norm',''),'_s','s');
    groupData=groupData.renameParams(ll,l2);
    
    %at this point, the raw data is in format sTA_s 1, the normalized data
    %is in sTAs 1
    rawDataLabelPrefix = newLabelPrefix; %save the old prefix to extract the voltage data
    normalizedDataLabelPrefix = regexprep(newLabelPrefix,'_s','s');
    
    adaptData = groupData.adaptData{1};
    
    clear l1 l2 newLabelPrefix s2 ss
    
    %% Allocate space a prior
    % use an array to collect all other data that's not by muscle.
    newData = nan(size(adaptData.data.Data,1),200); %allocate an arbitrarily large array
    newLabels = cell(1,200);
    newDescp = cell(1,200);
    newDataCol = 1;
    
    %% Extract data for biased and non-biased data
    adaptDataOriginal = adaptData;
    for rmBiase = [0,1]
        if rmBiase
            %Bias removal can be done manually or by calling remove bias. They don't
            %get the same results, checked that the TMBase we get from calling the
            %getEpochData TMBase is not the same as the base we get rom callig
            %removeBiasV4. Some values are the same, some are not, didn't figure out
            %why. For now wil rely on calling removebias
            adaptData = adaptDataOriginal.removeBias(biasRemovalCond);
            labelSuffix = 'Unbiased';
            descpSuffix = ['Before any parameter computation, the data is first unbiased by tasking current data - ' normalizationRefCond];
        else
            adaptData = adaptDataOriginal;
            labelSuffix = '';
            descpSuffix = '';
        end
    
        %% For each muscle, get L2 norm in original unit + in percentage unit
        bothLegsColsIdx = nan(numel(normalizedDataLabelPrefix),numel(adaptData.data.labels)); %for each muscle, store the binary array of where the corresponding column of data is
        bothLegsColsIdx_rawUnit = nan(numel(normalizedDataLabelPrefix),numel(adaptData.data.labels));
        allnanMuslcesByStride = false(size(adaptData.data.Data,1),numel(normalizedDataLabelPrefix)); %stride x muscles
        for i = 1:numel(normalizedDataLabelPrefix)
            %Finding the columns of the data
            dataColIdx=(cellfun(@(x) ~isempty(x),regexp(adaptData.data.labels,['^' normalizedDataLabelPrefix{i} '[ ]?\d+$'])));
            bothLegsColsIdx(i,:) = dataColIdx;
            curdata = adaptData.data.Data(:,dataColIdx);
            %record #of muscles that are all nan, compute it only once bc normalized vs raw should have the same nan content, will have 1
            %at a stride for a given muscle i that is all nan at that stride
            allnanMuslcesByStride(:,i) = any(isnan(curdata),2);
            curdata(isnan(curdata))=0; %nan are made zero to computer the norm 
            %now compute a by muscle norm, take L2 norm, over dim=2 (per rows)
            newData(:,newDataCol) = vecnorm(curdata,2,2);
            newLabels{newDataCol} = [normalizedDataLabelPrefix{i},'_L2normPercentUnit' labelSuffix];
            newDescp{newDataCol} = ['L2Norm of: ', normalizedDataLabelPrefix{i}, ' in the precentge unit '...
                'after stretching each stride to have 100% = max of nanmean of last 40 strides of' normalizationRefCond ' and 0 = min of ' normalizationRefCond ...
                'for every stride (specific OGBase 0-100% calculation see your refEp definition). Then the norm is' ...
                'computed from the vecnorm of the 12 subintervasl of the current strides. nan values are treated as 0.' ...
                descpSuffix];
            newDataCol = newDataCol + 1;
            
            %do the same for the raw unit
            dataColIdx=(cellfun(@(x) ~isempty(x),regexp(adaptData.data.labels,['^' rawDataLabelPrefix{i} '[ ]?\d+$'])));
            bothLegsColsIdx_rawUnit(i,:) = dataColIdx;
            curdata = adaptData.data.Data(:,dataColIdx);
            curdata(isnan(curdata))=0; %nan are made zero to computer the norm 
            %now compute a by muscle norm
            newData(:,newDataCol) = vecnorm(curdata,2,2);
            newLabels{newDataCol} =  [rawDataLabelPrefix{i},'_L2normPercentUnit' labelSuffix];
            newDescp{newDataCol} = ['L2Norm of: ', rawDataLabelPrefix{i}, ' in the original voltage unit for every stride, the norm is' ...
                'computed from the vecnorm of the 12 subintervasl of the current strides. nan values are treated as 0.' descpSuffix];
            newDataCol = newDataCol + 1;
        end
          
        %% compute the norm for the both legs and the avg norm (norm weighted by number of non-nan contributing muscles)
        curdata = adaptData.data.Data(:,any(bothLegsColsIdx,1));
        curdata(isnan(curdata))=0; %nan are made zero to computer the norm 
        newData(:,newDataCol) = vecnorm(curdata,2,2);
        newLabels{newDataCol} = ['BothLegEMGL2Norm' labelSuffix];
        newDescp{newDataCol} = ['L2Norm of all muscles after they are flattend as a 1D vector.' ...
            'in the percentage unit after stretching each stride to have 100% = max of nanmean of last 40 strides of ' normalizationRefCond ...
            ' and 0 = min of ' normalizationRefCond '(specific OGBase 0-100% calculation see your refEp definition). Nan values are treated as 0.' descpSuffix];
        newDataCol = newDataCol + 1;
        
        %do the norm weight by non-nan muscles
        newData(:,newDataCol) = newData(:,newDataCol-1)./sum(~allnanMuslcesByStride,2);
        newLabels{newDataCol} = ['BothLegEMGL2NormAvg' labelSuffix];
        newDescp{newDataCol}  = ['L2Norm of all muscles after they are flattend as a 1D vector divided by number of muscles that contribute to the norm.' ...
            'At any stride, if all data for a muscle is nan, the denominator will decrease by 1 (e.g., if only 19 muscles have non-nan entries, will take vecnom/19' ...
            'This ignores muscles that contain some non-nan and some nan values, they are counted as countributing muscles (this is unlikely, we would often have nans for every sub-intervals of a strides)' ...
            'The data is in the percentage unit after stretching each stride to have 100% = max of nanmean of last 40 strides of ' normalizationRefCond ...
            ' and 0 = min of ' normalizationRefCond '(specific OGBase 0-100% calculation see your refEp definition). Nan values are treated as 0.' descpSuffix];
        newDataCol = newDataCol + 1;
        
        curdata = adaptData.data.Data(:,any(bothLegsColsIdx_rawUnit,1));
        curdata(isnan(curdata))=0; %nan are made zero to computer the norm 
        newData(:,newDataCol) = vecnorm(curdata,2,2);
        newLabels{newDataCol}  = ['BothLegEMGL2NormRawUnit' labelSuffix];
        newDescp{newDataCol}  = ['L2Norm of all muscles after they are flattend as a 1D vector.' ...
            'in the raw voltage unit. Nan values are treated as 0.' descpSuffix];
        newDataCol = newDataCol + 1;
        
        newData(:,newDataCol) = newData(:,newDataCol-1)./sum(~allnanMuslcesByStride,2);
        newLabels{newDataCol}  = ['BothLegEMGL2NormRawUnitAvg' labelSuffix];
        newDescp{newDataCol}  = ['L2Norm of all muscles after they are flattend as a 1D vector divided by number of muscles that contribute to the norm.' ...
            'At any stride, if all data for a muscle is nan, the denominator will decrease by 1 (e.g., if only 19 muscles have non-nan entries, will take vecnom/19' ...
            'This ignores muscles that contain some non-nan and some nan values, they are counted as countributing muscles ' ...
            '(this is unlikely, we would often have nans for every sub-intervals of a strides)' ...
            'in the raw voltage unit. Nan values are treated as 0.' descpSuffix];
        newDataCol = newDataCol + 1;
        
        %% Get the norm per leg
        for legs = {'slow','fast'}
            curdata = adaptData.data.Data(:,any(bothLegsColsIdx(startsWith(normalizedDataLabelPrefix,legs{1}(1)),:),1));
            curdata(isnan(curdata))=0; %nan are made zero to computer the norm 
            newData(:,newDataCol) = vecnorm(curdata,2,2);
            newLabels{newDataCol}  = [legs{1} 'LegEMGL2Norm'  labelSuffix];
            newDescp{newDataCol}  = ['L2Norm of ' legs{1} ' leg muscles after they are flattend as a 1D vector.' ...
                'The data is in the percentage unit after stretching each stride to have 100% = max of nanmean of last 40 strides of ' normalizationRefCond ...
                ' and 0 = min of ' normalizationRefCond '(specific OGBase 0-100% calculation see your refEp definition). Nan values are treated as 0.' descpSuffix];
            newDataCol = newDataCol + 1;
            
            newData(:,newDataCol) = newData(:,newDataCol-1)./sum(~allnanMuslcesByStride(:,startsWith(normalizedDataLabelPrefix,legs{1}(1))),2);
            newLabels{newDataCol}  = [legs{1} 'LegEMGL2NormAvg'  labelSuffix];
            newDescp{newDataCol}  = ['L2Norm of ' legs{1} ' muscles after they are flattend as a 1D vector divided by number of muscles that contribute to the norm.' ...
                'At any stride, if all data for a muscle is nan, the denominator will decrease by 1 (e.g., if only 8 muscles have non-nan entries, will take vecnom/8' ...
                'This ignores muscles that contain some non-nan and some nan values, they are counted as countributing muscles ' ...
                '(this is unlikely, we would often have nans for every sub-intervals of a strides)' ...
                'The data is in the percentage unit after stretching each stride to have 100% = max of nanmean of last 40 strides of ' normalizationRefCond ...
                ' and 0 = min of ' normalizationRefCond '(specific OGBase 0-100% calculation see your refEp definition). Nan values are treated as 0.' descpSuffix];
            newDataCol = newDataCol + 1;
            
            curdata = adaptData.data.Data(:,any(bothLegsColsIdx_rawUnit(startsWith(rawDataLabelPrefix,legs{1}(1)),:),1));
            curdata(isnan(curdata))=0; %nan are made zero to computer the norm 
            newData(:,newDataCol) = vecnorm(curdata,2,2);
            newLabels{newDataCol}  = [legs{1} 'LegEMGL2NormRawUnit' labelSuffix];
            newDescp{newDataCol}  = ['L2Norm of ' legs{1} ' leg muscles after they are flattend as a 1D vector.' ...
                'in the raw voltage unit. Nan values are treated as 0.' descpSuffix];
            newDataCol = newDataCol + 1;
            
            newData(:,newDataCol) = newData(:,newDataCol-1)./sum(~allnanMuslcesByStride(:,startsWith(rawDataLabelPrefix,legs{1}(1))),2);
            newLabels{newDataCol}  = [legs{1} 'LegEMGL2NormRawUnitAvg' labelSuffix];
            newDescp{newDataCol}  = ['L2Norm of ' legs{1} ' muscles after they are flattend as a 1D vector divided by number of muscles that contribute to the norm.' ...
                'At any stride, if all data for a muscle is nan, the denominator will decrease by 1 (e.g., if only 8 muscles have non-nan entries, will take vecnom/8' ...
                'This ignores muscles that contain some non-nan and some nan values, they are counted as countributing muscles ' ...
                '(this is unlikely, we would often have nans for every sub-intervals of a strides)' ...
                'in the raw voltage unit. Nan values are treated as 0.' descpSuffix];
            newDataCol = newDataCol + 1;
        end
        
        %% Get asym norm per muscle
        %first identify pairs of match
        allmusclesAsym = [];
        allmusclesAsym_rawUnit = [];
        
        allnanAsymMuslcesByStride = false(size(adaptData.data.Data,1),numel(muscleLabels)); %stride x muscles
        allnanAsymMuslcesByStride_rawunit = false(size(adaptData.data.Data,1),numel(muscleLabels)); %stride x muscles
        i = 1;
        for m = muscleLabels
            %first identify the prefix for this muscle, then look for match in
            %al labels that start with the prefix and ends with digits
            fastCol=cellfun(@(x) ~isempty(x),regexp(adaptData.data.labels,...
                ['^' normalizedDataLabelPrefix{startsWith(normalizedDataLabelPrefix,['f' m{1}])} '[ ]?\d+$']));
            fastdata = adaptData.data.Data(:,fastCol);
    
            slowCol = cellfun(@(x) ~isempty(x),regexp(adaptData.data.labels,...
                ['^' normalizedDataLabelPrefix{startsWith(normalizedDataLabelPrefix,['s' m{1}])} '[ ]?\d+$']));
            slowdata = adaptData.data.Data(:,slowCol);
            if ~isempty(fastdata) && ~isempty(slowdata)
                asymdata = fastCol - slowCol; %strides x 12
                allnanAsymMuslcesByStride(:,i) = any(isnan(asymdata),2);
                allmusclesAsym=[allmusclesAsym,asymdata]; %concatenate horizontally to get strides x n where n = 12x# of muscles with both legs recorded where asym can be computed
                asymdata(isnan(asymdata))=0; %nan are made zero to computer the norm 
                newData(:,newDataCol) = vecnorm(asymdata,2,2); %l2 norm over columns
                newDescp{newDataCol} = ['L2 norm of Asymmetry of ' m{1} ' between fast-slow leg in the percentage unit'...
                    'The data is in the percentage unit after stretching each stride to have 100% = max of nanmean of last 40 strides of ' normalizationRefCond ...
                    ' and 0 = min of ' normalizationRefCond '(specific OGBase 0-100% calculation see your refEp definition). Nan values are treated as 0.' descpSuffix];
                newLabels{newDataCol} = [m{1} 'AsymL2Norm' labelSuffix];
                newDataCol = newDataCol+1;
            end
        
            fastCol = startsWith(rawDataLabelPrefix,['f' m{1}]);
            fastdata = adaptData.data.Data(:,fastCol);
            slowCol = startsWith(rawDataLabelPrefix,['s' m{1}]);
            slowdata = adaptData.data.Data(:,slowCol);
            if ~isempty(fastdata) && ~isempty(slowdata)
                asymdata = fastCol - slowCol; %strides x 12
                allnanAsymMuslcesByStride_rawunit(:,i) = any(isnan(asymdata),2);
                allmusclesAsym_rawUnit=[allmusclesAsym_rawUnit,asymdata]; %concatenate horizontally to get strides x n where n = 12x# of muscles with both legs recorded where asym can be computed
                asymdata(isnan(asymdata))=0; %nan are made zero to computer the norm 
                newData(:,newDataCol) = vecnorm(asymdata,2,2); %l2 norm over columns
                newDescp{newDataCol} = ['L2 norm of Asymmetry of ' m{1} ' between fast-slow leg in the raw voltage unit' descpSuffix];
                newLabels{newDataCol} = [m{1} 'AsymL2NormRawUnit' labelSuffix];
                newDataCol = newDataCol+1;
            end
            i = i + 1; %increment the counter
        end
        
        %% get the whole leg asym norm
        allmusclesAsym(isnan(allmusclesAsym))=0; %nan are made zero to computer the norm 
        newData(:,newDataCol) = vecnorm(allmusclesAsym,2,2); %l2 norm over columns
        newLabels{newDataCol} = ['BothLegsAsymL2Norm' labelSuffix];
        newDescp{newDataCol} = ['L2 norm of Asymmetry of all muscles between fast-slow leg in the percentage unit'...
            'fter they are flattend as a 1D vector.' ...
            'The data is in the percentage unit by stretching each stride to have 100% = max of nanmean of last 40 strides of ' normalizationRefCond ...
            ' and 0 = min of ' normalizationRefCond '(specific OGBase 0-100% calculation see your refEp definition). Nan values are treated as 0.' descpSuffix];
        newDataCol = newDataCol+1;
        
        %get the whole leg asym avg norm, weighted by # of contributing muscles
        newData(:,newDataCol) = newData(:,newDataCol-1)./sum(~allnanAsymMuslcesByStride(:,2)); %get total non-nan muscles count per stride
        newLabels{newDataCol}  = ['BothLegsAsymL2NormAvg' labelSuffix];
        newDescp{newDataCol}  = ['L2Norm of Asymmetry of all muscles between fast-slow leg in the percentage unit, '...
            'after they are flattend as a 1D vector, divided by number of muscles that contribute to the norm.' ...
                'At any stride, if all data for a muscle is nan, the denominator will decrease by 1 (e.g., if only 8 muscles have non-nan entries, will take vecnom/8' ...
                'This ignores muscles that contain some non-nan and some nan values, they are counted as countributing muscles ' ...
                '(this is unlikely, we would often have nans for every sub-intervals of a strides)' ...
                'The data is in the percentage unit by stretching each stride to have 100% = max of nanmean of last 40 strides of ' normalizationRefCond ...
                ' and 0 = min of ' normalizationRefCond '(specific OGBase 0-100% calculation see your refEp definition). Nan values are treated as 0.' descpSuffix];
        newDataCol = newDataCol + 1;
        
        %get whole leg asym norm in raw unit
        allmusclesAsym_rawUnit(isnan(allmusclesAsym_rawUnit))=0; %nan are made zero to computer the norm 
        newData(:,newDataCol) = vecnorm(allmusclesAsym_rawUnit,2,2); %l2 norm over columns
        newLabels{newDataCol} = ['BothLegsAsymL2NormRawUnit' labelSuffix];
        newDescp{newDataCol} = ['L2 norm of Asymmetry of all muscles between fast-slow leg in the raw voltage unit' descpSuffix];
        newDataCol = newDataCol+1;
        
        %get the whole leg avg norm, weighted by # of contributing muscles
        newData(:,newDataCol) = newData(:,newDataCol-1)./sum(~allnanAsymMuslcesByStride_rawunit(:,2)); %get total non-nan muscles count per stride
        newLabels{newDataCol}  = ['BothLegsAsymL2NormRawUnitAvg' labelSuffix];
        newDescp{newDataCol}  = ['L2Norm of Asymmetry of all muscles between fast-slow leg in the raw voltage unit, '...
            'after they are flattend as a 1D vector, divided by number of muscles that contribute to the norm.' ...
                'At any stride, if all data for a muscle is nan, the denominator will decrease by 1 (e.g., if only 8 muscles have non-nan entries, will take vecnom/8' ...
                'This ignores muscles that contain some non-nan and some nan values, they are counted as countributing muscles ' ...
                '(this is unlikely, we would often have nans for every sub-intervals of a strides)' ...
                 descpSuffix];
        newDataCol = newDataCol + 1;
    end
    
    %% Extracted all parameters, now remove the extra empty space and append the parameters
    newData(:,newDataCol:end) = [];
    newLabels(:,newDataCol:end) = [];
    newDescp(:,newDataCol:end) = [];
    
    %popuate new data
    adaptData.data=adaptData.data.appendData(newData,newLabels,newDescp);
end
%% Save the param file into the original location
%TODO: when integrating, this will not be done, will rely on the downstream
%fcn call to save this.
%TODO: or use this, and add a warning in flush and recompute that you will
%lose NORM parameters.
% save(savepath,'adaptData','-v7.3');