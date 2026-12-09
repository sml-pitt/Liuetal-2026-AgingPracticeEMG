function data = recalculateCommonMuscleNorms(data, commonMuscles)
    % Recalculate the norms that involves multiple muscles to represent
    % common muscles' norm only. This is applicable to older adults group
    % where there are more muscles collected than younger adults and we
    % want to compare norm of all common muscles between groups.
    %Note this class is written to be very specific intentionally and non-abstract
    %because of the specificu use case, can extent and make it more
    %abstract in fututre iterations.
    %
    % [OUTPUTARGS]
    %   - data: struct with fields for different visits and each field is a
    %       groupAdaptation data with new norm calculated. The common
    %       muscle norm will take existing naes such as
    %       BothLegEMGL2normRawUnit, while the old norms that include all
    %       muscles collected will have name
    %       BothLegEMGL2normRawUnitAvg_AllMs. The renaming is that OA and
    %       YA will share common parameter names for easier comparison and
    %       plotting.
    %
    % [INPUTARGS]
    %    - data: struct with fields for different visits and each field is a
    %       groupAdaptation data whose norm will be recalculated.
    %   - commonMuscles: cell array of strings with common muscle names
    %   including f/s to start and the _s ending tag, if doesn't come with
    %   the _s tag will first append it
    %   (e.g, {'fMG_s','fPER_s','sMG_s','sPER_s'};
    %       
    % Examples:
    % See usage in \NIRS_Automaticity\+emgAnalysis\Step1_checkNormQuality.m
    % and \NIRS_Automaticity\+emgAnalysis\Step2_normAnalysis.m
    %
    % $Author: Shuqi Liu $	$Date: 2026/04/09 11:56:25 $	$Revision: 0.1 $
    % Copyright: Sensorimotor Learning Laboratory 2026
    
    %% get commonmuscle without the f/s and append Asym
    %if the _s is not included already, first append it
    if ~endsWith(commonMuscles{1},'_s')
        commonMuscles=strcat(commonMuscles,'_s'); %i think this is necessary 
        % for us to get the right EMG by interval data, bc we also have medfGLUxxx which i don't know what it is
    end
    commonAsymMuscles = unique(cellfun(@(x) x(2:end-2), commonMuscles, 'UniformOutput', false));
    commonAsymMuscles = strcat(commonAsymMuscles, 'Asym');
    normsToUpdate = {'L2normRawUnit','L2normPercentUnit'};
    fds = fieldnames(data);
    tic
    for f = 1:numel(fds)
        fprintf('Updating norms for %s\n',fds{f});
        for i = 1:numel(data.(fds{f}).adaptData)
            curdata = data.(fds{f}).adaptData{i};
            counter = 1;
            %allocate an arbitrarily large array
            newData = nan(size(curdata.data.Data,1),100); 
            newLabels = cell(1,100);
            newDescription = cell(1,100);
            for rmBias  = [0,1]
                if rmBias
                    labelSuffix = 'Unbiased';
                else
                    labelSuffix = '';
                end
                for n = 1:numel(normsToUpdate)
                    relevantIndivNorms = (contains(curdata.data.labels,commonMuscles) & ...
                        endsWith(curdata.data.labels,[normsToUpdate{n} labelSuffix]));
                    % curdata.data.labels(relevantIndivNorms)
                    %expect 20, do a sanity check
                    if sum(relevantIndivNorms) ~= length(commonMuscles)
                        error('Different than expected number of individual norm parameters found. Check your data. Expected: %d = commonMuscles length, found: %d = %s norm length',...
                            length(commonMuscles),sum(relevantIndivNorms),normsToUpdate{n});
                    end
    
                    %do one at a time, ,'slowLeg','fastLeg'
                    newData(:,counter) = sqrt(sum(curdata.data.Data(:,relevantIndivNorms).^2,2,'omitnan')); %manually recalculate norms with the relvant muscles again.
                    newLabels{counter} = ['BothLegEMG' normsToUpdate{n} labelSuffix];
                    %use old description
                    newDescription{counter} = curdata.data.description(ismember(curdata.data.labels,newLabels{counter}));
                    counter = counter + 1;
    
                    newData(:,counter) = sqrt(sum(curdata.data.Data(:,relevantIndivNorms).^2,2,'omitnan'))./sum(~isnan(curdata.data.Data(:,relevantIndivNorms)),2); %manually recalculate norms with the relvant muscles again.
                    newLabels{counter} = ['BothLegEMG' normsToUpdate{n} 'Avg' labelSuffix];
                    newDescription{counter} = curdata.data.description(ismember(curdata.data.labels,newLabels{counter}));
                    counter = counter + 1;
                    
                    if n == 1 %add # muscles only once
                        newData(:,counter) = sum(~isnan(curdata.data.Data(:,relevantIndivNorms)),2);
                        newLabels{counter} = ['BothLegEMGL2normNumMuscles' labelSuffix];
                        newDescription{counter} = curdata.data.description(ismember(curdata.data.labels,newLabels{counter}));
                        counter = counter + 1;
                    end
                    
                    for legs = {'slow','fast'}
                        relevantIndivNorms = (contains(curdata.data.labels,commonMuscles(startsWith(commonMuscles,legs{1}(1)))) & ...
                            endsWith(curdata.data.labels,[normsToUpdate{n} labelSuffix]));
                        newData(:,counter) = sqrt(sum(curdata.data.Data(:,relevantIndivNorms).^2,2,'omitnan')); %manually recalculate norms with the relvant muscles again.
                        newLabels{counter} = [legs{1} 'LegEMG' normsToUpdate{n} labelSuffix];
                        %use old description
                        newDescription{counter} = curdata.data.description(ismember(curdata.data.labels,newLabels{counter}));
                        counter = counter + 1;
        
                        newData(:,counter) = sqrt(sum(curdata.data.Data(:,relevantIndivNorms).^2,2,'omitnan'))./sum(~isnan(curdata.data.Data(:,relevantIndivNorms)),2); %manually recalculate norms with the relvant muscles again.
                        newLabels{counter} = [legs{1}  'LegEMG' normsToUpdate{n} 'Avg' labelSuffix];
                        newDescription{counter} = curdata.data.description(ismember(curdata.data.labels,newLabels{counter}));
                        counter = counter + 1;
    
                        if n == 1 %add # muscles only once
                            newData(:,counter) = sum(~isnan(curdata.data.Data(:,relevantIndivNorms)),2);
                            newLabels{counter} = [legs{1}  'LegEMGL2normNumMuscles' labelSuffix];
                            newDescription{counter} = curdata.data.description(ismember(curdata.data.labels,newLabels{counter}));
                            counter = counter + 1;
                        end
                    end

                    %recompute the asym norm
                    relevantIndivNorms = contains(curdata.data.labels,commonAsymMuscles) & ...
                        endsWith(curdata.data.labels,[normsToUpdate{n} labelSuffix]);
                    newData(:,counter) = sqrt(sum(curdata.data.Data(:,relevantIndivNorms).^2,2,'omitnan')); %manually recalculate norms with the relvant muscles again.
                    newLabels{counter} = ['BothLegsAsym' normsToUpdate{n} labelSuffix];
                    %use old description
                    newDescription{counter} = curdata.data.description(ismember(curdata.data.labels,newLabels{counter}));
                    counter = counter + 1;
    
                    newData(:,counter) = sqrt(sum(curdata.data.Data(:,relevantIndivNorms).^2,2,'omitnan'))./sum(~isnan(curdata.data.Data(:,relevantIndivNorms)),2); %manually recalculate norms with the relvant muscles again.
                    newLabels{counter} = ['BothLegsAsym' normsToUpdate{n} 'Avg' labelSuffix];
                    newDescription{counter} = curdata.data.description(ismember(curdata.data.labels,newLabels{counter}));
                    counter = counter + 1;

                    if n == 1 %add # muscles only once
                        newData(:,counter) = sum(~isnan(curdata.data.Data(:,relevantIndivNorms)),2);
                        newLabels{counter} = ['BothLegsAsymL2normNumMuscle' labelSuffix];
                        newDescription{counter} = curdata.data.description(ismember(curdata.data.labels,newLabels{counter}));
                        counter = counter + 1;
                    end
                end 
            end
            
            % first rename the old parameters.
            paramsToUpdateIdx = (contains(curdata.data.labels,normsToUpdate) & ...
                contains(curdata.data.labels,{'Both','fast','slow'})) | ...
                contains(curdata.data.labels,'L2normNumMuscle');

            newName = strcat(curdata.data.labels(paramsToUpdateIdx),'_allMs');
            %TODO: if the _allMs already exists, don't touch it, otherwise
            %might keep overwritting it.
            %TODO: ideally I would like to update the description too using the line below,
            % but that's not supported in labtool right now (needs a simple labtool
            % modificiation)
            % newDesp = strcat('Old parameter calculated for all muscles collected in this participant. The corresonding parameter without the _allMs corresponsd to norms calcualted with commonmuscles only',...
            %     curdata.data.description(paramsToUpdateIdx));
            % curdata = curdata.renameParams(curdata.data.labels(paramsToUpdateIdx),newName, newDesp);
            curdata = curdata.renameParams(curdata.data.labels(paramsToUpdateIdx),newName);
                        
            %first remove extra empty space
            newData(:,counter:end) = [];
            newLabels(:,counter:end) = [];
            newDescription(:,counter:end) = [];
            %now append
            curdata.data=curdata.data.appendData(newData,newLabels,newDescription);
            %assign cur data back to the struct
            data.(fds{f}).adaptData{i} = curdata;
        end
        toc
    end
end