function groupData = appendEMGCosToSS(groupData, muscleLabels, epSS)
    %Compute cos(currData, SSfromDay3), do so for every single stride using
    %the 1x12 discretized EMG wave form. Append a parameter for each
    %muscle, for each leg, then for both legs combined
    %Note that is a cross session parameters, and assume each session's data has been properly normalized.
    %and will only be computed
    %based on normalized and biased data (percentUnit)
    %TODO/Improvement: append a parameter for the asym per muscle, and asym between
    %legs. Can add this for unbiased data nd raw unit data,
    %won't do for now. (will do that in future batch since those parameters are not
    %used right now).    
    % Examples: 
    % 
    % [Prerequisite]
    %
    % [OUTPUTARGS]
    %   - adaptData: adaptataionData object with the new EMG norm parameters
    %       added. It's up to the caller fnction to save the file.
    %
    % [INPUTARGS]
    %   - groupData: a struct of groupAdaptationData objects for each visits to add parameters for all
    %   adaptData, assume the groupData will have fields, Post which
    %   contains a condition Adaptation and has at least 45 strides
    %   - muscleLabels: cell array of strings that represent the
    %       muscleLabels, contains unique muscle names only including the f/s. e.g., 
    %       {'fBF'	'fGLU'	'sLG'	'sMG'}. All muscle names provided here
    %       will have a cosine computed 
    %   - epSS: a dataset indicating when is the SS epoch, this will be
    %       used on the post data and likely this should be -45:-5 in
    %       Adaptation
    %       
    % See also: 
    %
    % $Author: Shuqi Liu $	$Date: 2026/04/30 11:44:22 $	$Revision: 0.1 $
    % Copyright: Sensorimotor Learning Laboratory 2026
       
    %% Check inputs 
    assert(isfield(groupData,'Post'), ...
            'Post must be a field from the input groupData structs.');

    assert(isa(groupData.Post,'groupAdaptationData'), ...
            'input groupData.Post must be a groupAdaptationData objects');
       
    %% Extract data and compute cosine per sub in the struct
    %normalized data in format NormsTA_s 1
    newLabelPrefix = strcat('Norm',muscleLabels,'_s');
    numSub = numel(groupData.Post.ID);
    dataField = fields(groupData);
    dataField = setdiff(dataField,'Post'); %find non post data field
    for s = 1:numSub
        adaptDataPost = groupData.Post.adaptData{s};
        idWithoutVisit = groupData.Post.ID{s}(1:5); %take first 5 digits only without the V0#
        fprintf('\nAppending cosine data to subject: %s',idWithoutVisit);

        adaptDataOtherVs = {}; %store adapt data for this person in other visits.
        %for each subject, allocate new arrays per field
        %clear if exist to start a new array
        clear newData newLabels newDescp newDataCol
        %for all variables, they are cell arrays with location1 is for post, then 2-n is for other visits in order dataField
        %start location1 on post, newData1 to have same size as the post strides, 
        newData{1} = nan(size(adaptDataPost.data.Data,1),200);
        newLabels{1} = cell(1,200);
        newDescp{1} = cell(1,200);
        newDataCol{1} = 1; %counter
        for df = 1:numel(dataField) %allocate for the other field (visits)
            newLabels{df+1} = cell(1,200);
            newDescp{df+1} = cell(1,200);
            newDataCol{df+1} = 1; %counter, this points at the next empty column to fill in data
            %for each field, find the corresponding adaptData
            %search for subject ID instead of using the index s incase
            %each field has diff number of subjects (e.g., YA pre will
            %have 20 subs but post has 21)
            subIdx = contains(groupData.(dataField{df}).ID, idWithoutVisit);
            if any(subIdx)
                adaptDataOtherVs{df} = groupData.(dataField{df}).adaptData{subIdx};
                %allocate to have rows = strides in this session
                newData{df+1} = nan(size(adaptDataOtherVs{df}.data.Data,1),200); 
            else
                warning('Data exist for post but not for %s. Skip.........',dataField{df});
            end
        end
        
        for m = 1:numel(muscleLabels)
            %1st get reference SS data
            %returns 12x1 (12labels for 12 intervals)
            [ssdata, ~, ~] = adaptDataPost.getPrefixedEpochData(newLabelPrefix{m}, epSS,true); %pad with nans
              
            %add params
            [newData{1}, newLabels{1}, newDescp{1}, newDataCol{1}] = appendNewDataPerM(newData{1}, ...
                newLabels{1}, newDescp{1}, newDataCol{1},newLabelPrefix,m,adaptDataPost,ssdata, muscleLabels);
            
            %now compute the cosine for all the other sessions
            for i = 1:numel(adaptDataOtherVs)
                if ~isempty(adaptDataOtherVs{i}) %if there is params file, compute the cosine
                    [newData{i+1}, newLabels{i+1}, newDescp{i+1}, newDataCol{i+1}] = appendNewDataPerM(newData{i+1}, ...
                        newLabels{i+1}, newDescp{i+1}, newDataCol{i+1},newLabelPrefix,m,adaptDataOtherVs{i},ssdata,muscleLabels);
                end
            end
        end

        %Add the cosine for both legs. This returns 240x1 (12 * 20
        %musclesx1), this is in order for each newLabel
        [ssdata, ~, ~] = adaptDataPost.getPrefixedEpochData(newLabelPrefix, epSS,true); %lastArg = pad with nans
        %add params
        [newData{1}, newLabels{1}, newDescp{1}, newDataCol{1}] = appendNewDataAllM(newData{1}, ...
            newLabels{1}, newDescp{1}, newDataCol{1},newLabelPrefix,adaptDataPost,ssdata);
        %compute the cosine for both legs for all the other sessions
        for i = 1:numel(adaptDataOtherVs)
            if ~isempty(adaptDataOtherVs{i}) %if there is params file, compute the cosine
                [newData{i+1}, newLabels{i+1}, newDescp{i+1}, newDataCol{i+1}] = appendNewDataAllM(newData{i+1}, ...
                    newLabels{i+1}, newDescp{i+1}, newDataCol{i+1},newLabelPrefix,adaptDataOtherVs{i},ssdata);
            end
        end

        %append all the data for all muscles and put them back into the
        %struct of the group data
        %first do post
        adaptDataPost = addParamsToAdaptData(adaptDataPost,newData{1},newLabels{1},newDescp{1},newDataCol{1});
        groupData.Post.adaptData{s} = adaptDataPost;
        %then do the other visits
        for i = 1:numel(adaptDataOtherVs)
            if ~isempty(adaptDataOtherVs{i}) %if there is params file, compute the cosine
                adaptData = addParamsToAdaptData(adaptDataOtherVs{i},newData{i+1},newLabels{i+1},newDescp{i+1},newDataCol{i+1});
                subIdx = contains(groupData.(dataField{i}).ID, idWithoutVisit);
                groupData.(dataField{i}).adaptData{subIdx} = adaptData;
            end
        end
    end
    
    %% local function
    function [newData, newLabels, newDescp, newDataCol] = appendNewDataAllM (newData, newLabels,...
            newDescp, newDataCol,newLabelPrefix,adaptData,ssdata)
        curdata = [];
        for mi = 1:numel(newLabelPrefix)
            %get data in order
            dataColIdx=cellfun(@(x) ~isempty(x),regexp(adaptData.data.labels,['^' newLabelPrefix{mi} '[ ]?\d+$']));
            curdata = [curdata,adaptData.data.Data(:,dataColIdx)]; %strides x (12 x muscles)
        end
        newData(:,newDataCol) = cosine(curdata',ssdata); %(12*muscles = 240)xstrides vs 240x1
        newLabels{newDataCol} = 'BothLegEMG_cosPostSS_PercentUnit';
        newDescp{newDataCol} = ['cosine(PostSS, curData) for each stride, a scalar measure' ...
            'of the angle between the shape of the current stride data in all muscles from both legs' ...
            ' vs the steady states of all muscles in both legs in post (most practiced state). '...
            'Cosine is calculated on data that has been normalized to percent unit.'];
        newDataCol = newDataCol +1;
    end

    function [newData, newLabels, newDescp, newDataCol] = appendNewDataPerM(newData, newLabels,...
            newDescp, newDataCol,newLabelPrefix,m,adaptData,ssdata,muscleLabels)
        %Finding the columns of the data
        dataColIdx=(cellfun(@(x) ~isempty(x),regexp(adaptData.data.labels,['^' newLabelPrefix{m} '[ ]?\d+$'])));
        curdata = adaptData.data.Data(:,dataColIdx);
        newData(:,newDataCol) = cosine(curdata',ssdata); %12xstrides vs 12x1
        newLabels{newDataCol} = [newLabelPrefix{m} '_cosPostSS_PercentUnit'];
        newDescp{newDataCol} = ['cosine(PostSS, curData) for each stride, a scalar measure' ...
            'of the angle between the shape of the current stride data in a muscle ' muscleLabels{m} ...
            ' vs the steady states of this muscle in post (most practiced state). '...
            'Cosine is calculated on data that has been normalized to percent unit.'];
        newDataCol = newDataCol +1;
    end

    function adaptData = addParamsToAdaptData(adaptData,newData,newLabels,newDescp,newDataCol)
        % now remove the extra empty space and append the parameters
        newData(:,newDataCol:end) = [];
        newLabels(:,newDataCol:end) = [];
        newDescp(:,newDataCol:end) = [];
        
        %popuate new data
        adaptData.data=adaptData.data.appendData(newData,newLabels,newDescp);
    end
end