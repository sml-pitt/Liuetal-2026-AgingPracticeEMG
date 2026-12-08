%Create the databl table for regression following the same format as the
%previous data extraction routine without bad muscle removal.
for rmMethods = {emgAnalysis.rmOutlierMtd.threeMAD,emgAnalysis.rmOutlierMtd.threeSD}
    badMsRemoveMethod = rmMethods{1};
    % Load data with bad muscle removed and norm recomputed
    [OAIds, YAIds,studies,grpLabels,visitNameFormatted,groupResDirByVist, ...
        resDir,dataPath, dataOA, dataYA] = emgAnalysis.loadGroupData(normMtd, useAutoBadMsRmdData, badMsRemoveMethod);
    commonMuscles = emgAnalysis.emgConsts.commonMuscles;
    %make all the fast go together, then slow, and make them categorical
    commonMuscles = categorical([commonMuscles(startsWith(commonMuscles,'f')),commonMuscles(startsWith(commonMuscles,'s'))]);
    visLabels = {'Pre','Post'}; %focus on pre post only and in the order pre then post
    
    % Extract data into table format from the groupAdaptationData structs
    newLabelPrefix=cellstr(commonMuscles);
    %all fast labels have alignment messed up will swap them for
    %consistency in 1-12 interval to always represent HS to TO of the
    %current leg.
    fastIdx = startsWith(newLabelPrefix,'f');
    %normalized data in format NormsTA_s 1
    newLabelPrefix = strcat('Norm',newLabelPrefix,'_s');
    
    [ep, lateAdaEp, earlyAdaEp, refEp, OGBaseEp,~, ~] = ...
        emgAnalysis.emgRegressionHelper.getEpochs(emgAnalysis.emgConsts.studyIDYA, emgAnalysis.emgConsts.visitNumYA);
    reactEp = ep{1}(strcmp(ep{1}.Properties.ObsNames,'Adaptation_{2-5}'),:);
    contextEp = lateAdaEp{3}; %for last day (post)
    yEp = ep{1}(strcmp(ep{1}.Properties.ObsNames,'EarlyChangeAdapt_{6-30}'),:);
    relevantEps = {[yEp; reactEp],[yEp;contextEp]};
    
    %TODO: this can be improved for efficiency since the labels are often
    %times repeat.
    dataTblAll = [];
    intervalNum = [];
    muscleNameOnly = [];
    VisitIdx = [];
    muscleLabels = [];
    xs = [];
    SubID = [];
    group = [];
    SubIdx = [];
    for gp = 1: numel(grpLabels)
        for v = 1:numel(visLabels) %pre vs post
            %labels is 12x20 (intervals x 20 muscles), dataE is 240x1x20 (240 labels x
            %1 epoch x 20 people), allData is a cell of epochs, each cell contains
            %40x240x20 (40 strides, 240 labels, and 20 people)  the dataE is summarized
            %over strides (using method defined in ep, often is nanmean)
            [data,labels,alldata]=eval(['data' emgAnalysis.emgConsts.groupNameFormatted{gp} '.' , ...
                visLabels{v} '.getPrefixedEpochData(newLabelPrefix,relevantEps{v},true);']); %Padding with NaNs
            Np=size(labels,1);
            %now change dataE to 12x20x1x20 = intervals x muscles x epoch x subjects
            data=reshape(data,Np,length(newLabelPrefix),size(data,2),size(data,3));
            %flip around interval to align all at HS of that side, by default
            %everything is lined up to slow HS so the fast side trace will look
            %odd.
            data(:,fastIdx,:,:)=fftshift(data(:,fastIdx,:,:),1); 
            
            if gp == 1 && v == 1 %YAV01
            %insert a fake row of nan in data{1,1} for AUC05V01 for easier manipulation
            %later
                data = cat(4, data(:,:, :, 1:4), nan(size(data,1:3)), data(:, :, :, 5:end));
            end    
            %flatten the data
            %muscles x subjecst repeat of intervals
            intervalNum = [intervalNum;repmat([1:12]',size(data,2)*size(data,4),1)];
            muscleNameOnlyCur = reshape(repmat(cellstr(commonMuscles),12,1),[],1); %each muscle x 12 then repeat per muscle
            muscleNameOnly = [muscleNameOnly;repmat(muscleNameOnlyCur,size(data,4),1)]; %repeat per person
            if v == 1
                VisitIdx = [VisitIdx; ones(size(data,1)*size(data,2)*size(data,4),1)];
            else %when v == 2, the actual v idx is pot which is 3
                VisitIdx = [VisitIdx; 3*ones(size(data,1)*size(data,2)*size(data,4),1)];
            end
            muscleLabels = [muscleLabels; repmat(reshape(labels,[],1),size(data,4),1)];
            dataTblAll = [dataTblAll;[reshape(data(:,:,1,:),[],1)]];
            group = [group; repmat(grpLabels(gp),size(data,1)*size(data,2)*size(data,4),1)];
            SubID = [SubID; reshape(repmat(eval([grpLabels{gp} 'Ids']),size(data,1)*size(data,2),1),[],1)];
            SubIdx = [SubIdx; reshape(repmat(1:size(data,4),size(data,1)*size(data,2),1),[],1)];
            if v == 1
                react_x = reshape(data(:,:,2,:),[],1);
            else
                context_x = reshape(data(:,:,2,:),[],1);
                xs = [xs;[react_x, context_x];[;react_x,context_x]];
            end
        end
    end
    
    % Reoragnize into a data table with string variables set to categorical
    dataTblAll = array2table([dataTblAll,xs],'VariableNames',{y_var_name,re_var_name,co_var_name});
    dataTblAll.group = categorical(group);
    dataTblAll.SubID = categorical(SubID);
    dataTblAll.SubIdx = SubIdx;
    dataTblAll.VisitIdx = VisitIdx;
    dataTblAll.visitFormatted = categorical(visitNameFormatted(dataTblAll.VisitIdx)');
    dataTblAll.muscleLabels = categorical(muscleLabels);
    dataTblAll.muscleNameOnly = categorical(muscleNameOnly);
    dataTblAll.intervalNum = intervalNum;
    dataTblAll = movevars(dataTblAll,{y_var_name,re_var_name,co_var_name},'After','intervalNum');
    
    writetable(dataTblAll,[resDir 'dataTbl_badMsRmvd_' char(badMsRemoveMethod) '.csv'])
    %save the variable so that it preserves all the categorical features
    %too
    save([resDir 'dataTbl_badMsRmvd_' char(badMsRemoveMethod)],'dataTblAll')
end