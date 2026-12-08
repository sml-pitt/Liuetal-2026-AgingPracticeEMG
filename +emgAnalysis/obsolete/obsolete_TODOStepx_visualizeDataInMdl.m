%% Step1.1 set script parameters, SHOULD CHANGE/CHECK THIS EVERY TIME.
% clear all; 
close all; clc;
studyID = 'AUC';
saveResAndFigure = true;
getIndSubjects = false; %getIndSubjects and getGroup can both be true, in that case will first plot individuals and the last figure will be the group plot
getGroup = true;

groupSummMethod = 'nanmedian';

%get ID for corresponding study.
[OAIds, YAIds] = utils.setupSubIDs();
if strcmpi(studyID,'AUF')
    subjectIDNoVisit = OAIds; %try with 2 people
    visitNum = {'V02','V03','V04'};
else
    subjectIDNoVisit = YAIds;
    visitNum = {'V01','V02','V03'};
end

%% Step 1.2. Set up data loading and saving path and muscle orders (fixed parameters or params that will be set up automatically)
n_subjects = size(subjectIDNoVisit,2);
dataPath = cell(length(visitNum),n_subjects);
resDir = cell(length(visitNum),n_subjects);
groupResDirByVist = cell(length(visitNum),1);
subjectID = cell(length(visitNum),n_subjects);
for vIdx = 1:numel(visitNum)
    [allParamsPath, ~,~, ~] = setupDataPath(subjectIDNoVisit{1}, visitNum{vIdx}, '', 'EMG');
    allParamsPath = split(allParamsPath,studyID);
    allParamsPath = [allParamsPath{1} 'ParamsForGroupPlot' filesep visitNum{vIdx} filesep];
    for i = 1:n_subjects %create all paths regardless of plot indiv to allow create the group object
        if (strcmp(subjectIDNoVisit{i},'AUC05') && vIdx == 1) || (ismember(subjectIDNoVisit{i},{'AUC16','AUC14'}) && vIdx == 2)
            continue; %skip these subject
        end
        [~, ~,resDir{vIdx,i}, subjectID{vIdx,i}] = setupDataPath(subjectIDNoVisit{i}, visitNum{vIdx}, '', 'EMG');
        dataPath{vIdx,i} = [allParamsPath subjectID{vIdx,i} 'params.mat'];
    end
    
    groupResDir = split(resDir{vIdx,i},studyID);
    groupResDirByVist{vIdx} = [groupResDir{1} studyID 'GroupResults' filesep 'Group' num2str(n_subjects) 'Sub' filesep 'EMG' filesep 'EMG' visitNum{vIdx} filesep];
    groupID{vIdx}=[studyID visitNum{vIdx} 'Group_' num2str(n_subjects) 'Sub'];
    if getGroup
        resDir{vIdx,i+1} = groupResDirByVist{vIdx};
    end
end

% dataPath'
% resDir'
clear i groupResDir

%% Step2. load and prep data
% set up muscle orders
if strcmpi(studyID ,'AUF')
    muscleOrder={'TA', 'PER', 'SOL', 'LG', 'MG', 'BF', 'SEMB', 'SEMT', 'VM', 'VL', 'RF', 'TFL', 'GLU', 'HIP'};
else %fewer muscles for AUC
    muscleOrder={'TA', 'PER', 'SOL', 'LG', 'MG', 'BF', 'SEMT', 'VM', 'VL', 'GLU'};
end

for vIdx = 1:numel(visitNum)
    fprintf('\nLoading data to create the group object for %s\n',visitNum{vIdx})
    tic
    groupData=adaptationData.createGroupAdaptData(dataPath(vIdx,~cellfun(@isempty,dataPath(vIdx,:))));
    toc
    groupData = groupData.removeBadStrides;
    
    %rename parameter names, always had to do this, don't rememebr why
    ss =groupData.adaptData{1}.data.getLabelsThatMatch('^Norm');
    s2 = regexprep(ss,'^Norm','dsjrs');
    groupData=groupData.renameParams(ss,s2);
    
    newLabelPrefix=([strcat('f',muscleOrder) strcat('s',muscleOrder)]); %To display fast and slow
    newLabelPrefix = strcat(newLabelPrefix,'_s');
    groupData = groupData.normalizeToBaselineEpoch(newLabelPrefix,refEp);
    ll=groupData.adaptData{1}.data.getLabelsThatMatch('^Norm');
    l2=regexprep(regexprep(ll,'^Norm',''),'_s','s');
    groupData=groupData.renameParams(ll,l2);
    newLabelPrefix = regexprep(newLabelPrefix,'_s','s');
    
    groupDataAll{vIdx} = groupData;
    toc
    clear l1 l2 s2 ss i groupData %clear temp variables
end

%% get epochs
[ep, lateAdaEp, earlyAdaEp,refEp,OGBaseEp,OGPostEarlyEp, TMPostEarlyEp] = emgAnalysis.emgRegressionHelper.getEpochs(studyID, visitNum);

%% Step3. visualize the data that we care about
regressors = {'Adapt','NonAdapt'}; ys = {'EarlyAda'};
useSession1Reg =  true;

%hard code how to get eps per regressors that we will use
varEps = {ep{vIdx}(strcmp(ep{vIdx}.Properties.ObsNames,'NegShort_{ea}'),:),ep{vIdx}(strcmp(ep{vIdx}.Properties.ObsNames,'TMPrePosS_{la}'),:),...
    earlyAdaEp{1},earlyAdaEp{2},earlyAdaEp{3}};
varRefEps = {ep{vIdx}(strcmp(ep{vIdx}.Properties.ObsNames,'TMPreNegS_{la}'),:),ep{vIdx}(strcmp(ep{vIdx}.Properties.ObsNames,'PosShort_{ea}'),:),...
    refEp, refEp, refEp};
informativeName = {'Adapt (NegShort-TMTiedPre)','NonAdapt (TMTiedPre-PosShort)','EarlyAda-TMBase Pre','EarlyAda-TMBase Prac','EarlyAda-TMBase Post'};
mdlDataName = {'Adapt','NonAdapt','EarlyAdaPre','EarlyAdaPrac','EarlyAdaPost'}; %TODO: should be a dictionary using the regressor name key to retreive informative name, regep, regrefep
%row1 - row2 = regressors for that column
visitCommonName = {'Pre','Prac','Post'};

%%
for flip = [1,2]
    if flip == 1
        saveSuffix = '_ByLeg';
    elseif flip == 2
        saveSuffix = '_Asym';
    end
    fh=figure('Units','Normalized','OuterPosition',[0 0 1 1]);
    if useSession1Reg
        ph=tight_subplot(1,numel(ys)*numel(visitNum) + numel(regressors),[.03 .005],.04,.04);
    else
        ph=tight_subplot(1,numel(ys)*numel(visitNum) + numel(regressors) * numel(visitNum),[.03 .005],.04,.04);
    end
    %first plot the y
    counter = 1;
    for vIdx = 1:numel(visitNum) 
        for y = 1:numel(ys)
            varIdx = ismember(mdlDataName,[ys{y} visitCommonName{vIdx}]);
            [~,~,~,Data,~] = groupDataAll{vIdx}.plotCheckerboards(newLabelPrefix,varEps{varIdx},...
                fh,ph(1,counter),varRefEps{varIdx},flip, groupSummMethod);
            title(informativeName{varIdx})
            counter = counter + 1;
        end
    end
    %now plot the regressor
    if useSession1Reg
        curVisit = visitNum(1);
    else
        curVisit = visitNum;
    end
    for vIdx = 1:numel(curVisit) 
        for x = 1:numel(regressors)
            varIdx = ismember(mdlDataName,regressors{x}); %regressor name is always without session tag, ep the same just data used differ
            [~,~,~,Data,~] = groupDataAll{vIdx}.plotCheckerboards(newLabelPrefix,varEps{varIdx},...
                fh,ph(1,counter),varRefEps{varIdx},flip, groupSummMethod);
            title(informativeName{varIdx})
            counter = counter + 1;
        end
    end
    sgtitle(saveSuffix);
    set(ph(:,1),'CLim',[-1 1]);
    set(ph(:,2:end),'YTickLabels',{},'CLim',[-1 1]);
    set(ph,'FontSize',8)
    pos=get(ph(1,end),'Position');
    axes(ph(1,end))
    colorbar
    set(ph(1,end),'Position',pos);
    set(gcf,'color','w');

    if saveResAndFigure
        %save to a group level figure
        groupAllSessionResDir = split(resDir{1,1},studyID);
        groupAllSessionResDir = [groupAllSessionResDir{1} studyID 'GroupResults' filesep 'Group' num2str(n_subjects) 'Sub' filesep 'EMG' filesep 'AllSessions' filesep];
        if ~isfolder(groupAllSessionResDir)
            mkdir(groupAllSessionResDir)
        end
        saveas(fh, [groupAllSessionResDir 'CheckerBoard_Pablo_EarlyAda_usedVisit1Reg_' num2str(useSession1Reg) saveSuffix '.png'])
        saveas(fh, [groupAllSessionResDir 'CheckerBoard_Pablo_EarlyAda_usedVisit1Reg_' num2str(useSession1Reg) saveSuffix '.fig'])
    end
end 