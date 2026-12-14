%This file will plot checkerboards and extract data for regression later
% will extract individual and/or group data for all relevant epochs, by leg
%or with asym between legs, will extract both normalized data and raw
%voltage data. Will run some computations of cosine between variables to check similarities
% between variables. Will run vif between regressors for colinearity check.
% 
% 1)load data; 
% 2)plot checkboards for all relevant epochs, save figures, can be turned
% off by setting plotAllEpoch to false
% 3)plot checkboards for regression related epoch (regressors), save
% figures.
% - can plot and extract data for both indidual subjects or group subjects (set by plotGroup flag or when there are more than 1 subjects provided),
% turn off individual subjects plotting by setting to false
% The results are saved under dataPath/Results/EMG/


%% Step1.1 set script parameters, SHOULD CHANGE/CHECK THIS EVERY TIME.
clear all; 
close all; clc;
studyID = 'AUC';
saveResAndFigure = true;
getIndSubjects = true; %getIndSubjects and getGroup can both be true, in that case will first plot individuals and the last figure will be the group plot
getGroup = false;
normalizeMtd = emgAnalysis.emgNormMethod.OGBase; 

groupSummMethod = 'nanmedian';

%get ID for corresponding study.
[OAIds, YAIds] = utils.setupSubIDs();
if strcmpi(studyID,'AUF')
    subjectIDNoVisit = OAIds; %try with 2 people
    visitNum = {'V02','V03','V04'};
    [~,practiceVIdx] = ismember('V03',visitNum); %v02 is the practice visit day, find its index, this will often be 2, but in case we changed the visitnum structure
    vIdxWtAllIds = 1; %older adults have no exclusion, evenV01 had all the IDs.
else
    subjectIDNoVisit = YAIds;
    visitNum = {'V01','V02','V03'};
    [~,practiceVIdx] = ismember('V02',visitNum); %v02 is the practice visit day, find its index, this will often be 2, but in case we changed the visitnum structure
    vIdxWtAllIds = 3; %v03 had all IDS (no data exclusion)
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
        if (strcmp(subjectIDNoVisit{i},'AUC05') && vIdx == 1)
            continue; %skip these subject
        end
        [~, ~,resDir{vIdx,i}, subjectID{vIdx,i}] = setupDataPath(subjectIDNoVisit{i}, visitNum{vIdx}, '', ['EMG' filesep 'NormBy' char(normalizeMtd)]);
        dataPath{vIdx,i} = [allParamsPath subjectID{vIdx,i} 'params.mat'];
    end
    
    groupResDir = split(resDir{vIdx,i},studyID);
    groupResDirByVist{vIdx} = [groupResDir{1} studyID 'GroupResults' filesep 'Group' num2str(n_subjects) 'Sub' filesep 'EMG' filesep 'NormBy' char(normalizeMtd) filesep 'EMG' visitNum{vIdx} filesep];
    groupID{vIdx}=[studyID visitNum{vIdx} 'Group_' num2str(n_subjects) 'Sub'];
    if getGroup
        resDir{vIdx,i+1} = groupResDirByVist{vIdx};
    end
end

% dataPath'
% resDir'
clear i groupResDir

% set up muscle orders
if strcmpi(studyID ,'AUF')
    muscleOrder={'TA', 'PER', 'SOL', 'LG', 'MG', 'BF', 'SEMB', 'SEMT', 'VM', 'VL', 'RF', 'TFL', 'GLU', 'HIP'};
else %fewer muscles for AUC
    muscleOrder={'TA', 'PER', 'SOL', 'LG', 'MG', 'BF', 'SEMT', 'VM', 'VL', 'GLU'};
end

%% Step1.3. Set up a Log
if saveResAndFigure
    groupAllSessionResDir = split(resDir{1,1},studyID);
    groupAllSessionResDir = [groupAllSessionResDir{1} studyID 'GroupResults' filesep 'Group' num2str(n_subjects) 'Sub' filesep 'EMG' filesep 'NormBy' char(normalizeMtd)  filesep 'AllSessions' filesep];
    if ~isfolder(groupAllSessionResDir)
        mkdir(groupAllSessionResDir)
    end

    dateStamp = char(datetime);
    dateStamp = regexprep(dateStamp, {' ',':'},{'-','-'});
    diaryFileName = [groupAllSessionResDir filesep 'log-getEMGData' studyID '_NumSub_' num2str(n_subjects) '_Group' num2str(getGroup) '_Ind' num2str(getIndSubjects) dateStamp '.log'];
    diary(diaryFileName)
end

%% Step1.4. Set up epochs
[ep, lateAdaEp, earlyAdaEp,refEp,OGBaseEp,OGPostEarlyEp, TMPostEarlyEp] = emgAnalysis.emgRegressionHelper.getEpochs(studyID, visitNum);

%% Step2. load and prep data
for vIdx = 1:numel(visitNum)
    fprintf('\nLoading data to create the group object for %s\n',visitNum{vIdx})
    tic
    groupData=adaptationData.createGroupAdaptData(dataPath(vIdx,~cellfun(@isempty,dataPath(vIdx,:))));
    toc
    groupData = groupData.removeBadStrides;
    
    %rename parameter names, in case there is already old parameters that
    %have normalized data, named as Normxx, get them and rename to a
    %nonsense string so that new clean normalized parameters can be created
    %without confusion. This use case is rare because in the current flow
    %we never save the normalized groupAdaptationData
    ss =groupData.adaptData{1}.data.getLabelsThatMatch('^Norm');
    s2 = regexprep(ss,'^Norm','dsjrs'); %this renames Norm xx to dsjrs a
    % nonsense string, to avoid using old Normxx parameters
    groupData=groupData.renameParams(ss,s2);
    
    newLabelPrefix=([strcat('f',muscleOrder) strcat('s',muscleOrder)]); %To display fast and slow
    newLabelPrefix = strcat(newLabelPrefix,'_s');
    fprintf('\nNormalizing the data using %s\n', char(normalizeMtd));
    if normalizeMtd == emgAnalysis.emgNormMethod.OGBase
        %this function call will create new parameters as NormsTA_s 1 etc. for all
        %muscles with the linearly stretched data.
        groupData = groupData.normalizeToBaselineEpoch(newLabelPrefix,OGBaseEp);
    elseif normalizeMtd == emgAnalysis.emgNormMethod.TMBase
        groupData = groupData.normalizeToBaselineEpoch(newLabelPrefix,refEp);
    end 

    %rename the new parameters from NormsTA_s 1 into sTAs 1 etc. for 12
    %intervals and all muscles
    ll=groupData.adaptData{1}.data.getLabelsThatMatch('^Norm');
    l2=regexprep(regexprep(ll,'^Norm',''),'_s','s');
    groupData=groupData.renameParams(ll,l2);
    %at this point, the raw data is in format sTA_s 1, the normalized data
    %is in sTAs 1
    rawDataLabelPrefix = newLabelPrefix; %save the old prefix to extract the voltage data
    newLabelPrefix = regexprep(newLabelPrefix,'_s','s');
    
    groupDataAll{vIdx} = groupData;
    toc
    clear l1 l2 s2 ss i groupData %clear temp variables
end

%% Step2.2 Prepare data for regressor checkerboards
% prepare subjects to plot, make a list combining ind and group
% subjects. This simplifies code later to plot group or individual or both by simply looping through the new list subjectsToPlot.
subjectsToPlot = {};
subjectsToPlotID = {};
if getIndSubjects
    for vIdx = 1:numel(visitNum)
        curData = groupDataAll{vIdx}.adaptData;
        if  vIdx == 1
            subjectsToPlot(vIdx,~ismember(subjectIDNoVisit,'AUC05')) = curData; %put the data into corresponding location such that index1 or column1 is always the same subject
        else
            subjectsToPlot(vIdx,:) = curData;
        end
    end
    subjectsToPlotID = subjectID;
%     [subjectsToPlotResDirs{1:n_subjects}] = deal(resDir); %repeat resdir n_subjects times for saving
else
    %get rid of the first resdir for each participant and keep the group only, those are setup
    %regardless of plotindiv is true or false. TODO: proabbly should fix to
    %be consistent
    resDir(:,1:length(subjectIDNoVisit)) = [];
end
clear curData

if getGroup
    subjectsToPlot(:,end+1) = groupDataAll';
    subjectsToPlotID(:,end+1) = groupID'; %last column = group ID
end
%resDir for group is onlyadded if we have getGroup
%TODO this section and the section to set up resdir should be merged to
%make the logic a bit easier and less mistake prone

%print it for logging.
fprintf('\nGetting data for subjects:');
subjectsToPlotID
fprintf('\nfor sessions:')
visitNum

%% Step3. Check if the regressors changed a lot over sessions, do this at group level only to get a sense of the similarities (if individual too mmany comparisons and too many choices to make)
if getGroup
    %Similarities and corrcoef of TMBase, OGBase, and main regressors over sessions: adapt, nonadapt, envTrans, reactive, contextual
    fh=figure('Units','Normalized','OuterPosition',[0 0 1 1]);
    ph=tight_subplot(numel(visitNum),7,[.03 .005],.04,.04);
    Data = cell(numel(visitNum),7); %,12, length(muscleOrder)*2,1,n_subjects); %visit x 5 (epochs of interests) x 12 (intervals) x (muscles x2 = 2 legs, 28 or 20) x 1 x subjects
    flip = 1; %by leg no asym
    for vIdx = 1:numel(visitNum) 
        [~,~,~,Data{vIdx,1},~] = groupDataAll{vIdx}.plotCheckerboards(newLabelPrefix,ep{vIdx}(strcmp(ep{vIdx}.Properties.ObsNames,'NegShort_{ea}'),:),...
            fh,ph(vIdx,1),ep{vIdx}(strcmp(ep{vIdx}.Properties.ObsNames,'TMPreNegS_{la}'),:),flip, groupSummMethod);
            title('Adapt (NegShort-TMTiedPre)')
        [~,~,~,Data{vIdx,2},~] = groupDataAll{vIdx}.plotCheckerboards(newLabelPrefix,ep{vIdx}(strcmp(ep{vIdx}.Properties.ObsNames,'TMPrePosS_{la}'),:),...
            fh,ph(vIdx,2),ep{vIdx}(strcmp(ep{vIdx}.Properties.ObsNames,'PosShort_{ea}'),:),flip, groupSummMethod);
        title('NonAdapt (TMTiedPre-PosShort)')
        %envSwitch = OG - TMBase
        [~,~,~,Data{vIdx,3},~] = groupDataAll{vIdx}.plotCheckerboards(newLabelPrefix,OGBaseEp,fh,ph(vIdx,3),refEp,flip, groupSummMethod); % env-transition: OG-TRbase                
        title('MultiEnvTrans: OGbase - TMbase')
        [~,~,~,Data{vIdx,4},~] = groupDataAll{vIdx}.plotCheckerboards(newLabelPrefix,ep{vIdx}(strcmp(ep{vIdx}.Properties.ObsNames,'PosShort_{la}'),:),...
            fh,ph(vIdx,4),refEp,flip, groupSummMethod);              
        title('Reactive:PosShort_{la}-TMBase')
        [~,~,~,Data{vIdx,5},~] = groupDataAll{vIdx}.plotCheckerboards(newLabelPrefix,lateAdaEp{vIdx},...
            fh,ph(vIdx,5),refEp,flip, groupSummMethod);                
        title('Contextual: AdaptSS-TMBase')
    
        %TMBase
        [~,~,~,Data{vIdx,6},~] = groupDataAll{vIdx}.plotCheckerboards(newLabelPrefix,refEp,...
            fh,ph(vIdx,6),[],flip, groupSummMethod);                
        title('TMBase')
    
        %OGBase
        [~,~,~,Data{vIdx,7},~] = groupDataAll{vIdx}.plotCheckerboards(newLabelPrefix,OGBaseEp,...
            fh,ph(vIdx,7),[],flip, groupSummMethod);                
        title('OGBase')
    end
    set(ph(1),'CLim',[-1 1]);
    set(ph(2:end),'YTickLabels',{},'CLim',[-1 1]);
    set(ph,'FontSize',8)
    pos=get(ph(1,end),'Position');
    axes(ph(1,end))
    colorbar
    set(ph(1,end),'Position',pos);
    set(gcf,'color','w');
    
    if saveResAndFigure
        %save to a group level figure
        saveas(fh, [groupAllSessionResDir 'Base_Regressor_Oversession_CheckerBoard.png'])
        saveas(fh, [groupAllSessionResDir 'Base_Regressor_Oversession_CheckerBoard']) 
    end
    
    % reshape the data
    for j = 1:numel(Data)
        % if individal, each cell in the data is of size: 12x28x1 (epoch)x12 (subject)
        % so first mean or median over the 4th dimension first
        eval(['fun=@(x) ' groupSummMethod '(x,4);']);
        d=fun(Data{j}); %d should be 12x28
        Data{j} = reshape(d, [],1); %now will be make it a column vector
    end
    
    % Now do corrcoeff or cosine over sessions
    dataNames = {'Adapt','NonAdapt','EnvTrans','Reactive','Contextual','TMBase','OGBase'};
    fh=figure('Units','Normalized','OuterPosition',[0 0 1 1]);
    for j = 1:size(Data,2) %for each column, compare each row
        fprintf('var %d \n', j)
        curData = reshape(cell2mat(Data(:,j)),[],3); %TOD: this only works since practice session has no data
        cosAcrossSession = utils.obsolete_cosine_nan(curData)
        correAcrossSession = utils.obsolete_cosine_nan(curData)
        vifVal = vif(curData)
        %visualize the magnitude change, the data should follow the y=x line
        %closely
        subplot(3,size(Data,2),j) %row1, col j
        plot(curData(:,1),curData(:,2),'.','MarkerSize',10,'DisplayName','data'); hold on; plot(curData(:,1),curData(:,1),'k-','DisplayName','y=x');
        xlabel('Visit1'); ylabel('Visit2');
        title(dataNames{j}); legend();
        subplot(3,size(Data,2),j + size(Data,2)) %row2, col j
        plot(curData(:,3),curData(:,2),'.','MarkerSize',10); hold on; plot(curData(:,3),curData(:,3),'k-');
        xlabel('Visit3'); ylabel('Visit2');
        subplot(3,size(Data,2),j + size(Data,2)*2) %row3, col j
        plot(curData(:,1),curData(:,3),'.','MarkerSize',10); hold on; plot(curData(:,1),curData(:,1),'k-');
        xlabel('Visit1'); ylabel('Visit3');
    
        %measure the difference in size
        diffnorm = utils.obsolete_vecnorm_nan([diff(curData,1,2), curData(:,3)-curData(:,1)]) %2-1, 3-2, 3-1
        %norm difference relative to each norm
        diffnormPerc = diffnorm./utils.obsolete_vecnorm_nan(curData)
    end
    
    if saveResAndFigure
        %save to a group level figure    
        saveas(fh, [groupAllSessionResDir 'Base_Regressor_Oversession_Comp.png'])
        saveas(fh, [groupAllSessionResDir 'Base_Regressor_Oversession_Comp']) 
    end
end
%Results: baseline is highly correlated, high cosine and high VIF (>29), cosine >
%0.99. Norm of x1-x2 is 14% - 16% of the norm of x1 or x2. The norm itself is ~1.
% Baseline Bheavior is stable over days and the placement is similar enoough.  
%the regressors are similar too but not as similar as the baseline
% --> VIF slighlty higher than 5, but x1-x2 norm is 40%-70% of the norm of
% x1 or x2 (thought this might be driven by smaller norm of x1 or x2, bc
% the magnitude itself for adapt/nonadapt >5 but for envTrans, react/context is close to 1. 
%Adapt/nonadapt/reactive were furthest away from the 
% --> regressor likely changed oversessions and if using different regressors per session
% could miss some between day changes. 
%---> decide to try using day1 as regressor for all sessions' data
%In young adults, the reliability over days is actually lower. The TMBase
%VIF remains high, but OGBase VIF for visit2 is much lower < 5, diff norm
%percent for visit1 and 2 are>48%
%---> more reasons to use the same regressors; however we have to admit the
%muscle placement is less reliable for young adults.

%% Step4. remove bad muscles before regression analysis
%TODO: this section likely can be removed, bad muscle handling is moved to
% %next step of analysis. 
% %perform no removal, and let the model figure it out in the next step.
% badSubjID = {}; %badSubj and muscle are index matched, if want to remove group, put group ID here
% badMuscles = {}; %labels in group ID will be removed for all regression and AE computations; 
% 
% %if one condition exists in one subject only will get nan for the other
% %subject, and median will use the subject that has data, which is the
% %desirable behavior
% % % should keep this even if using median of the group (results vary
% % % slightly w/o this line)
% % badSubjID = {'AUF03V02', 'AUF03V04', 'AUF03V03','AUF04V03','AUF04V02'}; %badSubj and muscle are index matched, if want to remove group, put group ID here
% % badMuscles = {{'fMGs','sHIPs'},{'fMGs','sHIPs'},{'fMGs','sHIPs'},{'fBFs','fHIPs'},{'fRFs'}}; %labels in group ID will be removed for all regression and AE computations; 
% % %potentially also fHIP for AUF04V03
% % % badSubjID = {}; %no removal since it's group analysis
% % % badSubjID = {'AUF03V02', 'AUF03V04', 'AUF03V03',groupID}; %example to remove labels for the whole group
% % % badMuscles = {{'fMGs','sHIPs'},{'fMGs','sHIPs'},{'fMGs','sHIPs'},{}}; 
% % % badSubjID = {'2SubV02'}; %badSubj and muscle are index matched, if want to remove group, put group ID here
% % % badMuscles = {{'fMGs'}}; %labels in group ID will be removed for all regression and AE computations; 
% 
% % other labels will only set the data for that subject as nan which will not be included in median computation later

%% Step5. Main analysis. First find scalar after effects (norm EMG), EMGaftereffects cosine with EMGBase, then run the regression model
% Diff code for training/intervention session vs pre/post.
allData = []; %1st col = subId idx, 2nd = visitIdx, 3rd-nth col variables inthe following variable name order.
allData_asym = []; %1st col = subId idx, 2nd = visitIdx, 3rd-nth col variables inthe following variable name order.
allDataLabels = {}; %muscle labels pe row of data (fTA1-12, ... end with sGLU1-12 for each person)
allData_asym_labels = {};
allvif = {}; %visits x 4 where each column contains a 3D matrix inside each cell, 1st = 3D matrix = flip x subject x adapt or nonadapt, 2nd matrix = 3D flip x  subjects x adaptswapleg or nonadapt, 3rd = flip x subjects x adapt or nonadapt or envtrans, 4th = flip x subjects x reactive or contextual
%TODO: here i'm regetting regressors per session and computing VIF for regressor
%per session in case i want to use it later, but most likely I will use the
%regressor from session1 only, and the cosine vs regressor will be
%recomputed against session 1 only later.
allPracticeData = []; %1st col = subIdx, 2rd= transition num for TM, 3rd = transition # fo early ada, 4th - nth = data (earlyada, early tmpost), only need early for 2-5, tmpost1-4, adalate 1-4 bc the very first early and very last late have already been found in the common code.
allPracticeData_asym = []; %for flip =2
%TODO: for now ignore the adalate and tmpost late data.
vifthreshold = 5; %higher than 5 onsidered high colinearity

for vIdx = 1:numel(visitNum)
    %% Compute aftereffects (norm EMG) and EMGaftereffects cosine with EMGBase
    AEScalar = nan(2,length(subjectsToPlot(vIdx,:)),2); %dim1 = total vs asym x dim2 = subjects x dim3 = (OG then TM)
    cosAEWtBaseline = nan(2, length(subjectsToPlot(vIdx,:)),2); %dim1 = total vs asym, dim2 = subjets, dim3 = AE1 (OG), AE2 (TM), cos similarity of the aftereffects and the corresponding baseline 
    % (the more similar/closer to 1, indicate less aftereffects or better switching to baseline)
    % allModel = cell(length(subjectsToPlot(vIdx,:)),2); %subjects x 2 (byleg modesl, then asym models)
    allAsymCos = cell(length(subjectsToPlot(vIdx,:)),2); %subjects x 2 (cosine matrix of EMG asymmetry similarities between adapt,nonadapt,env vs earlyada,TMPost,OGPost; then cosine matrix of similarities of context/reactive vs ealryAda,TMPost,OGPost)

    AEScalar_TMpractice = nan(2, length(subjectsToPlot(vIdx,:)),4); %flip (by leg vs asym) x subjects x 4TMPost during practice bout, the last tMPost will be in AEScalar
    cosAEWtBaseline_TMpractice = nan(2, length(subjectsToPlot(vIdx,:)),4); %flip (by leg vs asym) x subjects x 4TMPost during practice bout, the last tMPost will be in cosAEWtBaseline
    asymCosRegressor_TMpractice = cell(length(subjectsToPlot(vIdx,:)),4); %subjects x 4 (cosine matrix of EMG asymmetry similarities between adapt,nonadapt,env vs earlyada per bout 2-5; adapt/nonadapt/env vs tmpost per bout 1-4; 
    % then cosine matrix of similarities of context/reactive vs ealryAda bout 2-5, context/reactive vs tmpost bout1-4)
    %%
    for i = 1:length(subjectsToPlot(vIdx,:))
        if isempty(subjectsToPlotID{vIdx,i})
            continue %no ID, this person was excluded due to data error, skip, while maintaining the i index.
        end
        fprintf('..............\n\nGetting data for idx: %d/%d, %s %s..............',i,length(subjectsToPlot(vIdx,:)),subjectsToPlotID{vIdx, i}, visitNum{vIdx});
        tic
        for flip = 1%[1,2] %2 legs separate first (flip = 1) and then asymmetry (flip = 2). the flip = 2 may plot average of asymmetry (labeled aMuslce) and the average of asymmetry (labeled bMuscle).
            %plot and find scalar AE for each transition
            if flip == 1
                saveSuffix = 'byLeg';
            elseif flip == 2
                saveSuffix = 'asym';
            end
            fh=figure('Units','Normalized','OuterPosition',[0 0 1 1]);
            ph=tight_subplot(1,3,[.03 .005],.04,.04);
            Data = cell(1,3); %for OGPost in order: AE for trans 1 and for trans 2
            [~,~,~,Data{1},~] = subjectsToPlot{vIdx,i}.plotCheckerboards(newLabelPrefix,OGBaseEp,fh,ph(1,1),[],flip, groupSummMethod);
            [~,~,~,Data{2},~] = subjectsToPlot{vIdx,i}.plotCheckerboards(newLabelPrefix,OGPostEarlyEp,fh,ph(1,2),[],flip, groupSummMethod);
            [~,~,~,Data{3},~] = subjectsToPlot{vIdx,i}.plotCheckerboards(newLabelPrefix,OGPostEarlyEp,fh,ph(1,3),OGBaseEp,flip, groupSummMethod);
            title('AE1(OGPost - OGBase)')
            
            fh2=figure('Units','Normalized','OuterPosition',[0 0 1 1]);
            ph2=tight_subplot(1,3,[.03 .005],.04,.04);
            Data2 = cell(1,3); %for TMPost in order: AE for trans 1 and for trans 2
            [~,~,~,Data2{1},~] = subjectsToPlot{vIdx,i}.plotCheckerboards(newLabelPrefix,refEp,fh,ph2(1,1),[],flip, groupSummMethod); 
            [~,~,~,Data2{2},~] = subjectsToPlot{vIdx,i}.plotCheckerboards(newLabelPrefix,TMPostEarlyEp,fh,ph2(1,2),[],flip, groupSummMethod); 
            [~,~,~,Data2{3},~] = subjectsToPlot{vIdx,i}.plotCheckerboards(newLabelPrefix,TMPostEarlyEp,fh,ph2(1,3),refEp,flip, groupSummMethod); 
            title('AE2(TMPost - TMBase)')
            eval(['groupSumFun=@(x) ' groupSummMethod '(x,4);']);
            AEScalar(flip,i,1) = utils.obsolete_vecnorm_nan(reshape(groupSumFun(Data{3}),[],1)); %norm of a matrix doesn't work well. first reshape into a column vector then compute vecnorm
            AEScalar(flip,i,2) = utils.obsolete_vecnorm_nan(reshape(groupSumFun(Data2{3}),[],1));
            plotsToScale = {ph, ph2}; %adjust the yticklabels and color limit to be consistent across sub figures.
            for subPh = plotsToScale
                ph = subPh{1};
                set(ph(:,1),'CLim',[-1 1]);
                set(ph(:,2:end),'YTickLabels',{},'CLim',[-1 1]);
                set(ph,'FontSize',8)
                pos=get(ph(1,end),'Position');
                axes(ph(1,end))
                colorbar
                set(ph(1,end),'Position',pos);
                set(gcf,'color','w');
            end 
            % compute similarity of the vector, this is done on
            % non-baseline removed data, imagine TMPost and TMBase are
            % exactly the same, if we run the cosine on baseline removed
            % data, we will be comparing TMBase with a vector of 0s, which
            % won't give us cos = 1.
            cosAEWtBaseline(flip,i,1) = utils.obsolete_cosine_nan(reshape(groupSumFun(Data{1}),[],1),reshape(groupSumFun(Data{2}),[],1));
            cosAEWtBaseline(flip,i,2) = utils.obsolete_cosine_nan(reshape(groupSumFun(Data2{1}),[],1),reshape(groupSumFun(Data2{2}),[],1));
              
            %TODO: add delta adapt magnitude, save to var
            if saveResAndFigure
                if ~isfolder(resDir{vIdx,i})
                    mkdir(resDir{vIdx,i})
                end
                saveas(fh, [resDir{vIdx,i} subjectsToPlotID{vIdx, i} saveSuffix '_AEOG' '.png'])
                saveas(fh, [resDir{vIdx,i} subjectsToPlotID{vIdx,i} saveSuffix '_AEOG'])
                saveas(fh2, [resDir{vIdx,i} subjectsToPlotID{vIdx,i} saveSuffix '_AETM' '.png'])
                saveas(fh2, [resDir{vIdx,i} subjectsToPlotID{vIdx,i} saveSuffix '_AETM'])
            end
            clear Data Data2

            %% get the data to run regression
            %set up variables that could change the regression
            usefft = 0; %true to use flip L/R to appxoimate adapt compoennt (negativeShort, what pablo had to do), false to use measured negative short (preferred)
            saveSuffix = [saveSuffix '_flipLR' num2str(usefft)];
            fh=figure('Units','Normalized','OuterPosition',[0 0 1 1]);
            ph=tight_subplot(1,29,[.03 .005],.04,.04);
            Data = cell(1,31); %data per epoch, in each cell is 12 (subinterval)x28(muscles)x1(epoch)x21(subjects)
            
            %Generate all possible vars in regression model:
            %dependent var: trans1, trans2, earlyAdapt
            %regressors: adapt, nonadapt, envTrans from TM to OG, env from OG to
            %TM, posShort to OG (nonadapt + env in 1 variable: SS to OG = removing posShort to OG = OGAfterPosShort - PosShortEnd),
            %n(adapt + env in 1 variable: going from adapt to OG = dom
            %leg slow down and walked OG, which is the transition from
            %end of posShort to OG, i.e., post-SS = OGAfterPosShort -
            %posShortEnd or an unmeasured variable going from OG to negative short; truly should be experiencing a perturbation from tied TM to split OG where dom leg slowed own, which can not be measured)
            %bc of this ambiguity, will not use these set of regressors
            %(adapt/non adapt + env), and do decomposed adapt/adapt +
            %env with 2 regressors instead. 
            
            [~,~,~,Data{1},~] = subjectsToPlot{vIdx,i}.plotCheckerboards(newLabelPrefix,OGPostEarlyEp,fh,ph(1,1),lateAdaEp{vIdx},flip, groupSummMethod); %Post1 - Adaptation_{SS}, transition 1
            title('Tran1(OGPostEa-AdaLa)')
            [~,~,~,Data{2},~] = subjectsToPlot{vIdx,i}.plotCheckerboards(newLabelPrefix,TMPostEarlyEp,fh,ph(1,2),ep{vIdx}(strcmp(ep{vIdx}.Properties.ObsNames,'TMPost_{Late} '),:),...
                flip, groupSummMethod); %Post2 early - post 1 late, transition 2
            title('Tran2(TMPostEa-OGPostLa)')
            [~,~,~,Data{3},~] = subjectsToPlot{vIdx,i}.plotCheckerboards(newLabelPrefix,earlyAdaEp{vIdx},fh, ph(1,3),refEp, flip, groupSummMethod);
            title('EarlyAda-TMBase')
            
            [~,~,~,Data{4},~] = subjectsToPlot{vIdx,i}.plotCheckerboards(newLabelPrefix,ep{vIdx}(strcmp(ep{vIdx}.Properties.ObsNames,'NegShort_{ea}'),:),...
                fh,ph(1,4),ep{vIdx}(strcmp(ep{vIdx}.Properties.ObsNames,'TMPreNegS_{la}'),:),flip, groupSummMethod);
                title('Adapt (NegShort-TMTiedPre)')
            [~,~,~,Data{5},~] = subjectsToPlot{vIdx,i}.plotCheckerboards(newLabelPrefix,ep{vIdx}(strcmp(ep{vIdx}.Properties.ObsNames,'TMPrePosS_{la}'),:),...
                fh,ph(1,5),ep{vIdx}(strcmp(ep{vIdx}.Properties.ObsNames,'PosShort_{ea}'),:),flip, groupSummMethod);
            title('NonAdapt (TMTiedPre-PosShort)')
            %adapt if swapping legs.
            Data{6} = fftshift(-Data{5},1); %swap L/R of posShort - TMTiedPre (if adapted, post = moving from tied to fast leg slow down, i.e., posShortSwapLeg - tied)
            
            %envSwitch = OG - TMBase
            [~,~,~,Data{7},~] = subjectsToPlot{vIdx,i}.plotCheckerboards(newLabelPrefix,OGBaseEp,fh,ph(1,6),refEp,flip, groupSummMethod); % env-transition: OG-TRbase                
            title('MultiEnvTrans: OGbase - TMbase')
            Data{8} = -Data{7}; %env = TM-OG
            [~,~,~,Data{9},~] = subjectsToPlot{vIdx,i}.plotCheckerboards(newLabelPrefix,ep{vIdx}(strcmp(ep{vIdx}.Properties.ObsNames,'OGPostPosS_{ea}'),:),...
                fh,ph(1,7),ep{vIdx}(strcmp(ep{vIdx}.Properties.ObsNames,' PosShort_{la} '),:),flip, groupSummMethod); % env-transition: OG-TRbase                
            title('NonAdaptWtEnvTrans: OGPostPosShort_{ea} - PosShort_{la}')
            %collect this just to test how similar or different it is
            %from adding nonadapt + env (OG-TM) to see if a linear
            %approixmation is reasonable.

            %Dulce's model components: Dulce's model doesn't have the concept of
            %transition, every single step is modelled as the linear
            %combination of 2 processes: reactive = last 10 strides of
            %positive short after ramp, contextual = last 40 of the
            %exploration epoch
            [~,~,~,Data{10},~] = subjectsToPlot{vIdx,i}.plotCheckerboards(newLabelPrefix,OGPostEarlyEp,...
                fh,ph(1,8),OGBaseEp,flip, groupSummMethod); %Post1 - Adaptation_{SS}, transition 1
            title('OGPostEa-OGBase)')
            [~,~,~,Data{11},~] = subjectsToPlot{vIdx,i}.plotCheckerboards(newLabelPrefix,TMPostEarlyEp,...
                fh,ph(1,9),refEp,flip, groupSummMethod); %Post2 early - post 1 late, transition 2
            title('TMPostEa-TMBase')
            
            %Also add variables that we may want to use later: TM/OGBase
            %for data stability check, OGPostNegShort - NegShort (adapt
            %with envTrans)
            [~,~,~,Data{12},~] = subjectsToPlot{vIdx,i}.plotCheckerboards(newLabelPrefix,ep{vIdx}(strcmp(ep{vIdx}.Properties.ObsNames,'OGPostNegS_{ea}'),:),...
                fh,ph(1,10),ep{vIdx}(strcmp(ep{vIdx}.Properties.ObsNames,' NegShort_{la} '),:),flip, groupSummMethod); % env-transition: OG-TRbase                
            title('AdaptWtEnvTrans: OGPostNegShort_{ea} - NegShort_{la}')
            [~,~,~,Data{13},~] = subjectsToPlot{vIdx,i}.plotCheckerboards(newLabelPrefix,refEp,...
                fh,ph(1,11),[],flip, groupSummMethod); % env-transition: OG-TRbase                
            title('TMBase')
            [~,~,~,Data{14},~] = subjectsToPlot{vIdx,i}.plotCheckerboards(newLabelPrefix,OGBaseEp,...
                fh,ph(1,12),[],flip, groupSummMethod); % env-transition: OG-TRbase                
            title('OGBase')

            %get the earlyAda key regressors.
            [~,~,~,Data{15},~] = subjectsToPlot{vIdx,i}.plotCheckerboards(newLabelPrefix,ep{vIdx}(strcmp(ep{vIdx}.Properties.ObsNames,'PosShort_{la}'),:),...
                fh,ph(1,13),refEp,flip, groupSummMethod);              
            title('Reactive:PosShort_{la}-TMBase')
            [~,~,~,Data{16},~] = subjectsToPlot{vIdx,i}.plotCheckerboards(newLabelPrefix,lateAdaEp{vIdx},...
                fh,ph(1,14),refEp,flip, groupSummMethod);                
            title('Contextual: AdaptSS-TMBase')
            %get the key epochs without baseline removal
            [~,~,~,Data{17},~] = subjectsToPlot{vIdx,i}.plotCheckerboards(newLabelPrefix,earlyAdaEp{vIdx},...
                fh, ph(1,15),[], flip, groupSummMethod);
            title('EarlyAda')
            [~,~,~,Data{18},~] = subjectsToPlot{vIdx,i}.plotCheckerboards(newLabelPrefix,ep{vIdx}(strcmp(ep{vIdx}.Properties.ObsNames,'PosShort_{la}'),:),...
                fh,ph(1,16),[],flip, groupSummMethod);              
            title('Reactive:PosShort_{la}')
            [~,~,~,Data{19},~] = subjectsToPlot{vIdx,i}.plotCheckerboards(newLabelPrefix,lateAdaEp{vIdx},...
                fh,ph(1,17),[],flip, groupSummMethod);                
            title('Contextual: AdaptSS')
            
            %get the key epochs after removing OGBase to be consistent with
            %the normalization epoch
            [~,~,~,Data{20},~] = subjectsToPlot{vIdx,i}.plotCheckerboards(newLabelPrefix,earlyAdaEp{vIdx},...
                fh, ph(1,18),OGBaseEp, flip, groupSummMethod);
            title('EarlyAda-OGBase')
            [~,~,~,Data{21},~] = subjectsToPlot{vIdx,i}.plotCheckerboards(newLabelPrefix,ep{vIdx}(strcmp(ep{vIdx}.Properties.ObsNames,'PosShort_{la}'),:),...
                fh,ph(1,19),OGBaseEp,flip, groupSummMethod);              
            title('Reactive:PosShort_{la}-OGBase')
            [~,~,~,Data{22},~] = subjectsToPlot{vIdx,i}.plotCheckerboards(newLabelPrefix,lateAdaEp{vIdx},...
                fh,ph(1,20),OGBaseEp,flip, groupSummMethod);                
            title('Contextual: AdaptSS-OGBase')

            %set up consistent colors before plotting voltage data because
            %those are in 1e-6 magnitudes and if using the same color scale
            %they will look all white.
            emgAnalysis.emgRegressionHelper.setupCheckerBoardColor(ph)

            %get the raw Voltage data
            [~,~,~,Data{23},~] = subjectsToPlot{vIdx,i}.plotCheckerboards(rawDataLabelPrefix,earlyAdaEp{vIdx},...
                fh,ph(1,21),refEp,flip, groupSummMethod);              
            title('V:EarlyAda-TMBase')
            [~,~,~,Data{24},~] = subjectsToPlot{vIdx,i}.plotCheckerboards(rawDataLabelPrefix,ep{vIdx}(strcmp(ep{vIdx}.Properties.ObsNames,'PosShort_{la}'),:),...
                fh,ph(1,22),refEp,flip, groupSummMethod);              
            title('V:Reactive:PosShort_{la}-TMBase')
            [~,~,~,Data{25},~] = subjectsToPlot{vIdx,i}.plotCheckerboards(rawDataLabelPrefix,lateAdaEp{vIdx},...
                fh,ph(1,23),refEp,flip, groupSummMethod);                
            title('V:Contextual: AdaptSS-TMBase')
            %get the key epochs without baseline removal
            [~,~,~,Data{26},~] = subjectsToPlot{vIdx,i}.plotCheckerboards(rawDataLabelPrefix,earlyAdaEp{vIdx},...
                fh, ph(1,24),[], flip, groupSummMethod);
            title('V:EarlyAda')
            [~,~,~,Data{27},~] = subjectsToPlot{vIdx,i}.plotCheckerboards(rawDataLabelPrefix,ep{vIdx}(strcmp(ep{vIdx}.Properties.ObsNames,'PosShort_{la}'),:),...
                fh,ph(1,25),[],flip, groupSummMethod);              
            title('V:Reactive:PosShort_{la}')
            [~,~,~,Data{28},~] = subjectsToPlot{vIdx,i}.plotCheckerboards(rawDataLabelPrefix,lateAdaEp{vIdx},...
                fh,ph(1,26),[],flip, groupSummMethod);                
            title('V:Contextual: AdaptSS')
             %get the key epochs after removing OGBase to be consistent with
                %the normalization epoch
            [~,~,~,Data{29},~] = subjectsToPlot{vIdx,i}.plotCheckerboards(rawDataLabelPrefix,earlyAdaEp{vIdx},...
                fh,ph(1,27),OGBaseEp,flip, groupSummMethod);              
            title('V:EarlyAda-OGBase')
            [~,~,~,Data{30},~] = subjectsToPlot{vIdx,i}.plotCheckerboards(rawDataLabelPrefix,ep{vIdx}(strcmp(ep{vIdx}.Properties.ObsNames,'PosShort_{la}'),:),...
                fh,ph(1,28),OGBaseEp,flip, groupSummMethod);              
            title('V:Reactive:PosShort_{la}-OGBase')
            [~,~,~,Data{31},~] = subjectsToPlot{vIdx,i}.plotCheckerboards(rawDataLabelPrefix,lateAdaEp{vIdx},...
                fh,ph(1,29),OGBaseEp,flip, groupSummMethod);                
            title('V:Contextual: AdaptSS-OGBase')
            
            if (saveResAndFigure) %only save the regression figure (regressors vs the y variables checkerboards)   
                if ~(isfolder(resDir{vIdx,i}))
                    mkdir(resDir{vIdx,i})
                end
                saveas(fh, [resDir{vIdx,i} subjectsToPlotID{vIdx,i} 'Checkerboard_' saveSuffix '_' '.png'])
                saveas(fh, [resDir{vIdx,i} subjectsToPlotID{vIdx,i} 'Checkerboard_' saveSuffix '_'])
            end

            %reformat the data, flatten the matrix (muscle x time) to a
            %column
            if ~contains(subjectsToPlotID{vIdx,i},'Group') %individual data
                for j = 1:size(Data,2) 
                    %if individal, each cell in the data is of size:
                    %12x28x1 (epoch)x1 (subject), so simply do [],1 is good
                    %enough
                    Data{j} = reshape(Data{j}, [],1); %make it a column vector
                end
            else %group data, summarize the data (take mean or median)
                for j = 1:size(Data,2)
                    % if individal, each cell in the data is of size: 12x28x1 (epoch)x12 (subject)
                    % so first mean or median over the 4th dimension first
                    d=groupSumFun(Data{j}); %d should be 12x28
                    Data{j} = reshape(d, [],1); %now will be make it a column vector
                end
                saveSuffix = [saveSuffix '_groupSum_' groupSummMethod];
            end; clear d j
            
            Data = cell2mat(Data);

            if flip == 1
                allData = [allData;[repmat(i,size(Data,1),1),repmat(vIdx,size(Data,1),1),Data]]; %1st col = subId idx, 2nd = visits, 3rd-nth col variables inthe following variable name order.
                %create muscle labels so that the saved data is uniquely
                %identifiable
                labels = repmat(newLabelPrefix,12,1); %12 intervals
                for ii = 1:12
                    labels(ii,:) = cellfun(@(x) sprintf('%s%02d',x,ii), labels(ii,:), 'UniformOutput', false);
                end
                labels = reshape(labels,[],1);

                allDataLabels = [allDataLabels;labels];
            elseif flip == 2
                allData_asym = [allData_asym;[repmat(i,size(Data,1),1),repmat(vIdx,size(Data,1),1),Data]]; %1st col = subId idx, 2nd = visits, 3rd-nth col variables inthe following variable name order.

                %create muscle labels so that the saved data is uniquely
                %identifiable, asym only uses half of the label, asym per
                %muscle
                labels= newLabelPrefix(1:length(newLabelPrefix)/2);
                labels = repmat(labels,12,1); %12 intervals
                for ii = 1:12
                    labels(ii,:) = cellfun(@(x) sprintf('a%s%02d',x(2:end),ii), labels(ii,:), 'UniformOutput', false);
                end
                labels = reshape(labels,[],1);
                %TODO: this can be better, this is the same repeated; will
                %only differ if we have a participant who has fewer
                %muscles. for now not supported. If keep not supporting it,
                %should simplify to create labels only once for flip=1
                %another time for flip=2, then do repmat in the end when
                %saving the data.                
                allData_asym_labels = [allData_asym_labels;labels];
            end
            Data = array2table(Data,'VariableNames',{'Trans1OG','Trans2TM','EarlyAdaTMBaseRmd','Adapt','NonAdapt',...
                'AdaptSwapLeg','EnvTranOGminusTM','EnvTranTMminusOG','NonAdaptWtEnvTrans',...
                'OGPostOGBaseRmd','TMPostTMBaseRmd','AdaptWtEnvTrans','TMBase','OGBase',...
                'ReactiveTMBaseRmd','ContextualTMBaseRmd',...
                'EarlyAda','Reactive','Contextual',...
                'EarlyAdaOGBaseRmd','ReactiveOGBaseRmd','ContextualOGBaseRmd',...
                'VEarlyAdaTMBaseRmd','VReactiveTMBaseRmd','VContextualTMBaseRmd','VEarlyAda','VReactive','VContextual',...
                'VEarlyAdaOGBaseRmd','VReactiveOGBaseRmd','VContextualOGBaseRmd',
                }); %V is for voltage data.
            %EnvTranOGminusTM =  OG-TM, i.e., going from TM to OG

            %% Check the independence of the regressors using VIF, higher than 5 or 10 is considered colinear
            %To improve/Improvement: could remove to simply. this was not really used in next level, will check again in
            %next level
            %check Pablo's model: adapt vs non adapt; 
            vifVal = utils.obsolete_checkVIF(Data,{'Adapt','NonAdapt'}); %this is low for per leg; in asym, this is 4.58 potentially colinear
            allvif{vIdx,1}(flip,i) = vifVal{:,1}; %just get one number because they are identical when there is only 2 variables

            %check the nonadapt vs estimated adapt from flipping the leg (should be related?)
            vifVal = utils.obsolete_checkVIF(Data,{'AdaptSwapLeg','NonAdapt'}); %this is low still; remains low for asym
            allvif{vIdx,2}(flip,i) = vifVal{:,1};
            if any(vifVal{:,:}>vifthreshold)
                warning('High colinearity found between AdaptSwapLeg and nonadapt for %s %s.', subjectsToPlotID{vIdx,i},visitNum{vIdx});
                vifVal
            end

            %Pablo's model with env: adapt, non adapt, env
            vifVal = utils.obsolete_checkVIF(Data,{'Adapt','NonAdapt','EnvTranOGminusTM'}); %this is low still; Adapt and NonAdapt is in (4.5, 5) for asym
            allvif{vIdx,3}(flip,i,:) = vifVal{:,:};
            if any(vifVal{:,:}>vifthreshold)
                warning('High colinearity found between adapt, nonadapt, and EnvTranOGminusTM for %s %s.', subjectsToPlotID{vIdx,i},visitNum{vIdx});
                vifVal
            end

            %Dulce's model: react vs context
            vifVal = utils.obsolete_checkVIF(Data,{'ReactiveTMBaseRmd','ContextualTMBaseRmd'}); %this is slightly higher but still <2; for asym, 2.7
            allvif{vIdx,4}(flip,i) = vifVal{:,1};
            if any(vifVal{:,:}>vifthreshold)
                warning('High colinearity found between reactive and contextual with TMBaseRmd for %s %s.', subjectsToPlotID{vIdx,i},visitNum{vIdx});
                vifVal
            end

            vifVal = utils.obsolete_checkVIF(Data,{'Reactive','Contextual'}); %this is slightly higher but still <2; for asym, 2.7
            allvif{vIdx,5}(flip,i) = vifVal{:,1};
            if any(vifVal{:,:}>vifthreshold)
                warning('High colinearity found between reactive and contextual for %s %s.', subjectsToPlotID{vIdx,i},visitNum{vIdx});
                vifVal
            end

            %check the voltage version
            vifVal = utils.obsolete_checkVIF(Data,{'VReactiveTMBaseRmd','VContextualTMBaseRmd'}); %this is slightly higher but still <2; for asym, 2.7
            allvif{vIdx,6}(flip,i) = vifVal{:,1};
            if any(vifVal{:,:}>vifthreshold)
                warning('High colinearity found between Voltage reactive and Voltage contextual with TMBaseRmd for %s %s.', subjectsToPlotID{vIdx,i},visitNum{vIdx});
                vifVal
            end

            vifVal = utils.obsolete_checkVIF(Data,{'VReactive','VContextual'}); %this is slightly higher but still <2; for asym, 2.7
            allvif{vIdx,7}(flip,i) = vifVal{:,1};
            if any(vifVal{:,:}>vifthreshold)
                warning('High colinearity found between Voltage reactive and Voltage contextual for %s %s.', subjectsToPlotID{vIdx,i},visitNum{vIdx});
                vifVal
            end
            
            if contains(subjectsToPlotID{vIdx,i},'Group') %only run it for group data to get a sense, not using these regressors for now.
                %Exploratory: is the NonAdaptWtEnvTrans similar to EnvTrans +
                %nonadapt
                utils.obsolete_checkVIF(Data,{'NonAdaptWtEnvTrans','NonAdapt','EnvTranOGminusTM'}) %this is slightly higher but still <2; remains low for asym
                %now check vif with the addition
                vif([Data{:,'NonAdaptWtEnvTrans'},Data{:,'NonAdapt'}+Data{:,'EnvTranOGminusTM'}])
                %alsocheck for corrcef and cosine
                % note that the data could have high closine but low correlation and vice versa (x
                %and y axis have cosine = 0 but can grow together being highly
                %correlated)
                corrcoef([Data{:,'NonAdaptWtEnvTrans'},Data{:,'NonAdapt'}+Data{:,'EnvTranOGminusTM'}])
                corrcoef(Data{:,{'NonAdaptWtEnvTrans','NonAdapt','EnvTranOGminusTM'}})
                utils.obsolete_cosine_nan(Data{:,{'NonAdaptWtEnvTrans','NonAdapt','EnvTranOGminusTM'}})
                %Results: the NonAdaptWtEnvTrans is very different from
                %EnvTrans + nonadapt, the response is not simply change
                %environmetn plus also washout the adaptation, it's a more
                %complex response when reacting to both changes together.
                %Visually it looks more similar to just the env change.
            end

            if flip == 2
                % Run dulce's model of y ~ contextual + reactive, fit with constants
                %The fit is way better if using asym, individual leg doesn't
                %fit good. So run for asym only. 
                %Note ingeneral asym fit is better for both the transition model as
                %well as dulce's model. Pablo's model seems to fit better than
                %Dulce's model.
                allAsymCos{i,1} = emgAnalysis.findCosBtwAsymOfEpochs(Data, {'Adapt','NonAdapt','EnvTranOGminusTM'},{'EarlyAda','Trans1OG','Trans2TM'});
                allAsymCos{i,2} = emgAnalysis.findCosBtwAsymOfEpochs(Data, {'Reactive','Contextual'},{'EarlyAda','OGPost','TMPost'});
                allAsymCos{i,3} = emgAnalysis.findCosBtwAsymOfEpochs(Data, {'ReactiveTMBaseRmd','ContextualTMBaseRmd'},{'EarlyAdaTMBaseRmd','OGPostOGBaseRmd','TMPostTMBaseRmd'});
            end
            % %TODO: Dulce's model run step by step, and later run on a muscle by muscle basis.
            % allModel{i,flip} = currModels;

            %% Plot a visual focusing on the regression equation terms: TMBase, EarlyAda, Context, Reac, and the last 3 with TMBase removed
            %remember checkboard z-values read the bottom left of each
            %heatmap square.
            fh=figure('Units','Normalized','OuterPosition',[0 0 1 1]);
            ph=tight_subplot(1,14,[.03 .005],.04,.04); %base, tmpost no bias removal, then tmpost with bias removal
            [~,~,~,~,~] = subjectsToPlot{vIdx,i}.plotCheckerboards(newLabelPrefix,earlyAdaEp{vIdx},fh, ph(1,1),[], flip, groupSummMethod);
            title('EarlyAda')
            [~,~,~,~,~] = subjectsToPlot{vIdx,i}.plotCheckerboards(newLabelPrefix,ep{vIdx}(strcmp(ep{vIdx}.Properties.ObsNames,'PosShort_{la}'),:),...
                fh,ph(1,2),[],flip, groupSummMethod);              
            title('Reactive:PosShort_{la}')
            [~,~,~,~,~] = subjectsToPlot{vIdx,i}.plotCheckerboards(newLabelPrefix,lateAdaEp{vIdx},...
                fh,ph(1,3),[],flip, groupSummMethod);                
            title('Contextual: AdaptSS')

            [~,~,~,~,~] = subjectsToPlot{vIdx,i}.plotCheckerboards(newLabelPrefix,earlyAdaEp{vIdx},fh, ph(1,4),refEp, flip, groupSummMethod);
            title('EarlyAda-TMBase')
            [~,~,~,~,~] = subjectsToPlot{vIdx,i}.plotCheckerboards(newLabelPrefix,ep{vIdx}(strcmp(ep{vIdx}.Properties.ObsNames,'PosShort_{la}'),:),...
                fh,ph(1,5),refEp,flip, groupSummMethod);              
            title('Reactive:PosShort_{la}-TMBase')
            [~,~,~,~,~] = subjectsToPlot{vIdx,i}.plotCheckerboards(newLabelPrefix,lateAdaEp{vIdx},...
                fh,ph(1,6),refEp,flip, groupSummMethod);                
            title('Contextual: AdaptSS-TMBase')
            
            [~,~,~,~,~] = subjectsToPlot{vIdx,i}.plotCheckerboards(newLabelPrefix,earlyAdaEp{vIdx},fh, ...
                ph(1,7),OGBaseEp, flip, groupSummMethod);
            title('EarlyAda-OGBase')
            [~,~,~,~,~] = subjectsToPlot{vIdx,i}.plotCheckerboards(newLabelPrefix,ep{vIdx}(strcmp(ep{vIdx}.Properties.ObsNames,'PosShort_{la}'),:),...
                fh,ph(1,8),OGBaseEp,flip, groupSummMethod);              
            title('Reactive:PosShort_{la}-OGBase')
            [~,~,~,~,~] = subjectsToPlot{vIdx,i}.plotCheckerboards(newLabelPrefix,lateAdaEp{vIdx},...
                fh,ph(1,9),OGBaseEp,flip, groupSummMethod);                
            title('Contextual: AdaptSS-OGBase')

            %plot TMBase
            [~,~,~,~,~] = subjectsToPlot{vIdx,i}.plotCheckerboards(newLabelPrefix,refEp,fh,ph(1,10),[],flip, groupSummMethod);
            %plot OGBase
            [~,~,~,~,~] = subjectsToPlot{vIdx,i}.plotCheckerboards(newLabelPrefix,OGBaseEp,fh,ph(1,11),[],flip, groupSummMethod);
            
            %set up consistent colors before plotting voltage data because
            %those are in 1e-6 magnitudes and if using the same color scale
            %they will look all white.
            emgAnalysis.emgRegressionHelper.setupCheckerBoardColor(ph)

            %plot voltage values, they will look blank due to the value
            %being too smal (10e-6 range)
            [~,~,~,~,~] = subjectsToPlot{vIdx,i}.plotCheckerboards(rawDataLabelPrefix,earlyAdaEp{vIdx},fh, ph(1,12),[], flip, groupSummMethod);
            title('Volt:EarlyAda')
            [~,~,~,~,~] = subjectsToPlot{vIdx,i}.plotCheckerboards(rawDataLabelPrefix,ep{vIdx}(strcmp(ep{vIdx}.Properties.ObsNames,'PosShort_{la}'),:),...
                fh,ph(1,13),[],flip, groupSummMethod);              
            title('Volt:Reactive:PosShort_{la}')
            [~,~,~,~,~] = subjectsToPlot{vIdx,i}.plotCheckerboards(rawDataLabelPrefix,lateAdaEp{vIdx},...
                fh,ph(1,14),[],flip, groupSummMethod);                
            title('Volt:Contextual: AdaptS')
            
            if (saveResAndFigure) %only save the regression figure (regressors vs the y variables checkerboards)   
                if ~(isfolder(resDir{vIdx,i}))
                    mkdir(resDir{vIdx,i})
                end
                saveas(fh, [resDir{vIdx,i} subjectsToPlotID{vIdx,i} 'Checkerboard_' saveSuffix '_RegTermOnly' '.png'])
                saveas(fh, [resDir{vIdx,i} subjectsToPlotID{vIdx,i} 'Checkerboard_' saveSuffix '_RegTermOnly'])
            end

            %% If intervention, add another data structure for the intermediate transitions (adapt 2-5 early, ss, and TMPost1-4)
            intervention = utils.DetermineProtocol(studyID, str2double(strrep(visitNum{vIdx},'V0','')));
            if intervention
                %plot AE per bout and find AEScalar, and cos(TMPost,
                %TMBase) per bout
                fh=figure('Units','Normalized','OuterPosition',[0 0 1 1]);
                ph=tight_subplot(1,9,[.03 .005],.04,.04); %base, tmpost no bias removal, then tmpost with bias removal
                [~,~,~,data_tmbase,~] = subjectsToPlot{vIdx,i}.plotCheckerboards(newLabelPrefix,refEp,fh,ph(1,1),[],flip, groupSummMethod);
                data_tmbase = reshape(groupSumFun(data_tmbase),[],1); %reshape into column vector
                for bout = 1:4
                    %first get the data without baseline removeal
                    [~,~,~,data,~] = subjectsToPlot{vIdx,i}.plotCheckerboards(newLabelPrefix,ep{vIdx}(strcmp(ep{vIdx}.Properties.ObsNames,['TMPost' num2str(bout) '_{Early}']),:),fh,ph(1,bout*2),[],flip, groupSummMethod);
                    cosAEWtBaseline_TMpractice(flip,i,bout) = utils.obsolete_cosine_nan(data_tmbase, reshape(groupSumFun(data),[],1));
                    %next get the TMPost with baseline removed, to compute
                    %aftereffect magnitude.
                    [~,~,~,data,~] = subjectsToPlot{vIdx,i}.plotCheckerboards(newLabelPrefix,ep{vIdx}(strcmp(ep{vIdx}.Properties.ObsNames,['TMPost' num2str(bout) '_{Early}']),:),fh,ph(1,bout*2+1),refEp,flip, groupSummMethod);
                    title(['TMPost' num2str(bout) '_{Early} - TMBase']) %change subplot title to indicate this is baseline removed
                    AEScalar_TMpractice(flip,i,bout) = utils.obsolete_vecnorm_nan(reshape(groupSumFun(data),[],1));
                end                
                clear data_tmbase data
                
                %fix color bar scale
                emgAnalysis.emgRegressionHelper.setupCheckerBoardColor(ph);

                if saveResAndFigure
                    if ~isfolder(resDir{vIdx,i})
                        mkdir(resDir{vIdx,i})
                    end
                    saveas(fh, [resDir{vIdx,i} subjectsToPlotID{vIdx,i} saveSuffix '_AETM_' '_pracBout.png'])
                    saveas(fh, [resDir{vIdx,i} subjectsToPlotID{vIdx,i} saveSuffix '_AETM_' '_pracBout'])
                end

                %now get data for regression (early ada for bout 2-5 and early tmpost
                %for 1-4)
                Data_prac = cell(2,24); %data per epoch, in each cell is 12 (subinterval)x28(muscles)x1(epoch)x21(subjects)
                for dttype = 1:2 %1nomralized, 2 = voltage
                    fh(dttype)=figure('Units','Normalized','OuterPosition',[0 0 1 1]);
                    ph=tight_subplot(1,24,[.03 .005],.04,.04);
                    if dttype == 1
                        curlabel = newLabelPrefix; 
                        prefix = '';
                    else
                        curlabel = rawDataLabelPrefix;
                        prefix = 'Voltage ';
                    end
                    phidx = 1;
                    for ref = 1:3 %-TMBase, no, -OGBase
                        if ref == 1
                            currefep = refEp;
                            currefstr = '-TMBase';
                        elseif ref == 2
                            currefep = [];
                            currefstr = '';
                        else
                            currefep = OGBaseEp;
                            currefstr = '-OGBase';
                        end
                        for bout = 1:4 %TMPost 1-4
                            [~,~,~,Data_prac{dttype,phidx},~] = subjectsToPlot{vIdx,i}.plotCheckerboards(curlabel,...
                                ep{vIdx}(strcmp(ep{vIdx}.Properties.ObsNames,['TMPost' num2str(bout) '_{Early}']),:),...
                                fh(dttype), ph(1,phidx),currefep, flip, groupSummMethod);
                            title([prefix 'TMPost' num2str(bout) '_{Early}' currefstr]);
                            phidx = phidx + 1; %increment the pointer
                        end
                        for bout = 2:5 %earlada 2-5
                            [~,~,~,Data_prac{dttype,phidx},~] = subjectsToPlot{vIdx,i}.plotCheckerboards(curlabel,...
                                ep{vIdx}(strcmp(ep{vIdx}.Properties.ObsNames,['Adapt' num2str(bout) '_{Early}']),:),...
                                fh(dttype), ph(1,phidx),currefep, flip, groupSummMethod);
                            title([prefix 'Adapt' num2str(bout) '_{Early}' currefstr]);
                            phidx = phidx + 1; %increment the pointer
                        end
                    end
                    sgtitle([prefix 'Practice bout data'])
                    if dttype == 1
                        %doesn't work well for voltage data.
                        emgAnalysis.emgRegressionHelper.setupCheckerBoardColor(ph);               
                    end
    
                    if (saveResAndFigure) %only save the regression figure (regressors vs the y variables checkerboards)   
                        if ~(isfolder(resDir{vIdx,i}))
                            mkdir(resDir{vIdx,i})
                        end
                        saveas(fh(dttype), [resDir{vIdx,i} subjectsToPlotID{vIdx,i} 'Checkerboard_' saveSuffix '_pracBout' prefix '.png'])
                        saveas(fh(dttype), [resDir{vIdx,i} subjectsToPlotID{vIdx,i} 'Checkerboard_' saveSuffix '_pracBout' prefix])
                    end
                end; clear dttype prefix curlabel

                %reformat the data, flatten the matrix (muscle x time) to a
                %column
                Data_prac = reshape(Data_prac,1,[]); %reformat to 1 row first.
                if ~contains(subjectsToPlotID{vIdx,i},'Group') %individual data
                    for j = 1:size(Data_prac,2) 
                        %if individal, each cell in the data is of size:
                        %12x28x1 (epoch)x1 (subject), so simply do [],1 is good
                        %enough
                        Data_prac{j} = reshape(Data_prac{j}, [],1); %make it a column vector
                    end
                else %group data, summarize the data (take mean or median)
                    for j = 1:size(Data_prac,2)
                        % if individal, each cell in the data is of size: 12x28x1 (epoch)x12 (subject)
                        % so first mean or median over the 4th dimension first
                        d=groupSumFun(Data_prac{j}); %d should be 12x28
                        Data_prac{j} = reshape(d, [],1); %now will be make it a column vector
                    end
                end; clear d j
                Data_prac = cell2mat(Data_prac);
                Data_prac = array2table(Data_prac,'VariableNames',{'TMPost1TMBaseRmd','TMPost2TMBaseRmd','TMPost3TMBaseRmd','TMPost4TMBaseRmd','EarlyAda2TMBaseRmd','EarlyAda3TMBaseRmd','EarlyAda4TMBaseRmd','EarlyAda5TMBaseRmd',...
                    'TMPost1','TMPost2','TMPost3','TMPost4','EarlyAda2','EarlyAda3','EarlyAda4','EarlyAda5',...
                    'TMPost1OGBaseRmd','TMPost2OGBaseRmd','TMPost3OGBaseRmd','TMPost4OGBaseRmd',...
                    'EarlyAda2OGBaseRmd','EarlyAda3OGBaseRmd','EarlyAda4OGBaseRmd','EarlyAda5OGBaseRmd',...
                    'V:TMPost1TMBaseRmd','V:TMPost2TMBaseRmd','V:TMPost3TMBaseRmd','V:TMPost4TMBaseRmd',...
                    'V:EarlyAda2TMBaseRmd','V:EarlyAda3TMBaseRmd','V:EarlyAda4TMBaseRmd','V:EarlyAda5TMBaseRmd',...
                    'V:TMPost1','V:TMPost2','V:TMPost3','V:TMPost4','V:EarlyAda2','V:EarlyAda3','V:EarlyAda4','V:EarlyAda5',...
                    'V:TMPost1OGBaseRmd','V:TMPost2OGBaseRmd','V:TMPost3OGBaseRmd','V:TMPost4OGBaseRmd',...
                    'V:EarlyAda2OGBaseRmd','V:EarlyAda3OGBaseRmd','V:EarlyAda4OGBaseRmd','V:EarlyAda5OGBaseRmd'});

                if flip == 2
                    % Run dulce's model of y ~ contextual + reactive, fit with constants
                    %The fit is way better if using asym, individual leg doesn't
                    %fit good. So run for asym only. 
                    %Note ingeneral asym fit is better for both the transition model as
                    %well as dulce's model. Pablo's model seems to fit better than
                    %Dulce's model.
                    %this is ok bc all data have baseline removed.
                    asymCosRegressor_TMpractice{i,1} = emgAnalysis.findCosBtwAsymOfEpochs([Data Data_prac], {'Adapt','NonAdapt','EnvTranOGminusTM'},{'EarlyAda2','EarlyAda3','EarlyAda4','EarlyAda5'});
                    asymCosRegressor_TMpractice{i,2} = emgAnalysis.findCosBtwAsymOfEpochs([Data Data_prac], {'Adapt','NonAdapt','EnvTranOGminusTM'},{'TMPost1','TMPost2','TMPost3','TMPost4'});
                    asymCosRegressor_TMpractice{i,3} = emgAnalysis.findCosBtwAsymOfEpochs([Data Data_prac], {'Reactive','Contextual'},{'EarlyAda2','EarlyAda3','EarlyAda4','EarlyAda5'});
                    asymCosRegressor_TMpractice{i,4} = emgAnalysis.findCosBtwAsymOfEpochs([Data Data_prac], {'Reactive','Contextual'},{'TMPost1','TMPost2','TMPost3','TMPost4'});
                    asymCosRegressor_TMpractice{i,5} = emgAnalysis.findCosBtwAsymOfEpochs([Data Data_prac], {'ReactiveTMBaseRmd','ContextualTMBaseRmd'},{'EarlyAda2TMBaseRmd','EarlyAda3TMBaseRmd','EarlyAda4TMBaseRmd','EarlyAda5TMBaseRmd'});
                    asymCosRegressor_TMpractice{i,6} = emgAnalysis.findCosBtwAsymOfEpochs([Data Data_prac], {'ReactiveTMBaseRmd','ContextualTMBaseRmd'},{'TMPost1TMBaseRmd','TMPost2TMBaseRmd','TMPost3TMBaseRmd','TMPost4TMBaseRmd'});
                end
                
                %now store the data, col1 = id, col2 = tmpost bout idx,
                %col3 = early ada bout idx, col4 = tmpost, col5 = earlyada
                %first reformat.
                Data_prac = [repmat(i,size(Data_prac,1) * 4,1), reshape(repmat(1:4,size(Data_prac,1),1),[],1), reshape(repmat(2:5,size(Data_prac,1),1),[],1),...
                        reshape(Data_prac{:,{'TMPost1TMBaseRmd','TMPost2TMBaseRmd','TMPost3TMBaseRmd','TMPost4TMBaseRmd'}},[],1),...
                        reshape(Data_prac{:,{'EarlyAda2TMBaseRmd','EarlyAda3TMBaseRmd','EarlyAda4TMBaseRmd','EarlyAda5TMBaseRmd'}},[],1),...
                        reshape(Data_prac{:,{'TMPost1','TMPost2','TMPost3','TMPost4'}},[],1),...
                        reshape(Data_prac{:,{'EarlyAda2','EarlyAda3','EarlyAda4','EarlyAda5'}},[],1),...
                        reshape(Data_prac{:,{'TMPost1OGBaseRmd','TMPost2OGBaseRmd','TMPost3OGBaseRmd','TMPost4OGBaseRmd'}},[],1),...
                        reshape(Data_prac{:,{'EarlyAda2OGBaseRmd','EarlyAda3OGBaseRmd','EarlyAda4OGBaseRmd','EarlyAda5OGBaseRmd'}},[],1),...
                        reshape(Data_prac{:,{'V:TMPost1TMBaseRmd','V:TMPost2TMBaseRmd','V:TMPost3TMBaseRmd','V:TMPost4TMBaseRmd'}},[],1),...
                        reshape(Data_prac{:,{'V:EarlyAda2TMBaseRmd','V:EarlyAda3TMBaseRmd','V:EarlyAda4TMBaseRmd','V:EarlyAda5TMBaseRmd'}},[],1),...
                        reshape(Data_prac{:,{'V:TMPost1','V:TMPost2','V:TMPost3','V:TMPost4'}},[],1),...
                        reshape(Data_prac{:,{'V:EarlyAda2','V:EarlyAda3','V:EarlyAda4','V:EarlyAda5'}},[],1),...
                        reshape(Data_prac{:,{'V:TMPost1OGBaseRmd','V:TMPost2OGBaseRmd','V:TMPost3OGBaseRmd','V:TMPost4OGBaseRmd'}},[],1),...
                        reshape(Data_prac{:,{'V:EarlyAda2OGBaseRmd','V:EarlyAda3OGBaseRmd','V:EarlyAda4OGBaseRmd','V:EarlyAda5OGBaseRmd'}},[],1),...
                        ];
                if flip == 1
                    allPracticeData = [allPracticeData;Data_prac];
                elseif flip == 2
                    allPracticeData_asym = [allPracticeData_asym;Data_prac];
                end
            end
            %clean up to make sure we don't run out of memory
            close all; clc; clear vifVal Data Data_prac
        end
        toc
    end

    if saveResAndFigure %save data per session. 
        fprintf('..............\nSaving data per session..............')
        tic
        if ~isfolder(groupResDirByVist{vIdx})
            mkdir(groupResDirByVist{vIdx})
        end
        description = ['AEScalar and cosAEWtBaseline: dim1 = all data by leg vs asym x dim2 = subjects x dim3 = (OG then TM).',...
            'AEScalar = magnitude of EMG aftereffects. ',...
            'cosAEWtBaseline = cosine similarity of the aftereffects and the corresponding baseline',...
            ' (the more similar/closer to 1, indicate less aftereffects or better switching to baseline)',...
            'allAsymCos = subjects x 2 (cosine matrix of similarities between adapt,nonadapt,env vs earlyada,TMPost,OGPost; then cosine matrix of similarities of context/reactive vs ealryAda,TMPost,OGPost)'];
            % 'allModels = subjects x 2 (byleg modesl, then asym models)',...
        %save with a timestamp to avoid overwrite? (being extra cautious)
        save([groupResDirByVist{vIdx} filesep 'Result_AEScalar_Cos' visitNum{vIdx} '_Group' num2str(getGroup) '_Ind' num2str(getIndSubjects) '-' dateStamp], 'AEScalar','cosAEWtBaseline','description','allAsymCos','subjectsToPlotID');
        save([groupResDirByVist{vIdx} filesep 'Result_AEScalar_Cos' visitNum{vIdx} '_Group' num2str(getGroup) '_Ind' num2str(getIndSubjects) '-Latest'], 'AEScalar','cosAEWtBaseline','description','allAsymCos','subjectsToPlotID');
        clear description
    end
    %clean up to avoid out of memory
    clear AEScalar cosAEWtBaseline allAsymCos
    toc
end

if saveResAndFigure 
    fprintf('..............\nSaving data for all subjects in the study %s..............',studyID)
    tic
    alldatavarnames = {'SubIdx','VisitIdx','Trans1OG','Trans2TM','EarlyAdaTMBaseRmd','Adapt','NonAdapt',...
                'AdaptSwapLeg','EnvTranOGminusTM','EnvTranTMminusOG','NonAdaptWtEnvTrans',...
                'OGPostOGBaseRmd','TMPostTMBaseRmd','AdaptWtEnvTrans','TMBase','OGBase',...
                'ReactiveTMBaseRmd','ContextualTMBaseRmd',...
                'EarlyAda','Reactive','Contextual',...
                'EarlyAdasOGBaseRmd','ReactiveOGBaseRmd','ContextualOGBaseRmd',...
                'VoltEarlyAdaTMBaseRmd','VoltReactiveTMBaseRmd','VoltContextualTMBaseRmd',...
                'VoltEarlyAda','VoltReactive','VoltContextual',...
                'VoltEarlyAdaOGBaseRmd','VoltReactiveOGBaseRmd','VoltContextualOGBaseRmd'};
    allData = array2table(allData,'VariableNames',alldatavarnames);
    %there is data exclusion in AUC, full ID only in visit3
    possibleIds = subjectsToPlotID(vIdxWtAllIds,:);
    possibleIds = strrep(possibleIds,visitNum{vIdxWtAllIds},''); %get rid of the V##, bc will have a column for Vxx
    allData.SubID = possibleIds(1,allData{:,'SubIdx'})'; %this is harder to work with later but easier to understand the data, particularlky if we have a group subject mixed in there.
    allData.VisitName = visitNum(allData{:,'VisitIdx'})'; 
    allData.muscleLabels = allDataLabels;
    %put the identifiers (ID, visit, muscle labels) first before data.
    allData = movevars(allData, 'SubID', 'Before', 'SubIdx');
    allData = movevars(allData, 'VisitName', 'Before', 'VisitIdx');
    allData = movevars(allData, 'muscleLabels', 'After', 'VisitIdx');
    allData = movevars(allData, 'EarlyAda','After','EarlyAdaTMBaseRmd'); 
    
    if ~isempty(allData_asym)
        allData_asym = array2table(allData_asym,'VariableNames',alldatavarnames);
        allData_asym.SubID = possibleIds(1,allData_asym{:,'SubIdx'})'; %this is harder to work with later but easier to understand the data, particularlky if we have a group subject mixed in there.
        allData_asym.VisitName = visitNum(allData_asym{:,'VisitIdx'})'; 
        allData_asym.muscleLabels = allData_asym_labels;
        allData_asym = movevars(allData_asym, 'SubID', 'Before', 'SubIdx');
        allData_asym = movevars(allData_asym, 'VisitName', 'Before', 'VisitIdx');
        allData_asym = movevars(allData_asym, 'muscleLabels', 'After', 'VisitIdx');
        allData_asym = movevars(allData_asym,"EarlyAda",'After',"EarlyAdaTMBaseRmd"); 
    end

    alldatavarnames = {'SubIdx','TMPostBoutIdx','EarlyAdaBoutIdx','TMPostEarlyTMBaseRmdByBout','EarlyAdaTMBaseRmdByBout',...
        'TMPostEarlyByBout','EarlyAdaByBout',...
        'TMPostEarlyOGBaseRmdByBout','EarlyAdaOGBaseRmdByBout',...
        'VoltTMPostEarlyTMBaseRmdByBout','VoltEarlyAdaTMBaseRmdByBout',...
        'VoltTMPostEarlyByBout','VoltEarlyAdaByBout',...
        'VoltTMPostEarlyOGBaseRmdByBout','VoltEarlyAdaOGBaseRmdByBout'};
    allPracticeData = array2table(allPracticeData,'VariableNames',alldatavarnames);
    allPracticeData.SubID = possibleIds(1,allPracticeData{:,'SubIdx'})';
    allPracticeData.muscleLabels = repmat(allDataLabels(1:length(muscleOrder) *2*12),4* sum(~cellfun(@isempty, subjectsToPlotID(practiceVIdx,:))),1); %index the first unique set, number of unique = muscles x 2 (2 legs) x 12 intervals
    %repeat n = #subjects times, valid subjects are in visit02 (row2) and
    %have non empty names
    allPracticeData = movevars(allPracticeData, 'SubID', 'Before', 'SubIdx');
    allPracticeData = movevars(allPracticeData, 'muscleLabels', 'After', 'SubIdx');
    
    if ~isempty(allPracticeData_asym)
        allPracticeData_asym = array2table(allPracticeData_asym,'VariableNames',alldatavarnames);
        allPracticeData_asym.SubID = possibleIds(1,allPracticeData_asym{:,'SubIdx'})';
        allPracticeData_asym.muscleLabels = repmat(allData_asym_labels(1:length(muscleOrder) *12),4 * sum(~cellfun(@isempty, subjectsToPlotID(practiceVIdx,:))),1); %index the first unique set, number of unique = muscles x1 (asym only) x 12 intervals
        allPracticeData_asym = movevars(allPracticeData_asym, 'SubID', 'Before', 'SubIdx');
        allPracticeData_asym = movevars(allPracticeData_asym, 'muscleLabels', 'After', 'SubIdx');
    end

    allvif = array2table(allvif,'VariableNames',{'AdaptVsNonAdaptPerSub','AdaptSwapLegVsNonAdaptPerSub','AdaptVsNonAdaptVsEnvTranOGminusTMPerSub',...
        'ReactiveVsContextualTMBaseRmdPerSub','ReactiveVsContextualPerSub','VoltReactiveVsContextualTMBaseRmdPerSub','VoltReactiveVsContextualPerSub'},...
        'RowNames',visitNum);
    description = ['SubIdx is indexing into the subjectsToPlotID array. visitIdx index into the visitNum array. '...
        'Inside each cell of allvif is a 3D matrix = flip (byleg, then asym) x subIdx x variables involved to compute VIF in the same order as the cell title.'];
    save([groupAllSessionResDir filesep 'DataForReg_Group' num2str(getGroup) '_Ind' num2str(getIndSubjects) '-' dateStamp], 'allData','allData_asym','allPracticeData','allPracticeData_asym','allvif','subjectsToPlotID','visitNum','description');
    save([groupAllSessionResDir filesep 'DataForReg_Group' num2str(getGroup) '_Ind' num2str(getIndSubjects) '-Latest'], 'allData','allData_asym','allPracticeData','allPracticeData_asym','allvif','subjectsToPlotID','visitNum','description');
    toc
end

diary off