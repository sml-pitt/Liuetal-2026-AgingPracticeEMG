% this script plots the EMG traces for reactive, contextual and OG post
% conditions, for the BATS group (dulce's young adults generalization
% modelling study)

%% load data, set up flags to save plots
subjectID = 'BATS01';
load(['X:\Shuqi\Grant\2024SpringNSFEMG\BATSData\' subjectID '.mat'])
saveDir = 'X:\Shuqi\Grant\2024SpringNSFEMG\Results\';
saveResAndFigure = false;

%% plot the trace.
%set up events, muscles, common plot colors
events={'RHS','LTO','LHS','RTO'};
alignmentLengths=[16,32,16,32];
poster_colors;
colorOrder=[p_red; p_orange; p_fade_green; p_fade_blue; p_plum; p_green; p_blue; p_fade_red; p_lime; p_yellow; [0 0 0]; p_gray];
prc=[16,84];
fh=figure('Units','Normalized');
f2 = figure('Units','Normalized');

%plot slow TA only
leg = 2; %leg 1=R, 2=L
if leg == 1
    alignmentEvent = events;
    legLabel = 'R';
else
    alignmentEvent = events([3,4,1,2]);
    legLabel='L';
end

condsAll = {{'TM mid 1','Post 1'}; {'TM mid 1', 'Neg Short'};{'TM mid 1','Adaptation'};{'TM mid 1','Schematic'}};
strideAll = {[-45:-6],[2:11]; [-45:-6],[-15:-6];[-45:-6],[-45:-6];[-45:-6],[0]};
titles={'Post1','NegShortReactive','AdaContextual','Schematic'};
ph = []; %subplot axis, save for link axis later.
for gp = 1:4
    figure(fh);
    ph(gp) = subplot(4,1,gp);
    conds = condsAll{gp};
    stride = strideAll(gp,:);
    dataToPlot = {};
    for condIdx = 1:length(conds)
        if gp >=2 && condIdx == 1
            toPlot = baseTimeCourse;          
        else
            if gp == 4 && condIdx == 2 %schematics, make up data.
                schematicData = repelem(reactTimeCourse.Data,1,1,4); %pad reactive to have also 40 strides for easier adding later
%                 schematicData = 0.2*schematicData + 1*contextTimeCourse.Data;
%                 %inject some noise (this is probably overkill)
%                 noise = normrnd(0, mean(nanstd(schematicData,0,3)),[96,1,40]); %mean of sd of the 40 strides.
%                 schematicData = schematicData + noise;
                schematicData = [schematicData(1:48,1,:);contextTimeCourse.Data(49:end,1,:)];
                toPlot.Data = schematicData;
            else
                dataToPlot{condIdx} = expData.getAlignedField('procEMGData',conds{condIdx},alignmentEvent,alignmentLengths).getPartialDataAsATS({'LTA'});
                %alignedTimeSeries with data 96x275 (post1), 96x143 (ogbase), 96 might be
                %per stride, 275 and 143 might be stride #.

                strideIdx = stride{condIdx};
                if any(strideIdx<=0) %Counting from the back
                    strideIdx(strideIdx<=0)=size(dataToPlot{condIdx}.Data,3)+strideIdx(strideIdx<=0); 
                end
                toPlot = dataToPlot{condIdx}.getPartialStridesAsATS(strideIdx);
                if gp == 1 && condIdx == 1 %first time getting baseline, find the max and min for normalization later.
                    baselineMax=nanmax(nanmean(squeeze(toPlot.Data),2));
                    baselineMin=nanmin(nanmean(squeeze(toPlot.Data),2));
                end
                toPlot.Data=(toPlot.Data-baselineMin)/(baselineMax-baselineMin); %stretch to 0-100% of baseline
            end
            
            checkerBdData = reshape(toPlot.Data, 8,12,1,[]); %reshape to 8 (sample per interval) x 12 (subintervals like in adapt data) x 1 x strides
            checkerBdData = squeeze(mean(checkerBdData,1)); %average over samples per interval, result in 12 (avg per interval) x strides
            checkerBdData = mean(checkerBdData,2); %average over strides, results in 12 x 1
            
            if gp == 1 && condIdx == 1 %first time getting baseline, save it.
                baseTimeCourse = toPlot;
                baseCheckerData = checkerBdData;
            elseif condIdx == 2
                if gp == 2 %neg short
                    reactTimeCourse = toPlot;
                    reactChecker = checkerBdData;
                elseif gp == 3 %adaptation
                    contextTimeCourse = toPlot;
                    contextChecker = checkerBdData;
                end
            end
        end
        
        figure(fh);
        toPlot.plot(fh,ph(gp),colorOrder(condIdx,:),[],0,stride{condIdx},prc,true); %last 40 strides excluding the last 1   
    end
    
    %plot configuration
    MM=sum(alignmentLengths);
    M=cumsum([0 alignmentLengths]);
    xt=sort([M,M(1:end-1)+[diff(M)/2]]);
    phaseSize=8;
    xt=[0:phaseSize:MM];
    fs=16; %FontSize
    set(gcf,'color','w');
    hold on
    axis tight
    ylabel('')
    ylabel('STA')
    %             set(ph,'YTick',[0,1],'YTickLabel',{'0%','100%'})
    grid on
    legendObj=findobj(ph(gp),'Type','Line');
    legend(legendObj(end:-1:1),conds,'Location','bestoutside')
    
    figure(f2); %Plot checkerboards.
    subplot(4,1,gp);
    clims = [-1 1]*0.2;
    imagesc([checkerBdData - baseCheckerData]',clims);
    title([conds{2} '-base']) %title it by the condition of interst name
    set(gca,'YTickLabels',{}); %gca applies to the last subplot only, don't label y for now.
    colorbar %Showing the colormap bar
end

%now make all time course share the same y-axis
% for gp = 1:3 %find the max y range
%     
% end
figure(fh);
linkaxes(ph,'y')

%configure f2 to look like other checkerboards.
figure(f2);
%set up labels
muscleOrder={'TA', 'PER', 'SOL', 'LG', 'MG', 'BF', 'SEMB', 'SEMT',...
    'VM', 'VL', 'RF', 'HIP','TFL', 'GLU'};
ytl=([strcat('f',muscleOrder) strcat('s',muscleOrder)]);  %List of muscle
ytl(end:-1:1) = ytl(:);
yt=1:length(ytl);
%label first subplot's y axis
subplot(4,1,1);
fs = 10;
set(gca,'XTick',[],'YTick',yt,'YTickLabel',ytl,'FontSize',fs)
set(gca,'CLim',[-1 1]*1,'FontSize',fs); %making sure that the first plot color scheme goes [-1 1] and making the name of the labels larger
%update colors to match usual color scheme.
color4checkerboards
colormap(flipud(map)) %changing the color map to the one tha defined about, we flipup the matrix bc the code does L-R and we want R-L
set(gcf,'color','w'); %setting the background white, gcf applies to the whole figure
set(findall(gcf,'-property','FontSize'),'FontSize',14)

if saveResAndFigure
    figure(fh);
    saveName = [saveDir 'S_TA_Traces\' subjectID];
    sgtitle('STA');
    saveas(fh,saveName)
    set(gcf,'renderer','painters')
    saveas(fh,[saveName '.eps'])
    figure(f2);
    saveName = [saveDir 'S_TA_Checkerboards\' subjectID];
    sgtitle('STA');
    set(gcf,'renderer','painters')
    saveas(f2,[saveName '.eps'])
    saveas(f2,saveName)
end

%% plot checkerboards
%loading data from last grant sumission's model fit results.
load('X:\Shuqi\NirsAutomaticityStudy\DulceData\paramsFiles\IndivSub_indivMuslce_modelFitOGPost.mat')

%set up labels
muscleOrder={'TA', 'PER', 'SOL', 'LG', 'MG', 'BF', 'SEMB', 'SEMT',...
    'VM', 'VL', 'RF', 'HIP','TFL', 'GLU'};
ytl=([strcat('f',muscleOrder) strcat('s',muscleOrder)]);  %List of muscle
ytl(end:-1:1) = ytl(:);
yt=1:length(ytl);

%% plot to visualize the fit
C_perSubject = indivSubOGPost.C;
dataPost = indivSubOGPost.y(:,2:11,:);
dataPost = squeeze(mean(dataPost,2));
yhatPost = indivSubOGPost.yhat(:,2:11,:);
yhatPost = squeeze(mean(yhatPost,2));

subIdx = 1;

clims = [-1 1]*1;
f = figure('units','normalized','outerposition',[0 0 0.75 0.75]);
subplot(1,4,1)
% imagesc((squeeze(unit(:,1,:))'))
imagesc(reshape(C_perSubject(:,1,subIdx),12,28)',clims) 
title('Reactive')
fs = 10;
set(gca,'XTick',[],'YTick',yt,'YTickLabel',ytl,'FontSize',fs)
set(gca,'CLim',[-1 1]*1,'FontSize',fs); %making sure that the first plot color scheme goes [-1 1] and making the name of the labels larger

subplot(1,4,2)
% imagesc((squeeze(unit(:,2,:))'))
imagesc(reshape(C_perSubject(:,2,subIdx),12,28)',clims) 
title('Contextual')

subplot(1,4,3)
imagesc(reshape(dataPost(:,subIdx),[12,28])',clims) 
title('Y')

subplot(1,4,4)
imagesc(reshape(yhatPost(:,subIdx),[12,28])',clims)
title('Yhat')
set(gca,'YTickLabels',{}); %gca applies to the last subplot only

color4checkerboards

% Making the figure a bit prettier
fs=14; %font size
colormap(flipud(map)) %changing the color map to the one tha defined about, we flipup the matrix bc the code does L-R and we want R-L
set(gcf,'color','w'); %setting the background white, gcf applies to the whole figure
% set(gca,'CLim',[-1 1]*1)
set(findall(gcf,'-property','FontSize'),'FontSize',fs)
colorbar %Showing the colormap bar

% compute R2 of the fit
sgtitle(subjectID);
if saveResAndFigure
    set(gcf,'renderer','painters')
    exportgraphics(f,[saveDir 'S_TA_Checkerboards/' subjectID '.eps']);
end
