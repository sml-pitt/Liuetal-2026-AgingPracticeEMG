%% Step4. Plot epochs to visualize data
if plotAllEpoch
    plotEp = ep(1:16,:); %exclude the middle transitions.
    for i = 1:length(subjectsToPlot)
        % if plotGroup
        %     adaptDataSubject = groupDataPre;
        %     figSavePath = resDir{end};
        %     figureSaveId = groupID;
        % else
        %     adaptDataSubject = groupDataPre.adaptData{1, i}; 
        %     figSavePath = resDir{i};
        %     figureSaveId = subjectID{i};
        % end
        % adaptDataSubject = groupDataPre.adaptData{1, i};
        adaptDataSubject = subjectsToPlot{i};
        figSavePath = resDir{i};
        figureSaveId = subjectsToPlotID{i};
        fh=figure('Units','Normalized','OuterPosition',[0 0 1 1]);
        ph=tight_subplot(1,length(plotEp),[.03 .005],.04,.04);
        
        flip=true; %to plot by ipsilateral HS so that 1st column is always heel strike
        %if false will plot by fast or slow HS, so 1st column will be heel
        %stride for one leg and double stance of another leg

        ogepIdx = startsWith(plotEp.Condition,'OG');
        tmbaseIdx = strcmp(plotEp.Properties.ObsNames,'TMBase');
        ogbaseIdx = strcmp(plotEp.Properties.ObsNames,'OGBase');
        ogpostMinusSSIdx = strcmp(plotEp.Properties.ObsNames,'OGPost_{Early}-Adapt_{SS}');
        %first plot TMBase
        adaptDataSubject.plotCheckerboards(newLabelPrefix,refEp,fh,ph(1,1),[],flip, groupSummMethod); %plot TMBase reference
        %Plot TM cond after removing TM base reference AND don't plot the
        %TMBase again
        adaptDataSubject.plotCheckerboards(newLabelPrefix,plotEp(~(ogepIdx | tmbaseIdx | ogpostMinusSSIdx),:),fh,ph(1,2:sum(~(ogepIdx | tmbaseIdx | ogpostMinusSSIdx))+1),refEp,flip, groupSummMethod)
        %Plot OGBase
        adaptDataSubject.plotCheckerboards(newLabelPrefix,OGBaseEp,fh,ph(1,sum(~(ogepIdx | tmbaseIdx | ogpostMinusSSIdx))+2),[],flip, groupSummMethod); %plot TMBase reference
        %Plot OG cond after removing OG base reference
        adaptDataSubject.plotCheckerboards(newLabelPrefix,plotEp(ogepIdx & (~ogbaseIdx) & (~ogpostMinusSSIdx),:),fh, ...
            ph(1,sum(~(ogepIdx | tmbaseIdx | ogpostMinusSSIdx))+3: length(plotEp)-1), OGBaseEp,flip, groupSummMethod); 
        %plot the early Post - late Ada block, the subtraction is  created
        %manually by setting late Ada as the refEp
        adaptDataSubject.plotCheckerboards(newLabelPrefix,plotEp(ogpostMinusSSIdx,:),fh,ph(1,end),lateAdaEp{vIdx},flip, groupSummMethod);

        sgtitle('AllEpochCheckerBoard BaselineRmd')
        set(ph(:,1),'CLim',[-1 1]);
        set(ph(:,2:end),'YTickLabels',{},'CLim',[-1 1]);
        set(ph,'FontSize',8)
        pos=get(ph(1,end),'Position');
        axes(ph(1,end))
        colorbar
        set(ph(1,end),'Position',pos);
        set(gcf,'color','w');
        
        if saveResAndFigure
            if not(isfolder(figSavePath))
                mkdir(figSavePath)
            end
            saveas(fh, [figSavePath figureSaveId '_AllEpochCheckerBoard_baselineRmd.png'])
            saveas(fh, [figSavePath figureSaveId '_AllEpochCheckerBoard_baselineRmd']) 
        end
    end
end

%% Step4.2. Plot subsets of epochs: post-adaptation with context specific baseline correction
%AE only pertains to session 1 and long protocols.
% refEpTR = defineReferenceEpoch('TRbase',ep);
OGPostEarlyEp = ep(strcmp(ep.Properties.ObsNames,'OGPost_{Early}'),:);
TMPostEarlyEp = ep(strcmp(ep.Properties.ObsNames,'TMPost_{Early}'),:);
OGPostLateEp = ep(strcmp(ep.Properties.ObsNames,'OGPost_{Late}'),:);
TMPostLateEp = ep(strcmp(ep.Properties.ObsNames,'TMPost_{Late}'),:);
for flip = [1,2] %2 legs separate first (flip = 1) and then asymmetry (flip = 2)
%     the flip asymmetry plots average of summation and the average of
%     asymmetry (forgot how to get that, but there is a version to get summation and difference (asym).
    if flip == 2
        titleSuffix = 'Asym';
    else
        titleSuffix = '';
    end
    for i = 1:length(subjectsToPlot)
        % if plotGroup
        %     adaptDataSubject = groupDataPre;
        %     figureSaveId = groupID;
        % else
        %     adaptDataSubject = groupDataPre.adaptData{1, i}; 
        %     figureSaveId = subjectID{i};
        % end
        adaptDataSubject = subjectsToPlot{i};
        figureSaveId = subjectsToPlotID{i};

        fh=figure('Units','Normalized','OuterPosition',[0 0 1 1]);
        ph=tight_subplot(1,6,[.03 .005],.04,.04);
        
        adaptDataSubject.plotCheckerboards(newLabelPrefix,OGBaseEp,fh,ph(1,1),[],flip, groupSummMethod); %plot OG base
        adaptDataSubject.plotCheckerboards(newLabelPrefix,refEp,fh,ph(1,2),[],flip, groupSummMethod); %plot TMbase
        % plot after effects with no baseline removal
        adaptDataSubject.plotCheckerboards(newLabelPrefix,OGPostEarlyEp,fh,ph(1,3),[],flip, groupSummMethod); 
        adaptDataSubject.plotCheckerboards(newLabelPrefix,TMPostEarlyEp,fh,ph(1,4),[],flip, groupSummMethod); 
        adaptDataSubject.plotCheckerboards(newLabelPrefix,OGPostLateEp,fh,ph(1,5),[],flip, groupSummMethod); 
        adaptDataSubject.plotCheckerboards(newLabelPrefix,TMPostLateEp,fh,ph(1,6),[],flip, groupSummMethod); 
          
        set(ph(:,1),'CLim',[-1 1]);
        set(ph(:,2:end),'YTickLabels',{},'CLim',[-1 1]);
        set(ph,'FontSize',8)
        pos=get(ph(1,end),'Position');
        axes(ph(1,end))
        colorbar
        set(ph(1,end),'Position',pos);
        set(gcf,'color','w');
        sgtitle([titleSuffix ' AfterEffects Checkerboard NoBaseRemoval'])

        if saveResAndFigure
            if plotGroup
                figSavePath = resDir{end};
            else
                figSavePath = resDir{i};
            end
            if not(isfolder(figSavePath))
                mkdir(figSavePath)
            end
            saveas(fh, [figSavePath figureSaveId '_CheckerBoard_AE_NoBase_' titleSuffix '.png'])
            saveas(fh, [figSavePath figureSaveId '_CheckerBoard_AE_NoBase_Asym' titleSuffix])
        end
    end
end

%Result: the group figure looks similar to Dulce's results except for the
%glu/tfl/sat