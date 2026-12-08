function [dataTable, dataAll]= writeEarlyChangeDataTable(dataOA, dataYA, byMsParams, bothLegParam, ...
    msNames, bothLegName, dataName, resDataDir, rDataDir, condToGet,strideStart,strideEnd)
    % Build one Level-2 input row per subject x visit x group by averaging a
    % set of per-muscle stride-resolved parameters over a stride window, then
    % write the result as a MATLAB table (.mat/.csv) and as an R-ready CSV.
    %
    % For each group (YA, OA) and visit (Pre, Post) the requested per-muscle
    % parameters are pulled from each subject's adaptData in condition
    % condToGet and reduced to one value per muscle by nanmean over strides
    % [strideStart, strideEnd] (negative bounds use MATLAB 'end' notation).
    % Subjects with no data, or with the requested parameter missing, are left
    % as NaN so the row layout stays symmetric across groups and visits. An
    % optional both-leg (all-muscle) parameter can be averaged the same way and
    % carried alongside. The R-side table renames groupIdx/visitIdx to
    % group/visit and drops the string label columns so the reference levels
    % are group = 1 (YA) and visit = 1 (Pre).
    %
    % Aggregation identity: the reduction is a per-column MEAN. Because the mean
    % is linear, averaging the pre-logged decomposition columns (logAbsCoef,
    % logAbsPartialCorr, logM1 from appendRegBetas) over strides preserves the
    % per-stride identity
    %       log|coef| = log|partial_corr| + log M1
    % at the session level. Do NOT reconstruct log|coef| downstream by logging
    % the aggregated raw coefficient: log|mean(coef)| ~= mean(log|coef|).
    %
    % Examples:
    %   T = writeEarlyChangeDataTable(dataOA, dataYA, ...
    %           strcat(paramByMsBase,'_s_coef_lowvif_x1react'), [], msNames, ...
    %           [], 'coef_lowvif_x1react', resDataDir, rDataDir, ...
    %           'Adaptation', 6, 10);
    %
    % [Prerequisite]
    %   - utils.setupSubIDs() returning {OAIds, YAIds} (assumed equal size).
    %   - dataOA / dataYA each expose .Pre and .Post groupAdaptationData
    %       objects whose adaptData supports getParamInCond.
    %
    % [OUTPUTARGS]
    %   - dataTable: table with one row per subject x visit x group. Metadata
    %       columns groupIdx, group, visitIdx, visit, subIdx, subID (all
    %       categorical), then one column per muscle (named by msNames) holding
    %       the stride-window mean, and, if bothLegParam is given, one further
    %       column named bothLegName. The same table is written to resDataDir as
    %       Data_<condToGet>_<strideStart>_<strideEnd>Strides_<dataName>.{csv,mat}.
    %       e.g, Data_Adaptation_6_10Strides_emgnorm_unbiasedByTMBase or Data_Adaptation_6_10Strides_emgnorm
    %   - dataAll: gp x vis x sub x muscle x stride array of the un-aggregated
    %       per-stride values inside the window (NaN where missing). The subject
    %       dimension is sized by numel(OAIds), which is valid because OAIds and
    %       YAIds are the same size.
    %
    % [INPUTARGS]
    %   - dataOA, dataYA: structs (one per group) each with fields Pre and Post
    %       holding a groupAdaptationData object; adaptData are matched to
    %       subject IDs by name, not index.
    %   - byMsParams: cell array of per-muscle parameter-name strings to extract
    %       and average (one entry per muscle; nMuscle = numel(byMsParams)).
    %   - bothLegParam: single parameter-name string for the both-leg (all
    %       muscles combined) quantity, or [] to skip it.
    %   - msNames: cell array of output column names, one per entry of byMsParams
    %       and in the same order.
    %   - bothLegName: output column name for the both-leg quantity; used only
    %       when bothLegParam is non-empty.
    %   - dataName: file tag inserted into the saved MATLAB and R filenames.
    %   - resDataDir: folder for the MATLAB-side .mat/.csv table (created if
    %       absent).
    %   - rDataDir: folder for the R input CSV(s) (created if absent). Writes
    %       matlab_to_r_data_<condToGet>_<dataName>_byMs.csv, plus
    %       matlab_to_r_data_<condToGet>_<dataName>_bothlegParam.csv when a
    %       both-leg parameter is supplied.
    %   - condToGet, strideStart, strideEnd: condition and inclusive stride
    %       window to average. OPTIONAL as a group: if fewer than 10 arguments
    %       are passed or any of the three is empty, all three DEFAULT to
    %       'Adaptation', 6, 10. Negative stride bounds index from the end.
    %
    % See also: appendRegBetas, utils.setupSubIDs, getParamInCond, writetable,
    %   array2table, categorical
    %
    % $Author:  $	$Date:  $	$Revision:  $
    % Copyright: Sensorimotor Learning Laboratory 2026
    
    if nargin < 10 || isempty(condToGet)|| isempty(strideStart)|| isempty(strideEnd)
        condToGet = 'Adaptation'; % by default get adaptation stride 6-30
        strideStart = 6;
        strideEnd = 10; %new default
    end

    [OAIds, YAIds] = utils.setupSubIDs();
    grpLabels = {'YA','OA'};
    visLabels = {'Pre','Post'}; %pre and post only
    nMuscle = numel(byMsParams);

    %% Add a special handling for R2_lowVIF, the parameter with that exact name doesn't exst, instead get the r2 then remove the rows with high VIF.
    r2lowvifloc = contains(byMsParams,'R2_lowvif');
    if any(r2lowvifloc)
        byMsParams(r2lowvifloc) = strrep(byMsParams(r2lowvifloc), '_lowvif', '');
    end

    if ~isempty(bothLegParam)
        get_bothleg_r2_lowvif = contains(bothLegParam,'R2_lowvif');
        if get_bothleg_r2_lowvif
            bothLegParam = strrep(bothLegParam, '_lowvif', '');
        end
    end
    %% Extract the data in the earlyChange 6-30 adaptation for pre and post
    tic
    fprintf('\n........Extracting data in %s %d-%d strides ............', ...
        condToGet,strideStart,strideEnd);
    %pre allocate nan of expected size so that missing subjects will by
    %default have nan in the right place. This helps for manipulation later
    %because the size is symmetrical for groups and visits
    %NOTE: OAIds and YAIds are guaranteed the same size, so using numel(OAIds)
    %for the subject dimension of dataAll is safe.
    data = nan(numel(visLabels) * (numel(OAIds) + numel(YAIds)),nMuscle); %(subj x vis x grp) x muscles
    dataAll = nan(numel(grpLabels), numel(visLabels), numel(OAIds),nMuscle,strideEnd -strideStart+1); %gp x vis x sub x mu x strides
    gpIdxs = nan(numel(visLabels) * (numel(OAIds) + numel(YAIds)),1);
    visitIdx = nan(numel(visLabels) * (numel(OAIds) + numel(YAIds)),1);
    subLabels = cell(numel(visLabels) * (numel(OAIds) + numel(YAIds)),1); 
    subIdx = nan(numel(visLabels) * (numel(OAIds) + numel(YAIds)),1);
    allMsData = nan(numel(visLabels) * (numel(OAIds) + numel(YAIds)),1);
    rowIdx = 0;
    for gp = 1:numel(grpLabels)
        for v = 1:numel(visLabels)
            curGrp = eval(['data' grpLabels{gp} '.' ...
                visLabels{v}]);
            curIds = eval([grpLabels{gp} 'Ids']);
            for s = 1:numel(curIds) %use this to make sure a row of nan is inserted for AUC05V01
                %always first put in the gp, v, sub idx so that for data
                %that's missing these meta info will be there just data
                %will be nan
                gpIdxs(rowIdx+s) = gp;
                visitIdx(rowIdx+s) = v;
                subIdx(rowIdx+s) = s;
                subLabels{(rowIdx+s)} = curIds{s}; 
    
                %now try to get data, if not exists, skip
                curAdapt = contains(curGrp.ID,curIds{s});
                if ~any(curAdapt)
                    fprintf('\n') %start a new line for warning
                    warning('No data for %s %s. Skipping (leave data table rows as nan).........', curIds{s},visLabels{v});
                    continue;
                end
                curAdapt = curGrp.adaptData{curAdapt};
                curData = curAdapt.getParamInCond(byMsParams,condToGet);
                if isempty(curData) %parameter not found, leave the data as nan
                    warning(['Adapt data %s found but parameters %s does not exist. ' ...
                        'Skipping (leave data table rows as nan) ......'], ...
                        curAdapt.subData.ID, strjoin(byMsParams));
                    continue;
                end
                if any(r2lowvifloc)
                    %check for VIF
                    curVIF = curAdapt.getParamInCond(strrep(byMsParams,'R2','VIF'),condToGet);
                    curVIF = curVIF(1,:); %always same for each column (muscle)
                    highVIFloc = curVIF > emgAnalysis.emgConsts.vif_threshold;
                    curData(:,highVIFloc) = nan; %set the high VIF to nan, so all following operations go on low_vif muslces only
                end
                if strideStart < 0 %use the end notation
                    data(rowIdx+s,:) = eval(['nanmean(curData(end' num2str(strideStart) ...
                        ':end' num2str(strideEnd) ',:));']);
                    dataAll(gp,v,s,:,:) = eval(['curData(end' num2str(strideStart) ...
                        ':end' num2str(strideEnd) ',:)''']);
                else
                    data(rowIdx+s,:) = nanmean(curData(strideStart:strideEnd,:));
                    dataAll(gp,v,s,:,:) = curData(strideStart:strideEnd,:)';
                end

                if ~isempty(bothLegParam) %check if this parameter exists, if not don't append
                    %get all muscles norm
                    curData = curAdapt.getParamInCond(bothLegParam,condToGet);
                    if isempty(curData) %parameter not found, leave the data as nan
                        warning(['Adapt data %s found but both leg parameter %s does not exist. ' ...
                            'Skipping (leave data table rows as nan) ......'], ...
                            curAdapt.subData.ID, bothLegParam);
                        continue;
                    end
                    if get_bothleg_r2_lowvif
                        %check for VIF
                        curVIF = curAdapt.getParamInCond(strrep(bothLegParam,'R2','VIF'),condToGet);
                        curVIF = curVIF(1,:); %always same for each column (muscle)
                        highVIFloc = curVIF > emgAnalysis.emgConsts.vif_threshold;
                        curData(:,highVIFloc) = nan; %set the high VIF to nan, so all following operations go on low_vif muslces only
                    end
                    
                    if strideStart < 0 %use the end notation
                        allMsData(rowIdx+s,:) = eval(['nanmean(curData(end' num2str(strideStart) ...
                            ':end' num2str(strideEnd) ',:));']);
                    else
                        allMsData(rowIdx+s,:) = nanmean(curData(strideStart:strideEnd,:));
                    end
                end
            end
            %Advance the row idx pointer to point to the next session or
            %group's ID (typically would advance by 21, i.e., the number of IDs in this group
            rowIdx = rowIdx + numel(curIds);
        end
    end
    
    dataTable = table;
    dataTable.groupIdx = categorical(gpIdxs);
    dataTable.group = categorical(grpLabels(gpIdxs)');
    dataTable.visitIdx = categorical(visitIdx);
    dataTable.visit = categorical(visLabels(visitIdx)');
    dataTable.subIdx = categorical(subIdx);
    dataTable.subID = categorical(subLabels);
    dataTable = [dataTable,array2table(data,'VariableNames',msNames)];
    if ~isempty(bothLegParam) %check if this parameter exists, if not don't append
        dataTable.(bothLegName) = allMsData;
    end
    
    %save this table to be used in anova later
    fprintf('\nSaving dataTable.....')
    if ~isfolder(resDataDir), mkdir(resDataDir); end
    writetable(dataTable, sprintf('%s%sData_%s_%d_%dStrides_%s.csv',resDataDir, ...
            filesep, condToGet, strideStart, strideEnd, dataName))
    save(sprintf('%s%sData_%s_%d_%dStrides_%s.mat',resDataDir, ...
            filesep, condToGet, strideStart, strideEnd, dataName),'dataTable')
    toc

    %% Step2.1. Calling R for 2way mixed anova with bootstraping and permutation. First prepare the input data for R
    %write a table for R, use groupIdx, visitIdx to make sure reference group
    %is YA, and Pre
    my_data = dataTable;
    my_data = removevars(my_data,{'group', 'visit','subIdx'});
    my_data = renamevars(my_data,{'groupIdx','visitIdx'},{'group', 'visit'});

    if ~isfolder(rDataDir), mkdir(rDataDir); end

    if ~isempty(bothLegParam) %check if this parameter exists, if so, save 2 files.
        %create a new table for the both leg param, keep the both leg param
        %only, and in my_data, keep by muscle param only.
        my_data_bothLeg = my_data;
        my_data_bothLeg = removevars(my_data_bothLeg,msNames); %remove per m param
        my_data = removevars(my_data,bothLegName); %remove both leg param
        
        % In R save a separate file for overall both leg params
        writetable(my_data_bothLeg,[rDataDir 'matlab_to_r_data_' condToGet '_' dataName '_bothlegParam.csv']);
    end
    
    % Always save the myMs file, after the manipulation needed
    writetable(my_data,[rDataDir 'matlab_to_r_data_' condToGet '_' dataName '_byMs.csv']);
    fprintf('\nData has been written to the R output folder:\n %s', rDataDir);
end
