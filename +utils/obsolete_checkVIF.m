function vifVal = obsolete_checkVIF(Data, varNamesToCheck)
    %[Input]
    %    - Data: a table of data where each column = 1 variable,
    %       and rows = 336 (12 subinterval *28 muscles flattended)
    %       or 240 for 20 muscles
    %   - varNamesToCheck : cell array of strings containing the
    %       variable names to check, the variable names must be column
    %       headers in the Data table
    %[Output]
    %   - vifVal: the vif value for each variable in a table

    %get location of the variables to check, to keep the order of
    %the input
    [~,colLoc]=ismember(varNamesToCheck,Data.Properties.VariableNames);
    %if there is nan, vif won't work, so first take nan out
    curData = Data{:,colLoc};
    curData=curData(~any(isnan(curData),2),:); %if any row has nan, remove it.
    vifVal = vif(curData); %vif(x1) = use remaining variables x2-xn to predict x1, higher is worse 
    % (meaning the information in x1 is well explained by information in other variables)

    %display it for visualization
    vifVal = array2table(vifVal,'VariableNames',varNamesToCheck);
end