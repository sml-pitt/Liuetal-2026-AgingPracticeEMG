function cosAsym = findCosBtwAsymOfEpochs(Data, idVarNames, dpVarNames)
    % find cosine between the regressor variable and the independent variable.
    % Another way to assess similarity of the vectors (in directions). We
    % expect the leg asymmetry EMG would have similarities across context but
    % not the individual legs (e.g., TMBase and adapt or post the leg's
    % biomechnical constraints are different; however the difference between
    % the legs could be similar, e.g., post might be similar to -split or
    % negshort)
    % [OUTPUTARGS] 
    %   - cosAsym: table with cosine between each regressor and the
    %       independent variables, each column = regressor, each row =
    %       each independent variable. Using table for easier understanding
    %       of what's in the row and column and give data some labels
    % 
    % [InputArgs]: 
    %   - Data: table of data, each column = variable (regressor or
    %       dependent var), each row = 1 sample for a given muscle at a given
    %       time.
    %   - idVarNames: cell array of independent variable names (or
    %       regressor names), the variable names must be column headers in the
    %       Data table
    %   - dpVarNames: cell arrays of dependent variable names that we are
    %       interested in computing cosine from
    
    %get location of the variables to check, to keep the order of
    %the input
    [~,colLoc]=ismember(idVarNames,Data.Properties.VariableNames);
    idvars = Data{:,colLoc};

    [~,colLoc]=ismember(dpVarNames,Data.Properties.VariableNames);
    dpVars = Data{:,colLoc};
    
    %top half is the asymmetry data, if the asym data comes in with top
    %half asym, bottom total, should index half out (although now the Data
    %is already in a column vector, the index will be a bit tricky, because
    %the reshape g odown by column, puts data in [col1; col2; etc];)
    % asym_trans1 = asymData{4}(:,1:numLabels/2);
    
    cosAsym = utils.obsolete_cosine_nan(idvars,dpVars);
    cosAsym = array2table(cosAsym);
    cosAsym.Properties.VariableNames = strcat('CosWith',dpVarNames);
    cosAsym.Properties.RowNames = idVarNames %print it out
end