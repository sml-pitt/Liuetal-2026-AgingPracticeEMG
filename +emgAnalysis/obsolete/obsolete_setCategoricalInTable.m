function dataTbl = setCategoricalInTable(dataTbl, catVars, commonMuscles)
    %Set columns in catVars as categorical variables and order them, this
    %requires knowledge of what categorical variable contains and what
    %order they should be, makes this function not standalone and that's
    %ok/
    %Input:
    %   - dataTbl: a table of data including all the variabels in
    %       catVars that will be set to categorical
    %   - catVars: cell array of strings of categorical variable
    %       names matching the table header
    %Output:
    %   - dataTbl: the data table with the columns in catVars
    %       udpated to be categorical
    for v=catVars
        dataTbl.(v{1}) = categorical(dataTbl.(v{1}));
    end
    
    %set up categorical order
    dataTbl.group = reordercats(dataTbl.group, {'YA','OA'});
    dataTbl.visitFormatted = reordercats(dataTbl.visitFormatted, {'Pre','Post'});
    dataTbl.intervalNum = nominal(dataTbl.intervalNum); %keep the order
    dataTbl.muscleNameOnly = reordercats(dataTbl.muscleNameOnly, commonMuscles);
    
end