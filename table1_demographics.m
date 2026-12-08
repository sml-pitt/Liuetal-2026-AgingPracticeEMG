function T = table1_demographics(saveTable)
% TABLE1_DEMOGRAPHICS  Table 1: participant characteristics by age group.
%
%   T = table1_demographics()        print and save PaperTables/Table1/
%   T = table1_demographics(false)   print only
%
% Reads Demographics/demographics.mat (see emgAnalysis.io.demographicsFile).
% That file was created once by the authors from an internal spreadsheet
% (race) and the kinematic/clinical data of the companion study (NIRS
% Automaticity code base, https://pubmed.ncbi.nlm.nih.gov/41648542/); see
% README.md. Continuous variables: mean (SD) [min-max]. Categorical
% variables: n (%). MoCA and FGA were collected for older adults only.

    if nargin < 1, saveTable = emgAnalysis.io.runConfig().saveFigures; end
    S = load(emgAnalysis.io.demographicsFile(), 'demographics');
    D = S.demographics;
    groups = {'YA', 'OA'};
    contVars = intersect({'age','height_cm','weight_kg','bmi','ogSpeedBaseline_mps','moca','fga'}, ...
        D.Properties.VariableNames, 'stable');
    catVars  = intersect({'sex','dominantLeg','race','ethnicity'}, D.Properties.VariableNames, 'stable');

    rowNames = {}; cells = {};
    nRow = cell(1, numel(groups));
    for g = 1:numel(groups)
        nRow{g} = sprintf('%d', sum(D.group == groups{g}));
    end
    rowNames{end+1} = 'n'; cells(end+1, :) = nRow;
    for v = contVars
        row = cell(1, numel(groups));
        for g = 1:numel(groups)
            x = D.(v{1})(D.group == groups{g});
            x = x(~isnan(x));
            if isempty(x)
                row{g} = '-';
            else
                row{g} = sprintf('%.2f (%.2f) [%.2f-%.2f]', mean(x), std(x), min(x), max(x));
            end
        end
        rowNames{end+1} = v{1}; cells(end+1, :) = row; %#ok<AGROW>
    end
    for v = catVars
        cats = categories(removecats(categorical(D.(v{1}))));
        for c = 1:numel(cats)
            row = cell(1, numel(groups));
            for g = 1:numel(groups)
                x = categorical(D.(v{1})(D.group == groups{g}));
                k = sum(x == cats{c});
                row{g} = sprintf('%d (%.1f%%)', k, 100 * k / numel(x));
            end
            rowNames{end+1} = [v{1} ': ' cats{c}]; cells(end+1, :) = row; %#ok<AGROW>
        end
    end
    T = cell2table(cells, 'VariableNames', groups, 'RowNames', matlab.lang.makeUniqueStrings(rowNames));
    disp(T)
    if saveTable
        outDir = fullfile(emgAnalysis.io.getPaths().resRoot, 'PaperTables', 'Table1');
        if ~isfolder(outDir), mkdir(outDir); end
        writetable(T, fullfile(outDir, 'Table1_demographics.csv'), 'WriteRowNames', true);
        fprintf('Table 1 saved to %s\n', fullfile(outDir, 'Table1_demographics.csv'));
    end
end
