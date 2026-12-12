function T = table1_demographics(saveTable)
% TABLE1_DEMOGRAPHICS  Table 1: participant characteristics by age group.
%
%   T = table1_demographics()        print and save <outputRoot>/Table1/
%   T = table1_demographics(false)   print only
%
% Reads Demographics/demographics.mat (see emgAnalysis.io.demographicsFile).
% That file was created once by the authors from an internal spreadsheet
% (race) and the kinematic/clinical data of the companion study (NIRS
% Automaticity code base, https://pubmed.ncbi.nlm.nih.gov/41648542/); see
% README.md.
%
% Table 1 rows (columns YA, OA):
%   n; age, BMI, baseline overground speed and FGA as mean (SD); % female;
%   % per race category. FGA was collected for older adults only.
%
% demographics.mat holds a table "demographics" with one row per group
% (row names YA/OA; each variable is a 1 x n vector over that group's
% participants): Age, Sex, bmi, DominantLeg, OGSpeedBaseline, OGSpeedPost,
% MoCA, FGA, Race. A table with one row per participant and a "group"
% column is accepted too.

    if nargin < 1, saveTable = emgAnalysis.io.runConfig().saveFigures; end
    S = load(emgAnalysis.io.demographicsFile(), 'demographics');
    D = toLong(S.demographics);
    groups = emgAnalysis.emgConsts.groupNameFormatted(end:-1:1); %OA first
    % {variable, row label}
    contVars = {'Age', 'Age (years)'; 'bmi', 'BMI (kg/m^2)'; ...
                'OGSpeedBaseline', 'Baseline overground speed (m/s)'; 'FGA', 'FGA'};

    rowNames = {}; cells = {};
    inGroup = @(g) strcmp(D.group, groups{g});
    nRow = cell(1, numel(groups));
    for g = 1:numel(groups)
        nRow{g} = sprintf('%d', sum(inGroup(g)));
    end
    rowNames{end+1} = 'n'; cells(end+1, :) = nRow;
    for v = 1:size(contVars, 1)
        row = cell(1, numel(groups));
        for g = 1:numel(groups)
            x = double(D.(contVars{v,1})(inGroup(g)));
            x = x(~isnan(x));
            if isempty(x)
                row{g} = '-';
            else
                row{g} = sprintf('%.2f (%.2f)', mean(x), std(x));
            end
        end
        rowNames{end+1} = contVars{v,2}; cells(end+1, :) = row; %#ok<AGROW>
    end
    % % female
    row = cell(1, numel(groups));
    for g = 1:numel(groups)
        x = lower(strtrim(cellstr(string(D.Sex(inGroup(g))))));
        row{g} = sprintf('%.2f%%', 100 * mean(strcmp(x, 'female')));
    end
    rowNames{end+1} = 'Female (%)'; cells(end+1, :) = row;
    % % per race category
    race = strtrim(cellstr(string(D.Race)));
    cats = unique(race, 'stable');
    for c = 1:numel(cats)
        row = cell(1, numel(groups));
        for g = 1:numel(groups)
            row{g} = sprintf('%.2f%%', 100 * mean(strcmp(race(inGroup(g)), cats{c})));
        end
        rowNames{end+1} = ['Race: ' cats{c} ' (%)']; cells(end+1, :) = row; %#ok<AGROW>
    end
    T = cell2table(cells, 'VariableNames', groups, 'RowNames', matlab.lang.makeUniqueStrings(rowNames));
    disp(T)
    if saveTable
        outDir = emgAnalysis.io.paperDir('Table1');
        writetable(T, fullfile(outDir, 'Table1_demographics.csv'), 'WriteRowNames', true);
        fprintf('Table 1 saved to %s\n', fullfile(outDir, 'Table1_demographics.csv'));
    end
end

function L = toLong(D)
% One row per participant with a cellstr "group" column.
    if ismember('group', D.Properties.VariableNames)
        L = D;
        L.group = cellstr(string(L.group));
        return
    end
    grpNames = D.Properties.RowNames;
    assert(~isempty(grpNames), 'demographics: expected row names (YA/OA) or a "group" column.');
    vars = D.Properties.VariableNames;
    L = table();
    for g = 1:height(D)
        Lg = table();
        n = [];
        for v = 1:numel(vars)
            x = D{g, vars{v}};
            if iscell(x) && isscalar(x), x = x{1}; end % cell holding the whole vector
            x = x(:);
            if isempty(n), n = numel(x); end
            assert(numel(x) == n, 'demographics: %s has %d values for %s, expected %d.', ...
                vars{v}, numel(x), grpNames{g}, n);
            if ischar(x), x = cellstr(x); end
            Lg.(vars{v}) = x;
        end
        Lg.group = repmat(grpNames(g), n, 1);
        L = [L; Lg]; %#ok<AGROW>
    end
end
