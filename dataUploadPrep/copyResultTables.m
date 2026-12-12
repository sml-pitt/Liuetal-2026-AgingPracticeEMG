function T = copyResultTables(outRoot)
% COPYRESULTTABLES  Copy the saved data tables, R inputs and R outputs that
% Level 1 / Level 2 reproducibility need into the upload folder.
%
%   T = emgAnalysis.dataUpload.copyResultTables()
%   T = emgAnalysis.dataUpload.copyResultTables(outRoot)
%
% For each outcome below, <outcome>/ResultGeneratedData/** (Data_*.mat|csv,
% RInput/, ROutput/) is copied from the lab server tree to the same relative
% path under outRoot (default <server>/.../NormByTMFast/dataForUpload).
% Figures (anova2wayMixed/, ...) are not copied: Step15 regenerates them.
% Archived runs in history* subfolders are not copied either.
% Files already present in outRoot are skipped (never overwritten).
%
%   Level 2 reads these tables (Step15 figures/tables, Step17 Table S4,
%   R output for the statistics). Level 1 regenerates them from the
%   regbeta file (Step10-13 + R) and can be compared with these copies.
%
% Returns a table: relative path, bytes, 'copied' | 'skipped (exists)'.
% Also writes it to <outRoot>/NormByTMFast/copyResultTables_log.csv.
%
% See also: emgAnalysis.io.seedOutputs, emgAnalysis.dataUpload.makeLevel1,
%   emgAnalysis.dataUpload.makeLevel2

    p = emgAnalysis.io.getPaths();
    if nargin < 1 || isempty(outRoot)
        outRoot = fullfile(p.inRoot, 'NormByTMFast', 'dataForUpload');
    end
    normDir = 'NormByTMFast';
    main = 'anova_RmBiasTMBase_Adaptation6_30';
    refb = fullfile('RefBaseForSensisitivity', 'anova_RmBiasTMBase_RefBase-44_-5');
    outcomes = [ ...
        fullfile(main, {'emgnorm', 'emgnorm_outlierRmd'}), ...
        fullfile(main, 'regbeta', {'coef_lowvif_x1react', 'coef_lowvif_x2context', 'R2_lowvif', ...
            'coef_lowvif_x1react_outlierRmd', 'coef_lowvif_x2context_outlierRmd', ...
            'coef_all_x1react', 'coef_all_x2context'}), ...
        fullfile(refb, {'emgnorm'}), ...
        fullfile(refb, 'regbeta', {'coef_lowvif_x1react', 'coef_lowvif_x2context', 'R2_lowvif'})];

    srcRoot = fullfile(p.inRoot, normDir);
    dstRoot = fullfile(outRoot, normDir);
    assert(~strcmpi(srcRoot, dstRoot), 'Source and destination are the same.');
    lp = @(f) longPath(f);
    rows = cell(0, 3);
    for o = 1:numel(outcomes)
        src = fullfile(srcRoot, outcomes{o}, 'ResultGeneratedData');
        assert(isfolder(lp(src)), 'Not found on the server: %s', src);
        files = dir(fullfile(lp(src), '**', '*'));
        files = files(~[files.isdir]);
        % skip archived runs (e.g. ROutput/history-candelete/)
        files = files(~contains(lower({files.folder}), [filesep 'history']));
        files = files(~startsWith({files.name}, '.')); % e.g. macOS .DS_Store
        for k = 1:numel(files)
            s = fullfile(files(k).folder, files(k).name);
            rel = s(strfind(s, [filesep normDir filesep]) + numel(normDir) + 2 : end);
            d = fullfile(dstRoot, rel);
            if isfile(lp(d))
                rows(end+1, :) = {fullfile(normDir, rel), files(k).bytes, 'skipped (exists)'}; %#ok<AGROW>
                continue
            end
            if ~isfolder(lp(fileparts(d))), mkdir(lp(fileparts(d))); end
            copyfile(s, lp(d));
            rows(end+1, :) = {fullfile(normDir, rel), files(k).bytes, 'copied'}; %#ok<AGROW>
        end
        fprintf('%-75s %4d file(s)\n', outcomes{o}, numel(files));
    end
    T = cell2table(rows, 'VariableNames', {'File', 'Bytes', 'Status'});
    logFile = fullfile(dstRoot, 'copyResultTables_log.csv');
    if isfile(lp(logFile)), logFile = regexprep(logFile, '\.csv$', ['_' char(datetime('now','Format','yyyyMMdd_HHmmss')) '.csv']); end
    writetable(T, lp(logFile));
    fprintf('copied %d, skipped %d (already there); %.1f MB copied\n', sum(strcmp(T.Status,'copied')), ...
        sum(~strcmp(T.Status,'copied')), sum(T.Bytes(strcmp(T.Status,'copied')))/2^20);
end

function f = longPath(f)
% Windows: prefix \\?\ so paths over 260 characters work (the upload tree
% nests NormByTMFast/ twice). No-op elsewhere.
    if ispc && ~startsWith(f, '\\?\') && numel(f) > 2 && f(2) == ':'
        f = ['\\?\' f];
    end
end
