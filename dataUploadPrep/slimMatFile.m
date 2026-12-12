function slimMatFile(inFile, outFile, sessionsToKeep, condsToKeep, labelsToDrop)
% SLIMMATFILE  Write a reduced copy of a group data .mat file (dataOA/dataYA
% structs of groupAdaptationData, one field per session).
%
%   emgAnalysis.dataUpload.slimMatFile(inFile, outFile, sessionsToKeep, condsToKeep, labelsToDrop)
%
% Sessions not in sessionsToKeep are removed; each kept session is reduced
% with emgAnalysis.dataUpload.slimGroupData (condsToKeep, labelsToDrop).
% Any other variable in inFile is copied unchanged. One group is held in
% memory at a time. Never overwrites: errors if outFile exists or equals
% inFile. A per-subject report is written next to outFile
% (<name>_slimReport.csv).
%
% See also: emgAnalysis.dataUpload.makeLevel1, emgAnalysis.dataUpload.makeLevel2

    assert(isfile(inFile), 'Input not found: %s', inFile);
    assert(~strcmpi(inFile, outFile), 'Refusing to overwrite the input file.');
    assert(~isfile(outFile), ['Output already exists, not overwriting: %s\n' ...
        'Delete or move it first to rebuild.'], outFile);
    outDir = fileparts(outFile);
    if ~isfolder(outDir), mkdir(outDir); end

    w = whos('-file', inFile); vars = {w.name};
    groups = intersect({'dataOA','dataYA'}, vars, 'stable');
    report = table();
    for g = groups
        gName = g{1};
        fprintf('[%s] loading %s from %s ...\n', char(datetime), gName, inFile); tic
        S = load(inFile, gName); d = S.(gName); clear S
        fprintf('  loaded in %.1f min\n', toc/60);
        for s = fieldnames(d)'
            if ~ismember(s{1}, sessionsToKeep)
                d = rmfield(d, s{1});
                fprintf('  removed session %s\n', s{1});
            end
        end
        for s = sessionsToKeep
            [d.(s{1}), r] = emgAnalysis.dataUpload.slimGroupData(d.(s{1}), condsToKeep, labelsToDrop, ...
                [gName(5:end) ' ' s{1}]);
            report = [report; r]; %#ok<AGROW>
        end
        S.(gName) = d; clear d
        fprintf('  saving %s ...\n', gName); tic
        if ~isfile(outFile)
            save(outFile, '-struct', 'S', '-v7.3');
        else
            save(outFile, '-struct', 'S', '-append');
        end
        fprintf('  saved in %.1f min\n', toc/60);
        clear S
    end
    other = setdiff(vars, groups);
    if ~isempty(other)
        S = load(inFile, other{:});
        save(outFile, '-struct', 'S', '-append');
        fprintf('  copied unchanged: %s\n', strjoin(other, ', '));
    end

    repFile = regexprep(outFile, '\.mat$', '_slimReport.csv');
    writetable(report, repFile);
    in = dir(inFile); out = dir(outFile);
    fprintf('\nDone: %s\n  %.2f GB -> %.2f GB\n  report: %s\n', outFile, in.bytes/2^30, out.bytes/2^30, repFile);
end
