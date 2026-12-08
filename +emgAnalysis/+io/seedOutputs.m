function seedOutputs()
% SEEDOUTPUTS  (portable layout only) Copy the small result tables shipped in
% the data repository into outputRoot, so that every step reads and writes
% one tree without ever modifying the downloaded data.
%
% Copies <dataRoot>/NormByTMFast/{anova_*, RefBaseForSensisitivity}/... to
% <outputRoot>/NormByTMFast/... . Existing files in outputRoot are never
% overwritten (so locally regenerated results are kept). The large .mat
% inputs (regbeta group file, AUC06, ParamsForGroupPlot, Demographics) are
% NOT copied; they are read in place via emgAnalysis.io.resolveRead and
% the other emgAnalysis.io path helpers.

    p = emgAnalysis.io.getPaths();
    if strcmp(p.layout, 'legacy')
        return
    end
    normDir = ['NormBy' char(emgAnalysis.emgNormMethod.TMFast)];
    srcRoot = fullfile(p.dataRoot, normDir);
    dstRoot = fullfile(p.resRoot, normDir);
    if ~isfolder(srcRoot)
        warning('emgAnalysis:io:noNormDir', 'Not found in dataRoot: %s', srcRoot);
        return
    end
    subTrees = dir(srcRoot);
    subTrees = subTrees([subTrees.isdir] & ~startsWith({subTrees.name}, '.'));
    subTrees = subTrees(startsWith({subTrees.name}, 'anova_') | ...
        strcmp({subTrees.name}, 'RefBaseForSensisitivity'));
    nCopied = 0;
    for s = 1:numel(subTrees)
        files = dir(fullfile(srcRoot, subTrees(s).name, '**', '*'));
        files = files(~[files.isdir]);
        for k = 1:numel(files)
            src = fullfile(files(k).folder, files(k).name);
            rel = src(numel(srcRoot)+2:end);
            dst = fullfile(dstRoot, rel);
            if ~isfile(dst)
                if ~isfolder(fileparts(dst)), mkdir(fileparts(dst)); end
                copyfile(src, dst);
                nCopied = nCopied + 1;
            end
        end
    end
    fprintf('seedOutputs: copied %d file(s) from %s to %s\n', nCopied, srcRoot, dstRoot);
end
