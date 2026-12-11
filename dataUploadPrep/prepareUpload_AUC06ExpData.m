%% Prepare the lightweight AUC06 experimentData files for the data repository
% (Figure 1b, right side; read by Step8_2_createRegExample)
%
% Reads the full experimentData files from the lab server
%   <server>/Shuqi/YANirsAutomaticityStudy/Data/AUC06/V0x/AUC06V0x.mat
% keeps only the conditions Step8_2 needs (plus OGBase/TMSlow for context),
% drops kinematic/kinetic fields that plotEMGtraces never reads, and saves
%   <uploadRoot>/AUC06/V0x/AUC06V0x.mat
% which is the "portable" layout read by emgAnalysis.io.rawExpFile.
%
% With verifyOutputs = true, every plotEMGtraces call made in Step8_2 is run
% on the original and on the reduced object and the traces must be
% identical.
%
% Run from the repository root after setup_paths (legacy layout, lab
% server mounted). Needs labTools on the path.

clear; close all; clc;
addpath(fileparts(fileparts(mfilename('fullpath')))); % repo root (works from any folder)
setup_paths;

condToKeep = {'OGBase', 'TMSlow', 'TMFast', 'TMMidThenAdapt', 'Adaptation'};
% Fields emptied in the kept trials. plotEMGtraces only needs gaitEvents and
% procEMGData. adaptParams is reduced to its fixed parameters (see
% downsizeExpData).
fieldsToRemove = {'angleData', 'adaptParams', 'COPData', 'COMData', 'accData'};

subjectID = 'AUC06';
visits    = {'V01', 'V03'};
verifyOutputs = true;

p = emgAnalysis.io.getPaths();
addpath(fullfile(p.repoRoot, 'dataUploadPrep'));
assert(strcmp(p.layout, 'legacy'), 'Run this with the legacy (lab server) layout.');
assert(exist('experimentData', 'class') == 8, 'labTools must be on the MATLAB path.');
uploadRoot = fullfile(p.resRoot, 'NormByTMFast', 'dataForUpload');

for v = 1:numel(visits)
    srcFile = emgAnalysis.io.rawExpFile(subjectID, visits{v});
    dstDir  = fullfile(uploadRoot, subjectID, visits{v});
    dstFile = fullfile(dstDir, [subjectID visits{v} '.mat']);
    fprintf('\n==== %s%s ====\nLoading %s\n', subjectID, visits{v}, srcFile);
    tic; s = load(srcFile, 'expData'); fprintf('loaded in %.0f s\n', toc);
    expOrig = s.expData; clear s

    [expData, info] = downsizeExpData(expOrig, condToKeep, fieldsToRemove);
    fprintf('Kept conditions   : %s\n', strjoin(info.keptConditions, ', '));
    fprintf('Removed conditions: %s\n', strjoin(info.removedConditions, ', '));
    fprintf('Kept trials       : %s\n', mat2str(info.keptTrials));

    if verifyOutputs
        verifyStep8_2Traces(expOrig, expData);
    end
    clear expOrig

    if ~isfolder(dstDir), mkdir(dstDir); end
    save(dstFile, 'expData', '-v7.3');
    d = dir(dstFile); s0 = dir(srcFile);
    fprintf('Saved %s\n  %.1f MB (original %.1f MB)\n', dstFile, d.bytes/2^20, s0.bytes/2^20);
    clear expData
end

%% ------------------------------------------------------------------------
function verifyStep8_2Traces(expA, expB)
% Run the plotEMGtraces calls of Step8_2 (same arguments) on both objects
% and require identical traces.
    ms = {'LG'};
    normCond = 'TMFast'; normConStride = 40; normCondLate = true;
    normCondIgnoreEarly = 0; normCondIgnoreLate = 5;
    % {conds, late, strides, ignoreEarly, ignoreLate}
    calls = { ...
        {'TMMidThenAdapt'}, false, 1,  157, 0;  % y, stride 158
        {normCond},         true,  40, 0,   5;  % TMFast normalization window
        {'TMMidThenAdapt'}, false, 4,  151, 0;  % reactive
        {'TMMidThenAdapt'}, false, 40, 105, 0;  % TMMid baseline
        {'Adaptation'},     true,  40, [],  5}; % context
    for c = 1:size(calls, 1)
        out = cell(1, 2);
        exps = {expA, expB};
        for k = 1:2
            fh = figure('Visible', 'off');
            [~, out{k}] = plotEMGtraces(exps{k}, calls{c,1}, ms, calls{c,2}, calls{c,3}, ...
                true, normCond, calls{c,4}, calls{c,5}, ...
                normConStride, normCondLate, normCondIgnoreEarly, normCondIgnoreLate, ...
                fh, [subplot(1,2,1), subplot(1,2,2)]);
            close(fh);
        end
        assert(isequaln(out{1}, out{2}), 'Traces differ for %s (call %d)', calls{c,1}{1}, c);
        fprintf('  verified plotEMGtraces call %d (%s): identical\n', c, calls{c,1}{1});
    end
end
