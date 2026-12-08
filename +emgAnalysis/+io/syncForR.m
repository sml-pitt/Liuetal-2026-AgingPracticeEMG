function syncForR(direction, outcomes)
% SYNCFORR  (legacy layout only) Copy R inputs/outputs between the lab server
% and the local folder R works in.
%
%   emgAnalysis.io.syncForR('push')            server RInput/  -> local mirror
%   emgAnalysis.io.syncForR('pull', outcomes)  local ROutput/  -> server
%
% Why: R could not read reliably from the server, so R runs on a local
% mirror of <server>/.../NormByTMFast (getPaths().rLocalMirror, by default
% ~/Downloads/EMGV5local). This replaces the manual copy/paste that used to
% happen before and after running RCode/Step14_logR2wayMixedAnovaOutput.r.
%
% push: copies every ResultGeneratedData/RInput/ folder under
%       anova_RmBiasTMBase_Adaptation6_30/ and
%       RefBaseForSensisitivity/anova_RmBiasTMBase_RefBase-44_-5/
%       (overwrites the mirror copy; the mirror is a working copy only).
% pull: for each outcome in OUTCOMES (cell array, e.g. {'emgnorm',
%       'coef_lowvif_x1react'}), copies the mirror's ResultGeneratedData/ROutput/
%       back to the server. An existing server ROutput/ is first renamed to
%       ROutput_backup_<timestamp>/ (nothing is deleted).
%
% In the portable layout MATLAB and R share one local folder, so this
% function does nothing.

    p = emgAnalysis.io.getPaths();
    if ~strcmp(p.layout, 'legacy')
        fprintf('syncForR: portable layout, nothing to copy.\n');
        return
    end
    normDir   = ['NormBy' char(emgAnalysis.emgNormMethod.TMFast)];
    serverNorm = fullfile(p.resRoot, normDir);
    mirror     = p.rLocalMirror;
    adaptSub   = 'anova_RmBiasTMBase_Adaptation6_30';
    refSub     = fullfile('RefBaseForSensisitivity', 'anova_RmBiasTMBase_RefBase-44_-5');

    switch lower(direction)
        case 'push'
            n = 0;
            for sub = {adaptSub, refSub}
                rinDirs = dir(fullfile(serverNorm, sub{1}, '**', 'RInput'));
                rinDirs = unique({rinDirs([rinDirs.isdir]).folder});
                for d = 1:numel(rinDirs)
                    src = rinDirs{d};
                    if ~endsWith(src, [filesep 'RInput']), continue; end
                    dst = fullfile(mirror, src(numel(serverNorm)+2:end));
                    if ~isfolder(dst), mkdir(dst); end
                    copyfile(fullfile(src, '*'), dst);
                    n = n + 1;
                end
            end
            fprintf('syncForR push: copied %d RInput folder(s) from %s to %s\n', n, serverNorm, mirror);
        case 'pull'
            if nargin < 2 || isempty(outcomes)
                error('syncForR: give the outcomes to pull back, e.g. {''emgnorm''}.');
            end
            stamp = char(datetime('now', 'Format', 'yyyyMMdd_HHmmss'));
            for o = cellstr(outcomes)
                rel = fullfile(adaptSub, outcomeSubdir(o{1}), 'ResultGeneratedData', 'ROutput');
                src = fullfile(mirror, rel);
                dst = fullfile(serverNorm, rel);
                if ~isfolder(src)
                    warning('syncForR:noOutput', 'No R output to pull for %s (%s).', o{1}, src);
                    continue
                end
                if isfolder(dst)
                    movefile(dst, [dst '_backup_' stamp]);
                end
                copyfile(src, dst);
                fprintf('syncForR pull: %s -> %s\n', src, dst);
            end
        otherwise
            error('syncForR: direction must be ''push'' or ''pull''.');
    end
end

function s = outcomeSubdir(outcome)
    % same mapping as resolve_case_paths() in Step14_logR2wayMixedAnovaOutput.r
    if startsWith(outcome, 'emgnorm')
        s = outcome;
    else
        s = fullfile('regbeta', outcome);
    end
end
