function p = getPaths(reload)
% GETPATHS  Single source of truth for every input/output location.
%
%   p = emgAnalysis.io.getPaths()        returns the (cached) path struct
%   p = emgAnalysis.io.getPaths(true)    re-reads config/paths.json
%
% Settings come from <repo>/config/paths.json (copy it from
% config/paths.template.json). If the file is missing, the "legacy" layout
% is used, which reproduces the original lab-server paths.
%
% Two layouts are supported:
%   legacy   - the lab server tree, i.e. the paths the original code used:
%              <server>/Shuqi/YANirsAutomaticityStudy/OAvsYAResults/
%                  Group_21YA_21OA/EMG/EMGV5_norm_reg_fixedBadPerson/...
%              Reads and writes happen in place on the server. R reads and
%              writes a local mirror (rLocalMirror); see emgAnalysis.io.syncForR.
%   portable - a downloaded copy of the data repository (see README.md).
%              Inputs are read from dataRoot and never modified. Everything
%              the code writes goes to outputRoot (default <repo>/results).
%              emgAnalysis.io.resolveRead falls back from outputRoot to
%              dataRoot for files that were not (re)generated locally.
%
% Returned fields:
%   layout        'legacy' | 'portable'
%   repoRoot      root of this repository
%   resRoot       root that contains NormByTMFast/ (WRITE root for results)
%   inRoot        root that contains NormByTMFast/ (READ fallback root)
%   dataRoot      portable: the data repository root; legacy: = inRoot
%   rRoot         NormByTMFast-level folder R reads from / writes to
%   rLocalMirror  legacy only: local copy of NormByTMFast used by R
%   labToolsRoot  location of labTools
%   rscript       Rscript executable
%   serverRoot    lab server mount (X:, Z:, /Volumes/Research, ...), also used
%                 by setupDataPath
%   yaStudyRoot / oaStudyRoot   legacy only: study roots on the server
%
% See also: emgAnalysis.io.resolveRead, emgAnalysis.io.groupParamsFile,
%   emgAnalysis.io.rawExpFile, emgAnalysis.io.demographicsFile

    if nargin < 1, reload = false; end
    repoRoot = fileparts(fileparts(fileparts(mfilename('fullpath'))));
    cfgFile  = fullfile(repoRoot, 'config', 'paths.json');
    key      = cacheKey(cfgFile);
    if ~reload && isappdata(0, 'emgAnalysis_paths')
        % appdata survives "clear all" inside the step scripts. The cache is
        % rebuilt automatically whenever this file or config/paths.json
        % changes, so editing the server drive below takes effect at once.
        p = getappdata(0, 'emgAnalysis_paths');
        if isfield(p, 'cacheKey') && isequal(p.cacheKey, key)
            return
        end
    end

    cfg = struct();
    if isfile(cfgFile)
        cfg = jsondecode(fileread(cfgFile));
    end

    p = struct();
    p.repoRoot     = repoRoot;
    p.configFile   = cfgFile;
    p.layout       = lower(getField(cfg, 'layout', 'legacy'));
    p.labToolsRoot = getField(cfg, 'labToolsRoot', '');
    p.rscript      = getField(cfg, 'rscript', 'Rscript');

    % ---- Lab server mount: EDIT HERE for your machine --------------------
    % (or set "legacyServerRoot" in config/paths.json, which takes priority)
    windowsServer = 'X:';                 % e.g. 'X:' or 'Z:'
    macServer     = '/Volumes/Research';
    % -----------------------------------------------------------------------
    if ispc, defaultServer = windowsServer; else, defaultServer = macServer; end
    p.serverRoot = regexprep(getField(cfg, 'legacyServerRoot', defaultServer), '(?<=.)[\\/]+$', ''); % drop trailing slash

    switch p.layout
        case 'legacy'
            server = p.serverRoot;
            p.yaStudyRoot = fullfile(server, 'Shuqi', 'YANirsAutomaticityStudy');
            p.oaStudyRoot = fullfile(server, 'Shuqi', 'NirsAutomaticityStudy');
            p.resRoot  = fullfile(p.yaStudyRoot, 'OAvsYAResults', 'Group_21YA_21OA', ...
                'EMG', emgAnalysis.emgConsts.resVersion);
            p.inRoot   = p.resRoot;
            p.dataRoot = p.resRoot;
            p.rLocalMirror = getField(cfg, 'rLocalMirror', '');
            if isempty(p.rLocalMirror)
                % R cannot read reliably from the server: it works on a local
                % mirror of <resRoot>/NormByTMFast (see emgAnalysis.io.syncForR)
                p.rLocalMirror = fullfile(char(java.lang.System.getProperty('user.home')), ...
                    'Downloads', 'EMGV5local');
            end
            p.rRoot = p.rLocalMirror;
        case 'portable'
            p.dataRoot = normRoot(getField(cfg, 'dataRoot', ''));
            if isempty(p.dataRoot) || ~isfolder(p.dataRoot)
                error('emgAnalysis:io:noDataRoot', ...
                    ['layout is "portable" but dataRoot is empty or does not exist: "%s".\n' ...
                     'Set dataRoot in %s to the downloaded data repository.'], p.dataRoot, cfgFile);
            end
            outRoot = getField(cfg, 'outputRoot', '');
            if isempty(outRoot)
                outRoot = fullfile(repoRoot, 'results');
            end
            outRoot    = normRoot(outRoot);
            p.resRoot  = outRoot;
            p.inRoot   = p.dataRoot;
            p.yaStudyRoot = '';
            p.oaStudyRoot = '';
            p.rLocalMirror = '';
            p.rRoot = fullfile(outRoot, ['NormBy' char(emgAnalysis.emgNormMethod.TMFast)]);
        otherwise
            error('emgAnalysis:io:badLayout', ...
                'Unknown layout "%s" in %s. Use "legacy" or "portable".', p.layout, cfgFile);
    end

    p.cacheKey = key;
    setappdata(0, 'emgAnalysis_paths', p);
end

function k = cacheKey(cfgFile)
% Modification stamps of this file and of config/paths.json: the cached
% struct is reused only while both are unchanged.
    me = dir([mfilename('fullpath') '.m']);
    k  = {me.datenum, me.bytes};
    c  = dir(cfgFile);
    if isempty(c), k(end+1:end+2) = {[], []}; else, k(end+1:end+2) = {c.datenum, c.bytes}; end
end

function v = getField(s, name, default)
    if isfield(s, name) && ~isempty(s.(name))
        v = s.(name);
    else
        v = default;
    end
end

function r = normRoot(r)
% Use this platform's file separator and drop any trailing separator, so a
% root written as C:/data or C:\data\ in paths.json matches the paths the
% step scripts build with filesep (emgAnalysis.io.resolveRead compares
% prefixes).
    r = char(r);
    if isempty(r), return; end
    r = strrep(strrep(r, '/', filesep), '\', filesep);
    while numel(r) > 1 && r(end) == filesep && ~(ispc && numel(r) == 3 && r(2) == ':')
        r(end) = [];
    end
end
