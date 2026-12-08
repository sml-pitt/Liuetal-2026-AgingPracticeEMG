function f = resolveRead(f)
% RESOLVEREAD  Return the path a file should be READ from.
%
%   f = emgAnalysis.io.resolveRead(f)
%
% f is a path built under the write root (getPaths().resRoot). If that file
% exists it is returned unchanged (e.g. it was regenerated locally). If not,
% and the same relative path exists under the read root
% (getPaths().inRoot = the downloaded data repository), that path is
% returned instead. In the legacy layout both roots are the same, so f is
% returned unchanged.
%
% See also: emgAnalysis.io.getPaths

    p = emgAnalysis.io.getPaths();
    f = char(f);
    if isfile(f) || isfile([f '.mat']) || strcmp(p.resRoot, p.inRoot)
        return
    end
    root = [p.resRoot filesep];
    f = strrep(f, [filesep filesep], filesep);
    if strncmp(f, root, numel(root))
        alt = fullfile(p.inRoot, f(numel(root)+1:end));
        if isfile(alt) || isfile([alt '.mat'])
            f = alt;
        end
    end
end
