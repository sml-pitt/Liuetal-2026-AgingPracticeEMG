function f = demographicsFile()
% DEMOGRAPHICSFILE  Path of the participant demographics table used for Table 1.
%
% legacy  : <resRoot>/Demographics/demographics.mat (on the lab server)
% portable: <dataRoot>/Demographics/demographics.mat
%
% The file is produced once, by the authors, from an internal spreadsheet and
% the kinematic data of the companion study (see README.md, "Table 1").

    p = emgAnalysis.io.getPaths();
    f = fullfile(p.inRoot, 'Demographics', 'demographics.mat');
end
