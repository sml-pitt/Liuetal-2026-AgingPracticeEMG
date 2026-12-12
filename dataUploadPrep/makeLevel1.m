function outFile = makeLevel1(outRoot)
% MAKELEVEL1  Build the lightweight Level 1 data file for the data repository.
%
%   outFile = emgAnalysis.dataUpload.makeLevel1()
%   outFile = emgAnalysis.dataUpload.makeLevel1(outRoot)
%
% Level 1 reproducibility = start from the EMG data normalized to TMFast
% (% units) with bad muscles removed, i.e. the Step5_1 output
%   NormByTMFast/biasedData/groupAdaptData_RmdBadMs_threeSD_basedOnNorm.mat
% and re-run Step6 onward (regression betas -> R input -> R -> Level 2).
%
% The full file (2.5 GB) is reduced by
%   1.1) keeping only the strides of OGBase, TMSlow, TMFast, TMBase and
%        Adaptation (by trial number, metaData.trialsInCondition),
%   1.2) dropping every med<Muscle>* parameter (Muscle from
%        emgAnalysis.emgConsts.commonMuscles),
%   1.3) dropping the Practice session.
%
% Output mirrors the analysis tree (usable as portable "dataRoot"):
%   <outRoot>/NormByTMFast/biasedData/groupAdaptData_RmdBadMs_threeSD_basedOnNorm.mat
% Default outRoot: <server>/.../NormByTMFast/dataForUpload. Run with the
% legacy layout (reads the lab server file). Never overwrites.
%
% See also: emgAnalysis.dataUpload.makeLevel2, emgAnalysis.dataUpload.slimMatFile

    p = emgAnalysis.io.getPaths();
    if nargin < 1 || isempty(outRoot)
        outRoot = fullfile(p.inRoot, 'NormByTMFast', 'dataForUpload');
    end

    normMtd = emgAnalysis.emgNormMethod.TMFast;
    badMs   = emgAnalysis.rmOutlierMtd.threeSD;
    rel     = fullfile(['NormBy' char(normMtd)], 'biasedData', ...
                ['groupAdaptData_RmdBadMs_' char(badMs) '_basedOnNorm.mat']);
    inFile  = fullfile(p.inRoot, rel);
    outFile = fullfile(outRoot, rel);

    reMed = ['^med(' strjoin(emgAnalysis.emgConsts.commonMuscles, '|') ')'];
    labelsToDrop = @(lab) ~cellfun(@isempty, regexp(lab, reMed, 'once'));

    emgAnalysis.dataUpload.slimMatFile(inFile, outFile, {'Pre','Post'}, ...
        {'OGBase','TMSlow','TMFast','TMBase','Adaptation'}, labelsToDrop);
end
