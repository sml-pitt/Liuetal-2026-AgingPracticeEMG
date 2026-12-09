classdef obsolete_nirsVersion
    %static class used to eaesily propgate the same version across different files using 1 centralized definition
    properties(Constant)
%         v = 'NIRSV5'; 
        v = 'NIRSV6'; %reprocess using toolbox up to date till 6/26/2025 6:38pm, 
        %updated bad task handling in gait speed to correctly select proper sections of walking and avoid errors when people walked during standing or stood during walking
        %toolbox modifications: updated flat channel handling to take nan out before filtfilt in
        %resample, then put nan back in the original place
    end
end