function [intervention] = DetermineProtocol(subjectID, visitNum)

%Use the inputted subjectID and visitnum values to determine whether the protocol had intervention or not
%
    % Arguments:
    %    - subjectID: string of the subject ID, e.g., 'AUF01'
    %    - visitnum: integer of the visit number, e.g., 'V01'; must be 1-3
    %    for AUC and MAU, and 2-4 for AUF
    % Returns:
    %    - intervention: returns boolean value

if contains(subjectID, {'AUC','MAU'})
    if visitNum == 1 || visitNum == 3
        intervention = false;
    elseif visitNum == 2
        intervention = true;
    end
elseif contains(subjectID, {'AUF'})
    if visitNum == 2 || visitNum == 4
        intervention = false;
    elseif visitNum == 3
        intervention = true;
    else
        error(['AUF visit ' num2str(visitNum) ' does not have EMG. Check visit number.'])
    end
else
    error('Study name not recognized.')
end