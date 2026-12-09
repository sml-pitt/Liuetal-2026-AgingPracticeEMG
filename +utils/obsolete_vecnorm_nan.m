function n = obsolete_vecnorm_nan(v,p)
    % obsolete_vecnorm_nan - Vector norm ignoring NaN values
    %
    % Input: 
    %   - v: the vector to compute norm from
    %   - p: integer, optional, the L-n norm, default 2 = Euclidean norm. 
    
    if nargin < 2 || isempty(p)
        p = 2; % Default Euclidean norm
    end

    % Replace NaNs with 0 for computation
    v_no_nan = v;
    v_no_nan(isnan(v_no_nan)) = 0;

    % Count non-NaN elements for p=0 case
    if p == 0
        n = sum(~isnan(A), dim);
    elseif isinf(p)
        n = max(abs(v_no_nan));
    else
        n = sum(abs(v_no_nan).^p).^(1/p);
    end
end
