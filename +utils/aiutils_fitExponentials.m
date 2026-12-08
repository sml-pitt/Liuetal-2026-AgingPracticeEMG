function [singleParams, doubleParams, fitInfo] = aiutils_fitExponentials(t, y)
%FITEXPONENTIALS  Fit single- and double-exponential models to a time series.
%
%   [singleParams, doubleParams, fitInfo] = fitExponentials(t, y)
%   note that the double params model has no gaurantee which component
%   (fast or slow) will be in a1,b1 and tau1. The caller should check and
%   decide accordingly (See @utils.CalcStrides2SS_AltMtd)
%
%   Both models are written in the canonical "rate constants positive" form:
%       single:  y = a*exp(-b*x) + c            (b > 0)
%       double:  y = a1*exp(-b1*x) + a2*exp(-b2*x) + c   (b1, b2 > 0)
%   The sign of the amplitudes (a, a1, a2) carries the direction:
%       decreasing series  -> amplitudes positive  (decay toward asymptote c)
%       growing  series   -> amplitudes negative  (rise toward asymptote c)
%
%   Direction is decided BEFORE fitting by comparing:
%       startVal = mean of first 5 samples
%       endVal   = mean of the 40 samples that precede the very last 5
%
%   Requires the Curve Fitting Toolbox (for `fit`). If you don't have it,
%   swap the two `fit(...)` blocks for `lsqcurvefit` calls — the model
%   strings and start points carry over directly.

    % -------- shape & sanity checks -----------------------------------------
    t = t(:);
    y = y(:);
    N = numel(y);
    if numel(t) ~= N
        error('t and y must have the same length.');
    end
    if N < 50
        error(['Need at least 50 samples: 5 at the start + 40 in the ' ...
               'end window + 5 at the very end. Got %d.'], N);
    end

    % -------- 1. classify direction -----------------------------------------
    startVal = mean(y(1:5));
    endVal   = mean(y(end-44:end-5));   % 40 points, skipping the last 5
    isGrowing = endVal > startVal;
    if isGrowing
        direction = "growing";
    else
        direction = "decreasing";
    end

    % -------- 2. initial guesses -------------------------------------------
    tSpan  = t(end) - t(1);
    bGuess = 3 / tSpan;                 % so the process completes ~3 tau over t
    cGuess = endVal;                    % asymptote is the late-time level
    aGuess = startVal - endVal;         % signed amplitude: + if decreasing, - if growing

    % -------- 3. single-exponential fit ------------------------------------
    ftSingle = fittype('a*exp(-b*x) + c', ...
                       'independent', 'x', ...
                       'coefficients', {'a', 'b', 'c'});
    optS = fitoptions(ftSingle);
    optS.StartPoint = [aGuess, bGuess, cGuess];
    optS.Lower = [-Inf, 0,  -Inf];      % keep rate constant positive
    optS.Upper = [ Inf, Inf, Inf];
    if isGrowing
        optS.Upper(1) = 0;              % force amplitude <= 0
    else
        optS.Lower(1) = 0;              % force amplitude >= 0
    end

    [fS, gofS] = fit(t, y, ftSingle, optS);
    singleParams = struct('a', fS.a, 'b', fS.b, 'c', fS.c, ...
                          'tau', 1/fS.b, ...
                          'r2', gofS.rsquare, ...
                          'r2_adj', gofS.adjrsquare);

    % -------- 4. double-exponential fit ------------------------------------
    ftDouble = fittype('a1*exp(-b1*x) + a2*exp(-b2*x) + c', ...
                       'independent', 'x', ...
                       'coefficients', {'a1', 'b1', 'a2', 'b2', 'c'});
    optD = fitoptions(ftDouble);
    % split amplitude in half, give the two components different rates so the
    % solver doesn't collapse them into the same exponential
    optD.StartPoint = [aGuess/2, bGuess*3, aGuess/2, bGuess*0.3, cGuess];
    %make the rate1 has bigger tau (slow component first) then fast rate
    %2nd. This is not enough, the fitted output might still have slow/fast
    %swapped, leave it to the caller to fix it.  (See @utils.CalcStrides2SS_AltMtd)

    optD.Lower = [-Inf, 0,  -Inf, 0,  -Inf];
    optD.Upper = [ Inf, Inf,  Inf, Inf, Inf];
    if isGrowing
        optD.Upper(1) = 0;
        optD.Upper(3) = 0;
    else
        optD.Lower(1) = 0;
        optD.Lower(3) = 0;
    end

    [fD, gofD] = fit(t, y, ftDouble, optD);

    doubleParams = struct('a1', fD.a1, 'b1', fD.b1, ...
                          'a2', fD.a2, 'b2', fD.b2, ...
                          'c',  fD.c, ...
                          'tau1', 1/fD.b1, 'tau2', 1/fD.b2, ...
                          'r2', gofD.rsquare, ...
                          'r2_adj', gofD.adjrsquare);

    % -------- 5. bundle diagnostics ----------------------------------------
    fitInfo = struct( ...
        'direction',  direction, ...
        'startVal',   startVal, ...
        'endVal',     endVal, ...
        'gofSingle',  gofS, ...
        'gofDouble',  gofD, ...
        'fitSingle',  fS, ...
        'fitDouble',  fD);
end
