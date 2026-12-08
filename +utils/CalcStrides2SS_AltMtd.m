function [stirdes2SS1SD,strides2SSIQR,strides2SS2ExpMdlFast,strides2SS2ExpMdlSlow, ...
        r2s, strides2SS1ExpMdl, r2s_single] = CalcStrides2SS_AltMtd(adaptBlockData, ...
        steadyNumPts, params, nParams, plotFit)
    %Explore 4 other ways to compute stride to steady states or adaptation
    %rate: 1) 4 bins with 4/5 strides within each bin that are within +-1
    %SD of the steady state value (Tyrell 2014, cited in Reisman 2022).
    %rate: 2) strides where 4/5 are within the IQR of steady states% Thompson & Reisman 2022's methods
    %2) double exponential fit with a slow and fast rate %Jacobsen 2023 and Mawase 2013
    %3) single exponential fit %exploration, Jacobsen showed double exp is better.
    %So later can compare the results against Carly's methods (CalcStrides2SS)
    %or average of the first 30
    %
    %[OUTPUT]
    %   - the adaptation rate fitted by the 4 methods. all returned values
    %   are in 1x nparams (row vector)  
    %
    %[INPUT]
    %   - adaptBlockData: 2D array of strides x n params
    %   - params: cell array of 1xnparams, only used for display in figures what
    %       parameters were being plotted

    rng(2025); %reset seeds for reproducibility (rand initialize model fitting parameters).

    if isempty(steadyNumPts)
        steadyNumPts = 40;
    end

    if nargin < 5 || isempty(plotFit) 
        plotFit = false;%default false
    end

    %1) Tyrell 2014,  Christine M. Tyrell, Erin Helm, and Darcy S. Reisman
    % Journal of Neurophysiology 2014 112:2, 480-489 10.1152/jn.00486.2013
    stirdes2SS1SD = nan(1,nParams);
    for i = 1:nParams
        [stirdes2SS1SD(i), ~, ~] = computeAdaptRateTyrell(adaptBlockData(:,i),steadyNumPts);
    end
    %2) Thompson & Reisman 2022's methods 
    % (Ref: Thompson ED, Reisman DS. Split-Belt Adaptation and Savings in People With Parkinson Disease. 
    % J Neurol Phys Ther. 2022 Oct 1;46(4):293-301. doi: 10.1097/NPT.0000000000000411. 
    % Epub 2022 Aug 17. PMID: 35980730; PMCID: PMC9529810.)
    strides2SSIQR = nan(1,nParams);
    [iqrRange] = prctile(adaptBlockData((end-5)-steadyNumPts+1:(end-5),:),[25 75],1); %get 25-75 percentile per column (per param)
    idxInIQR = adaptBlockData >= iqrRange(1,:) & adaptBlockData <= iqrRange(2,:); %find per column, rows that are within the IQR for each column
    %now find 1st occurance of 4/5 1s (equivalent to running
    %average of the logical array >= 0.8), nan is safe here bc
    %nan would have returned false (not within IQR window)
    [bined,~] = bin_dataV1(idxInIQR,5);
    for i = 1:nParams
        strideWt4InIQR = find(bined(:,i) >= 0.8,1);%find the 1st occurance that's >= 0.8
        if any(strideWt4InIQR)%if exists, populate, if not leave it as nan
            strides2SSIQR(i) = strideWt4InIQR; 
        end
    end

    %3) now also fit a double or single exponential model to get the rate.
    if plotFit
        figure('units','normalized','outerposition',[0 0 1 0.5]);
    end
    fittedParams = nan(nParams,5); %params (SLA, etc) x 4 (5 parameter model A*exp(-t/tau) + B*exp(-t/tau2) + C)
    fittedParams_single = nan(nParams,3); %params (SLA, etc) x 2 (2 parameter model: A*exp(-t/tau) + C, single exponential)
    r2s = nan(1,nParams); %1 (Rsquared of the double exp fit) x params (SLA, etc)
    r2s_single = nan(1,nParams); %1 (Rsquared of the single exp fit) x params (SLA, etc)
    for i = 1:nParams
        %remove nan from the y first? 
        cury = adaptBlockData(:,i);
        cury = cury(~isnan(cury));
        t = 1:length(cury);
    
        [singleParams, doubleParams, fitInfo] = utils.aiutils_fitExponentials(t, cury);
        fittedParams_single(i,:) = [singleParams.a, singleParams.tau, singleParams.c];
        r2s_single(i) = singleParams.r2_adj;

        % Conventionally order components so the slower one is #1
        if doubleParams.tau1 > doubleParams.tau2 %slower is in pos1, good
            fittedParams(i,:) = [doubleParams.a1, doubleParams.tau1, ...
            doubleParams.a2, doubleParams.tau2, doubleParams.c];
        else
            %slower1 in pos2 (tau2 is bigger) swap location, make sure
            %fittedParam always have col2 as slow col4 ad fast
            fittedParams(i,:) = [doubleParams.a2, doubleParams.tau2, ...
                doubleParams.a1, doubleParams.tau1, doubleParams.c];
        end

        
        r2s(i) = doubleParams.r2_adj;
        
%         %Prev version without using curvefitting 
%         %define the double exponential fcn (4 parameters, theta1-4
%         %passed in as a vector), theta(2) and (4) are the rates
%         F = @(theta,strides) theta(1)*exp(-strides/theta(2)) + theta(3)*exp(-strides/theta(4)); 
%         Fsingle = @(theta,strides) theta(1)*exp(-strides/theta(2)); 
% %         theta0 = [-0.2,10,-0.2,100]; %from Jacobsen 2023
%         theta0 = randn(1,4);
%         theta0([2,4])=abs(theta0([2,4])); %rate has to be positive (tau)
%         if theta0(2) < theta0(4) %i want slow to be column 2, so should have a larger tau, if smaller, swap
%             tmp = theta0(4);
%             theta0(4) = theta0(2);
%             theta0(2) = tmp; %make theta0(2) bigger
%         end
%         theta0_single = theta0(1:2); %take the first 2 as initial state for the single exp model
%     %                     positive and should also force r1 to be slower
%     %                     (smaller) than r2. The fitted time constant remains
%     %                     similar (for param 1 and 4, the only one with positive r2) 
%     %                     using the Jacobsen initialization vs a randn
%         %this was constrained to fit a growing exponential only (-exp(-x))
%         lb = [-1,0,-1,0]; %theta >= lb, from Jacobsen 2023
%         ub = [0,10000,0,900]; %theta <= lb, from Jacobsen 2023, changed the tau fast (col4) to be bounded within 1000 (adapt is 900, assume fast should be done within session)
% 
%         [fittedParams(i,:), resnorm] = lsqcurvefit(F, theta0, t , cury',lb,ub); %fit per column
%         r2s(i) = 1-resnorm./sum((cury - nanmean(cury)).^2);
% 
%         [fittedParams_single(i,:), resnorm_sgl] = lsqcurvefit(Fsingle, theta0_single, t , cury',lb,[0, 900]); %set upper bound to 900 (tau has to be within session)
%         r2s_single(i) = 1-resnorm_sgl./sum((cury - nanmean(cury)).^2);
        
        if plotFit
            subplot(ceil(nParams/3),3,i)
            plot(t,cury,'ko')
            title('Data points')
            hold on
            plot(t, fitInfo.fitDouble(t), '-r', 'LineWidth', 2);
            plot(t, fitInfo.fitSingle(t), '-b', 'LineWidth', 1);
            %prev version
            % plot(t, F(fittedParams(i,:),t), '-r', 'LineWidth', 2);
            % plot(t, Fsingle(fittedParams_single(i,:),t), '-b', 'LineWidth', 1);
            title(sprintf('%s R^2dbt=%.2f R^2Single=%.2f',params{i},r2s(i),r2s_single(i)));
            legend('data', 'double exp', 'single exp');
            hold off
        end
    end
    %what I really want to save is the fast rate (the bigger
    %tau, the other one is very small and very slow, e.g., may
    %be < 1)
    strides2SS2ExpMdlFast = fittedParams(:,4)'; %column 4 is the fast time constant.
    strides2SS2ExpMdlSlow = fittedParams(:,2)'; %column 2 is the slow time constant.
    strides2SS1ExpMdl = fittedParams_single(:,2)'; %column 2 is the tau
end

function [adaptRate, finalValue, plateau] = computeAdaptRateTyrell(data,steadyNumPts)
    %COMPUTEADAPTATION  Rate, final value, and plateau of an adaptation curve.
    %
    %   [adaptRate, finalValue, plateau] = COMPUTEADAPTATION(data)
    %
    %   INPUT
    %     data              N x 1 double, stride-by-stride symmetry time series.
    %     steadyNumPts      double, number of strides to include in calculating
    %                       final steady state value (typically 40, will by default exclude the
    %                       very last 5)
    %
    %   OUTPUTS
    %     adaptRate  Rate of adaptation, expressed as a PERCENTAGE of total
    %                practice strides.
    %                   0   if first bin does not differ statistically from
    %                       the finalValue strides (P > 0.05).
    %                   NaN if first and last bin differed but could not find 
    %                       consistently 4 bins with 4/5 strides within each
    %                       bin within +-1SD of final value. (even till end not
    %                       fully stablized into plateau yet)
    %     finalValue nanmean of the last 40 strides preceding the last 5
    %                (i.e. strides N-44 ... N-5).
    %     plateau    Mean of the 20 strides that make up the four consecutive
    %                qualifying bins. Equals finalValue when adaptRate = 0,
    %                NaN if no plateau is identified ((even till end not
    %                       fully stablized into the final value yet, see adaptRate above)
    %
    %   ALGORITHM (reference: % 1) Christine M. Tyrell, Erin Helm, and Darcy S. Reisman
    % Journal of Neurophysiology 2014 112:2, 480-489 10.1152/jn.00486.2013)
    %     1. finalValue = nanmean of last 40 strides preceding the last 5.
    %     2. Compare the first bin (strides 1..5) to the 40 finalValue strides
    %        with a two-sample t-test. If P > 0.05, return adaptRate = 0.
    %     3. Otherwise, walk forward through non-overlapping 5-stride bins.
    %        A bin "qualifies" if >= 4 of its 5 strides lie within
    %        finalValue +/- 1*SD(finalValue strides). The plateau is the
    %        first run of 4 consecutive qualifying bins.
    %     4. adaptRate = 100 * (strides before plateau) / N.

    % ---- input checks -------------------------------------------------
    data = data(:);                       % force column
    N    = numel(data);
    if N < 45
        error('computeAdaptation:tooShort', ...
              'Data must contain at least 45 strides (40 + 5).');
    end

    % ---- 1. finalValue ------------------------------------------------
    finalStrides = data((end-5)-steadyNumPts+1:(end-5));                  % 40 strides
    finalValue   = mean(finalStrides, 'omitnan');
    finalSD      = std( finalStrides, 'omitnan');

    % ---- 2. first-bin vs finalValue t-test ----------------------------
    firstBin = data(1:5);

    % Strip NaNs so ttest2 behaves predictably across MATLAB versions.
    a = firstBin(    ~isnan(firstBin));
    b = finalStrides(~isnan(finalStrides));

    if numel(a) < 2 || numel(b) < 2
        p = NaN;
    else
        [~, p] = ttest2(a, b);
    end

    if isnan(p) || p > utils.autoStudyConst.alpha_val %study wide alpha (typically 0.05)
        %init vs final no difference, set rate = 0
        adaptRate = 0;
        plateau   = finalValue;
        return;
    end

    % ---- 3. sweep bins for plateau ------------------------------------
    %find the first bin where 4 continuous bins would have 4/5 strides
    %within a bin within +- SD of final value
    numBins         = floor(N/5);
    consecutive     = 0;
    plateauStartBin = -1;
    iEnd            = numBins;
    plateauFound    = false;

    lo = finalValue - finalSD;
    hi = finalValue + finalSD;

    for i = 1:numBins
        bin      = data((i-1)*5 + (1:5));
        nInRange = sum(bin >= lo & bin <= hi);        % NaNs auto-fail

        if nInRange >= 4
            consecutive = consecutive + 1;
            if consecutive == 1
                plateauStartBin = i;
            end
            if consecutive == 4
                plateauFound = true;
                iEnd         = i;
                break;
            end
        else
            consecutive     = 0;
            plateauStartBin = -1;
        end
    end

    % ---- 4. outputs ---------------------------------------------------
    if plateauFound
        adaptRate = (plateauStartBin - 1)*5 + 1;
        lastStride  = iEnd*5;                          % end of 4th bin
        plateau     = mean(data(adaptRate:lastStride), 'omitnan');
    else
        adaptRate = NaN; 
        plateau   = NaN;
    end
end