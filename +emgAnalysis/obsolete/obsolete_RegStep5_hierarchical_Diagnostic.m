%% MINIMAL REQUIRED DIAGNOSTICS
% Only the checks that could invalidate your conclusions.
% Run after Stage 1 betas are extracted, before interpreting Stage 2.

%% ========== CHECK 1: COLLINEARITY (Stage 1) ==========
% THREAT: If Reactive-Contextual correlation is too high, beta decomposition is
% meaningless regardless of statistical significance.
% ACTION: Flag muscles where ridge cannot stabilize the decomposition.

fprintf('=== CHECK 1: Collinearity ===\n');
fprintf('%-8s %-10s %-12s %-10s\n', 'Muscle', 'Med VIF', 'Med lambda', 'Status');
fprintf('%s\n', repmat('-', 1, 44));
muscles_flagged_collinear = false(nMuscles, 1);
for m = 1:nMuscles
    med_vif = median(all_vif(:,:,m), 'all','omitnan');
    med_lam = median(all_lambda(:,:,m), 'all','omitnan');

    % Check beta stability: range relative to median
    b1_range = range(all_betas_Reactive(:,:,m), 'all');
    b1_med   = median(abs(all_betas_Reactive(:,:,m)), 'all','omitnan');
    b2_range = range(all_betas_Contextual(:,:,m), 'all');
    b2_med   = median(abs(all_betas_Contextual(:,:,m)), 'all','omitnan');

    % Flag if betas are unstable (range >> median) despite ridge
    unstable = (b1_med > eps && b1_range/b1_med > 10) || ...
               (b2_med > eps && b2_range/b2_med > 10);

    if med_vif > 10 || unstable
        status = 'FLAGGED';
        muscles_flagged_collinear(m) = true;
    elseif med_vif > 5
        status = 'CAUTION';
    else
        status = 'OK';
    end

    fprintf('%-8d %-10.1f %-12.4f %-10s\n', m, med_vif, med_lam, status);
end

if any(muscles_flagged_collinear)
    fprintf('\n** %d muscle(s) flagged: Reactive/Contextual decomposition unreliable. **\n', ...
        sum(muscles_flagged_collinear));
    fprintf('   Interpret these muscles'' separate Reactive/Contextual betas with caution.\n');
    fprintf('   Consider reporting total explained variance instead.\n');
else
    fprintf('\nAll muscles passed collinearity check.\n');
end

%% ========== CHECK 2: DIFFERENTIAL REGULARIZATION (Stage 1 -> Stage 2) ==========
% THREAT: If ridge shrinks betas more in one Group x Visit cell,
% Stage 2 interaction is confounded with differential shrinkage.
% ACTION: Verify lambda is comparable across cells.

fprintf('\n=== CHECK 2: Differential Regularization ===\n');
fprintf('%-8s ', 'Muscle');
fprintf('G%dV%d    ', [1 1; 1 2; 2 1; 2 2]');
fprintf('  Ratio   Status\n');
fprintf('%s\n', repmat('-', 1, 72));
muscles_flagged_shrinkage = false(nMuscles, 1);
for m = 1:nMuscles
    cell_lam = zeros(2,2);
    for g = 1:2
        for v = 1:2
            cell_lam(g,v) = median(all_lambda(group==g, v, m),'omitnan');
        end
    end
    lam_ratio = max(cell_lam(:)) / max(min(cell_lam(:)), 1e-6);

    if lam_ratio > 100
        status = 'FLAGGED';
        muscles_flagged_shrinkage(m) = true;
    elseif lam_ratio > 10
        status = 'CAUTION';
    else
        status = 'OK';
    end

    fprintf('%-8d ', m);
    fprintf('%-9.2f', cell_lam(1,1), cell_lam(1,2), cell_lam(2,1), cell_lam(2,2));
    fprintf('  %-7.1f  %s\n', lam_ratio, status);
end

if any(muscles_flagged_shrinkage)
    fprintf('\n** %d muscle(s) flagged: lambda differs >100x across cells. **\n', ...
        sum(muscles_flagged_shrinkage));
    fprintf('   Interaction estimates may reflect differential shrinkage,\n');
    fprintf('   not true recruitment differences.\n');
else
    fprintf('\nRegularization balanced across conditions.\n');
end

%% ========== CHECK 3: STAGE 2 VARIANCE BALANCE ==========
%TODO: this is like checking for homoscedasticity
% THREAT: Extreme variance imbalance weakens permutation test validity.
%This checks for variance of each cell (age and visit combinations), max(var)/min(var)
% ACTION: Quick check; only worry if ratio > 4:1.

fprintf('\n=== CHECK 3: Stage 2 Variance Balance ===\n');
fprintf('          %-16s %-7s %-10s %-10s %-10s\n', 'Muscle', 'VarRatio', 'MaxCellGrp','MaxCellVisit', 'Status');
fprintf('%s\n', repmat('-', 1, 40));
muscles_flagged_var = false(nMuscles, 1);
for m = 1:nMuscles
    cell_var = nan(2,2,2);
    cell_count = nan(2,2,2);
    for g = 1:2
        for v = 1:2
            % check for each regressor
            cell_var(g,v,1) = var(all_betas_Reactive(group==g, v, m),'omitnan');
            cell_var(g,v,2) = var(all_betas_Contextual(group==g, v, m),'omitnan');            
            cell_count(g,v,1) = sum(~isnan(all_betas_Reactive(group==g, v, m)));
            cell_count(g,v,2) = sum(~isnan(all_betas_Contextual(group==g, v, m)));
        end
    end
    for reg = 1:2 %reactive, then contextual
        vr = max(cell_var(:,:,reg),[],'all') / max(min(cell_var(:,:,reg),[],'all'), eps); %to safely handle division by 0 error, if min < eps (machine precision), replace ewith eps
        [~, max_idx] = max(cell_var(:,:,reg),[],'all','linear');
        [mg, mv] = ind2sub([2,2], max_idx);
        if vr > 4
            status = 'CAUTION';
            countdiff = cell_count(:,:,reg) -cell_count(1,1,reg);
            if any(abs(countdiff)>=2,'all')
                status = [status, ' + Unbalanced dif >= 2'];
            elseif any(countdiff,'all')
                status = [status, ' + Unbalanced'];
            end
            muscles_flagged_var(m) = true;
        else
            status = 'OK';
        end
        if reg == 1
            fprintf('Reactive   %-8d %-10s %-10.1f %-10s %-10s %-10s\n', m, char(commonMuscles(m)), vr, grpLabels{mg}, visLabels{mv}, status);
        else
            fprintf('Contextual %-8d %-10s %-10.1f %-10s %-10s %-10s\n', m, char(commonMuscles(m)), vr, grpLabels{mg}, visLabels{mv}, status);
        end
    end
end

%% Check for stage2 equal variance across group for 2way anova
vartestRes = nan(nMuscles,2); %muscles x regressors
for m = 1:nMuscles
    %get data percell.
    curd = [all_betas_Reactive(group==1, 1, m),all_betas_Reactive(group==1, 2, m),...
        all_betas_Reactive(group==2, 1, m),all_betas_Reactive(group==2, 2, m)];
    
    vartestRes(m,1) = vartestn(curd,'TestType','LeveneAbsolute'); %p>0.05 means not reject null (equal variance), aka it's good
    
    %get data percell.
    curd = [all_betas_Contextual(group==1, 1, m),all_betas_Contextual(group==1, 2, m),...
        all_betas_Contextual(group==2, 1, m),all_betas_Contextual(group==2, 2, m)];
    
    vartestRes(m,2) = vartestn(curd,'TestType','LeveneAbsolute'); %p>0.05 means not reject null (equal variance), aka it's good
    close all;
end
vartestRes = array2table(vartestRes,'RowNames',cellstr(commonMuscles),...
    'VariableNames',{'Reactive p','Contextual p'});
vartestRes.rejectReactive = repmat({' '},nMuscles,1);
flagRows = vartestRes.('Reactive p') < 0.05;
vartestRes.rejectReactive(flagRows) = repmat({'Flag'},sum(flagRows),1);
vartestRes.rejectContextual = repmat({' '},nMuscles,1);
flagRows = vartestRes.('Contextual p') < 0.05;
vartestRes.rejectContextual(flagRows) = repmat({'Flag'},sum(flagRows),1);
vartestRes = movevars(vartestRes,'rejectReactive','After','Reactive p')

%% ========== SUMMARY ==========
fprintf('\n==========================================================\n');
fprintf('  DIAGNOSTIC SUMMARY\n');
fprintf('==========================================================\n');
fprintf('\n');
fprintf('  Check 1 (Collinearity):              %d / %d flagged\n', ...
    sum(muscles_flagged_collinear), nMuscles);
fprintf('  Check 2 (Differential regularization):%d / %d flagged\n', ...
    sum(muscles_flagged_shrinkage), nMuscles);
fprintf('  Check 3 (Variance balance):           %d / %d cautioned\n', ...
    sum(muscles_flagged_var), nMuscles);

any_flagged = muscles_flagged_collinear | muscles_flagged_shrinkage;
fprintf('\n  Muscles safe for full interpretation: %d / %d\n', ...
    sum(~any_flagged), nMuscles);
fprintf('       %s',strjoin(cellstr(commonMuscles(find(~any_flagged)))));
fprintf('\n')

if any(any_flagged)
    fprintf('  Muscles requiring caveats: ');
    fprintf(strjoin(cellstr(commonMuscles(find(any_flagged)))));
    fprintf('\n');
end

fprintf('\n  Assumptions NOT requiring testing in this pipeline:\n');
fprintf('    - Stage 1 residual normality (does not affect point estimates)\n');
fprintf('    - Stage 1 residual autocorrelation (does not affect point estimates)\n');
fprintf('    - Stage 1 heteroscedasticity (does not affect point estimates)\n');
fprintf('    - Stage 2 residual normality (permutation test is nonparametric)\n');
fprintf('    - Stage 2 homoscedasticity (minor for balanced design, see printout above)\n');

diary off