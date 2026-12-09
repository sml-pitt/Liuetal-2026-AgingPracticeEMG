function [bestfit, AICs, BICs]=obsolete_compare_distributions(data, varname, plotRes)
% COMPARE_DISTRIBUTIONS
% Compares Normal, Laplace, t, Gamma, and Gamma(log(y)) distribution fits
%
% USAGE:
%   obsolete_compare_distributions(y, 'y')
%   obsolete_compare_distributions(residuals, 'Residuals')
%
% INPUT:
%   data    - vector of observations (your y, x1, x2, or residuals)
%   varname - string label for plots and output (e.g. 'y', 'x1')
% Author: Claude
%
    data = data(:);
    n    = length(data);

    fprintf('\n========================================\n');
    fprintf(' Distribution Comparison: %s\n', varname);
    fprintf('========================================\n');

    %% ── 1. Descriptive Statistics ────────────────────────────────────────
    fprintf('\n── Descriptive Statistics ──\n');
    fprintf('  N              : %d\n',   n);
    fprintf('  Mean           : %.4f\n', mean(data));
    fprintf('  Median         : %.4f\n', median(data));
    fprintf('  SD             : %.4f\n', std(data));
    fprintf('  Skewness       : %.4f\n', skewness(data));
    fprintf('  Kurtosis       : %.4f  (excess = %.4f)\n', ...
            kurtosis(data), kurtosis(data)-3);

    %% ── 2. Fit Normal ────────────────────────────────────────────────────
    pd_norm  = fitdist(data, 'Normal');
    ll_n     = sum(log(pdf(pd_norm, data)));
    k_n      = 2;
    AIC_n    = -2*ll_n + 2*k_n;
    BIC_n    = -2*ll_n + k_n*log(n);

    fprintf('\n── Normal Fit ──\n');
    fprintf('  mu = %.4f | sigma = %.4f\n', pd_norm.mu, pd_norm.sigma);
    fprintf('  LogLik = %.4f | AIC = %.4f | BIC = %.4f\n', ll_n, AIC_n, BIC_n);

    %% ── 3. Fit Laplace ───────────────────────────────────────────────────
    mu_l  = median(data);
    b_l   = mean(abs(data - mu_l));
    ll_l  = sum(log( (1/(2*b_l)) * exp(-abs(data - mu_l)/b_l) ));
    k_l   = 2;
    AIC_l = -2*ll_l + 2*k_l;
    BIC_l = -2*ll_l + k_l*log(n);

    laplace_cdf = @(x) 0.5 + 0.5.*sign(x - mu_l).*(1 - exp(-abs(x - mu_l)/b_l));
    laplace_pdf = @(x) (1/(2*b_l)) * exp(-abs(x - mu_l)/b_l);

    fprintf('\n── Laplace Fit ──\n');
    fprintf('  mu = %.4f | b = %.4f\n', mu_l, b_l);
    fprintf('  LogLik = %.4f | AIC = %.4f | BIC = %.4f\n', ll_l, AIC_l, BIC_l);

    %% ── 4. Fit t-distribution ────────────────────────────────────────────
    pd_t  = fitdist(data, 'tLocationScale');
    ll_t  = sum(log(pdf(pd_t, data)));
    k_t   = 3;                             % mu, sigma, nu
    AIC_t = -2*ll_t + 2*k_t;
    BIC_t = -2*ll_t + k_t*log(n);

    fprintf('\n── t (Location-Scale) Fit ──\n');
    fprintf('  mu = %.4f | sigma = %.4f | nu (df) = %.4f\n', ...
            pd_t.mu, pd_t.sigma, pd_t.nu);
    fprintf('  LogLik = %.4f | AIC = %.4f | BIC = %.4f\n', ll_t, AIC_t, BIC_t);
    if pd_t.nu < 5
        fprintf('  NOTE: nu < 5 confirms very heavy tails\n');
    elseif pd_t.nu < 15
        fprintf('  NOTE: nu = 5-15 indicates moderate heavy tails\n');
    else
        fprintf('  NOTE: nu > 15, tails approaching Normal\n');
    end

    %% ── 5. Fit Gamma ─────────────────────────────────────────────────────
    % Gamma requires strictly positive data
    % Shift data if needed: shift = |min| + small offset
    has_gamma     = false;
    has_gamma_log = false;

    if min(data) <= 0
        shift   = abs(min(data)) + 0.01;
        data_gm = data + shift;
        fprintf('\n── Gamma Fit ──\n');
        fprintf('  NOTE: Data contains values <= 0. Shifted by %.4f for Gamma fit.\n', shift);
        fprintf('  Interpret Gamma parameters relative to shifted data.\n');
    else
        data_gm = data;
        shift   = 0;
    end

    try
        pd_gm  = fitdist(data_gm, 'Gamma');
        ll_gm  = sum(log(pdf(pd_gm, data_gm)));
        k_gm   = 2;
        AIC_gm = -2*ll_gm + 2*k_gm;
        BIC_gm = -2*ll_gm + k_gm*log(n);
        has_gamma = true;

        fprintf('\n── Gamma Fit (on shifted data if applicable) ──\n');
        fprintf('  a (shape) = %.4f | b (scale) = %.4f\n', pd_gm.a, pd_gm.b);
        fprintf('  LogLik = %.4f | AIC = %.4f | BIC = %.4f\n', ll_gm, AIC_gm, BIC_gm);
        if pd_gm.a > 3
            fprintf('  NOTE: shape > 3, distribution is approximately symmetric\n');
        else
            fprintf('  NOTE: shape <= 3, distribution is right-skewed\n');
        end
    catch ME
        fprintf('\n── Gamma Fit FAILED: %s ──\n', ME.message);
        AIC_gm = NaN; BIC_gm = NaN; ll_gm = NaN;
    end

    %% ── 6. Fit Gamma on log(data) ────────────────────────────────────────
    if min(data_gm) > 0
        data_log = log(data_gm);
        try
            pd_gml  = fitdist(data_log, 'Gamma');
            ll_gml  = sum(log(pdf(pd_gml, data_log)));
            k_gml   = 2;
            AIC_gml = -2*ll_gml + 2*k_gml;
            BIC_gml = -2*ll_gml + k_gml*log(n);
            has_gamma_log = true;

            fprintf('\n── Gamma Fit on log(%s) ──\n', varname);
            fprintf('  a (shape) = %.4f | b (scale) = %.4f\n', pd_gml.a, pd_gml.b);
            fprintf('  LogLik = %.4f | AIC = %.4f | BIC = %.4f\n', ll_gml, AIC_gml, BIC_gml);
            fprintf('  NOTE: AIC/BIC here are on the log-scale and NOT directly\n');
            fprintf('        comparable to the other distributions above.\n');
        catch ME
            fprintf('\n── Gamma(log) Fit FAILED: %s ──\n', ME.message);
            AIC_gml = NaN; BIC_gml = NaN; ll_gml = NaN;
        end
    end

    %% ── 7. Model Comparison Table (excluding Gamma log — different scale) ─
    fprintf('\n── Model Comparison Summary (on original scale) ──\n');
    fprintf('  %-25s %10s %10s\n', 'Distribution', 'AIC', 'BIC');
    fprintf('  %s\n', repmat('-',1,47));

    if has_gamma_log
        models = {'Normal','Laplace','t (Location-Scale)','Gamma (shifted)','Gamma on log(y)'};
        AICs   = [AIC_n, AIC_l, AIC_t, AIC_gm, AIC_gml_orig];
        BICs   = [BIC_n, BIC_l, BIC_t, BIC_gm, BIC_gml_orig];
    else
        models = {'Normal','Laplace','t (Location-Scale)','Gamma (shifted)'};
        AICs   = [AIC_n,  AIC_l,  AIC_t,  AIC_gm];
        BICs   = [BIC_n,  BIC_l,  BIC_t,  BIC_gm];
    end

    [~, best_AIC] = min(AICs);
    for i = 1:length(models)
        marker = '';
        if i == best_AIC
            bestfit = models{i};
            marker = ' <-- best AIC'; 
        end
        if isnan(AICs(i))
            fprintf('  %-25s %10s %10s\n', models{i}, 'N/A', 'N/A');
        else
            fprintf('  %-25s %10.2f %10.2f%s\n', models{i}, AICs(i), BICs(i), marker);
        end
    end

    if has_gamma_log
        % Jacobian adjustment: convert log-scale likelihood to original scale
        % For y -> log(y), Jacobian = 1/y, so we subtract sum(log(y_shifted))
        jacobian_adj = sum(log(data_gm));          % sum of log(y_shifted)
        ll_gml_orig  = ll_gml - jacobian_adj;      % likelihood on original scale
        AIC_gml_orig = -2*ll_gml_orig + 2*k_gml;
        BIC_gml_orig = -2*ll_gml_orig + k_gml*log(n);

        fprintf('\n── Gamma(log) — Jacobian-Adjusted to Original Scale ──\n');
        fprintf('  Raw log-scale LogLik     : %.4f (NOT comparable)\n', ll_gml);
        fprintf('  Jacobian adjustment       : -%.4f\n', jacobian_adj);
        fprintf('  Adjusted LogLik           : %.4f (comparable)\n', ll_gml_orig);
        fprintf('  Adjusted AIC              : %.4f\n', AIC_gml_orig);
        fprintf('  Adjusted BIC              : %.4f\n', BIC_gml_orig);
    end

    % Delta AIC relative to best
    fprintf('\n── ΔAIC relative to best model ──\n');
    for i = 1:length(models)
        if ~isnan(AICs(i))
            dAIC = AICs(i) - min(AICs(~isnan(AICs)));
            fprintf('  %-25s ΔAIC = %.2f\n', models{i}, dAIC);
        end
    end

    %% ── 8. KS Goodness-of-Fit ────────────────────────────────────────────
    fprintf('\n── KS Goodness-of-Fit (note: may reject all at n=%d) ──\n', n);

    [h_n, p_n, ks_n] = kstest(data, 'CDF', pd_norm);
    fprintf('  Normal  : KS = %.4f, p = %.4f, reject = %d\n', ks_n, p_n, h_n);

    x_s   = sort(data);
    [h_l, p_l, ks_l] = kstest(data, 'CDF', [x_s, laplace_cdf(x_s)]);
    fprintf('  Laplace : KS = %.4f, p = %.4f, reject = %d\n', ks_l, p_l, h_l);

    [h_t, p_t, ks_t] = kstest(data, 'CDF', pd_t);
    fprintf('  t       : KS = %.4f, p = %.4f, reject = %d\n', ks_t, p_t, h_t);

    if has_gamma
        x_sg = sort(data_gm);
        [h_gm, p_gm, ks_gm] = kstest(data_gm, 'CDF', pd_gm);
        fprintf('  Gamma   : KS = %.4f, p = %.4f, reject = %d\n', ks_gm, p_gm, h_gm);
    end

    %% ── 9. Plots ─────────────────────────────────────────────────────────
    if plotRes
        x_range  = linspace(min(data)-0.5, max(data)+0.5, 500);
        x_range_gm = x_range + shift;           % shifted range for Gamma

        pdf_norm    = pdf(pd_norm, x_range);
        pdf_laplace = laplace_pdf(x_range);
        pdf_t       = pdf(pd_t, x_range);
        if has_gamma
            pdf_gm  = pdf(pd_gm, x_range_gm);
        end

        p_vals    = ((1:n) - 0.5) / n;
        q_data    = sort(data);

        figure('Name', ['Distribution Comparison: ' varname], ...
               'Position', [50 50 1400 900]);

        %-- Panel 1: Histogram + PDFs
        subplot(3,3,1);
        histogram(data, 60, 'Normalization','pdf','FaceColor',[0.75 0.75 0.75],'EdgeColor','none');
        hold on;
        plot(x_range, pdf_norm,    'b-',   'LineWidth', 2);
        plot(x_range, pdf_laplace, 'r--',  'LineWidth', 2);
        plot(x_range, pdf_t,       'g-.',  'LineWidth', 2);
        if has_gamma
            plot(x_range, pdf_gm,  'm:',  'LineWidth', 2);
        end
        legend('Data','Normal','Laplace','t','Gamma','Location','best','FontSize',7);
        xlabel(varname); ylabel('Density'); title('Histogram + PDFs');

        %-- Panel 2: Log-scale PDF (tail fit)
        subplot(3,3,2);
        histogram(data, 60, 'Normalization','pdf','FaceColor',[0.75 0.75 0.75],'EdgeColor','none');
        hold on;
        plot(x_range, pdf_norm,    'b-',   'LineWidth', 2);
        plot(x_range, pdf_laplace, 'r--',  'LineWidth', 2);
        plot(x_range, pdf_t,       'g-.',  'LineWidth', 2);
        if has_gamma
            plot(x_range, pdf_gm,  'm:',  'LineWidth', 2);
        end
        set(gca,'YScale','log'); ylim([1e-5 10]);
        legend('Data','Normal','Laplace','t','Gamma','Location','best','FontSize',7);
        xlabel(varname); ylabel('log Density'); title('Log-Scale PDF (Tail Fit)');

        %-- Panel 3: Empirical CDF
        subplot(3,3,3);
        ecdf(data); hold on;
        plot(x_range, normcdf(x_range, pd_norm.mu, pd_norm.sigma), 'b-',  'LineWidth',2);
        plot(x_range, laplace_cdf(x_range),                        'r--', 'LineWidth',2);
        plot(x_range, cdf(pd_t, x_range),                          'g-.', 'LineWidth',2);
        if has_gamma
            plot(x_range, cdf(pd_gm, x_range_gm),                 'm:',  'LineWidth',2);
        end
        legend('Empirical','Normal','Laplace','t','Gamma','Location','best','FontSize',7);
        xlabel(varname); ylabel('CDF'); title('Empirical vs Fitted CDF');

        %-- Panel 4: Q-Q Normal
        subplot(3,3,4);
        qqplot(data, pd_norm);
        title('Q-Q: Normal'); xlabel('Normal Quantiles'); ylabel(varname);

        %-- Panel 5: Q-Q Laplace
        subplot(3,3,5);
        q_lap = mu_l - b_l.*sign(p_vals-0.5).*log(1 - 2*abs(p_vals-0.5));
        scatter(q_lap, q_data, 8, 'r', 'filled');
        hold on; refline(1,0);
        xlabel('Laplace Quantiles'); ylabel(varname); title('Q-Q: Laplace');

        %-- Panel 6: Q-Q t
        subplot(3,3,6);
        qqplot(data, pd_t);
        title('Q-Q: t (Location-Scale)');
        xlabel('t Quantiles'); ylabel(varname);

        %-- Panel 7: Q-Q Gamma
        subplot(3,3,7);
        if has_gamma
            qqplot(data_gm, pd_gm);
            title(sprintf('Q-Q: Gamma (shift=%.2f)', shift));
            xlabel('Gamma Quantiles'); ylabel([varname ' (shifted)']);
        else
            text(0.5,0.5,'Gamma fit failed','Units','normalized','HorizontalAlignment','center');
            title('Q-Q: Gamma'); axis off;
        end

        %-- Panel 8: Q-Q Gamma on log(y)
        subplot(3,3,8);
        if has_gamma_log
            qqplot(data_log, pd_gml);
            title('Q-Q: Gamma on log(y)');
            xlabel('Gamma Quantiles'); ylabel(['log(' varname ') shifted']);
        else
            text(0.5,0.5,'Gamma(log) fit failed','Units','normalized','HorizontalAlignment','center');
            title('Q-Q: Gamma(log)'); axis off;
        end

        %-- Panel 9: AIC/BIC bar chart
        subplot(3,3,9);
        labels_bar = {'Normal','Laplace','t','Gamma','Gamma(log)'};
        if has_gamma_log
            AIC_bar = [AIC_n, AIC_l, AIC_t, AIC_gm, AIC_gml_orig];
            BIC_bar = [BIC_n, BIC_l, BIC_t, BIC_gm, BIC_gml_orig];
        else
            AIC_bar = [AIC_n, AIC_l, AIC_t, AIC_gm, NaN];
            BIC_bar = [BIC_n, BIC_l, BIC_t, BIC_gm, NaN];
        end
        valid      = ~isnan(AIC_bar);
        bar([AIC_bar(valid); BIC_bar(valid)]', 'grouped');
        set(gca, 'XTickLabel', labels_bar(valid));
        legend('AIC','BIC','Location','best','FontSize',7);
        ylabel('Information Criterion (lower = better)');
        title('AIC & BIC Comparison');

        sgtitle(['Distribution Comparison: ' varname], 'FontSize',13, 'FontWeight','bold');
    end
    fprintf('\n========================================\n\n');
end