
%% Analytical SNDR analysis
clear; close all; clc;

%% Baseline parameters
N_bits = 8;
N = 10000;
mu = 0.1;

Vrange = 2;                  % Vhigh - Vlow
lambda_bar = 1;           % Normalized regularization parameter

% Corresponding unnormalized regularization parameter
lambda_reg = lambda_bar*N/Vrange;

%% 1. Sweep calibration constant mu
mu_sweep = linspace(0.02, 1.8, 150);

SNDR_mu = zeros(size(mu_sweep));

for i = 1:length(mu_sweep)
    SNDR_mu(i) = calculate_SNDR( ...
        N_bits, N, mu_sweep(i), lambda_bar);
end

%% 2. Sweep number of samples N
N_sweep = round(logspace(3, 6, 150));

SNDR_N = zeros(size(N_sweep));

for i = 1:length(N_sweep)
    SNDR_N(i) = calculate_SNDR( ...
        N_bits, N_sweep(i), mu, lambda_bar);
end

%% 3. Sweep normalized regularization parameter
lambda_sweep = logspace(-5, 0, 150);

SNDR_lambda = zeros(size(lambda_sweep));

for i = 1:length(lambda_sweep)
    SNDR_lambda(i) = calculate_SNDR( ...
        N_bits, N, mu, lambda_sweep(i));
end

%% 4. Sweep ADC resolution
N_bits_sweep = 6:10;

SNDR_bits = zeros(size(N_bits_sweep));

for i = 1:length(N_bits_sweep)
    SNDR_bits(i) = calculate_SNDR( ...
        N_bits_sweep(i), N, mu, lambda_bar);
end


%% Plot results
figure('Color', 'w');
tiledlayout(2,2, 'TileSpacing', 'compact');

% Calibration constant
ax1 = nexttile;
plot(mu_sweep, SNDR_mu, 'LineWidth', 1.5);
grid on;
xlabel('$\mu$', 'Interpreter', 'latex');
ylabel('SNDR (dB)');
title('Effect of calibration constant');

% Number of samples
ax2 = nexttile;
semilogx(N_sweep, SNDR_N, 'LineWidth', 1.5);
grid on;
xlabel('Number of samples $N$', 'Interpreter', 'latex');
ylabel('SNDR (dB)');
title('Effect of number of samples');

% Regularization
ax3 = nexttile;
semilogx(lambda_sweep, SNDR_lambda, 'LineWidth', 1.5);
grid on;
xlabel('$\bar{\lambda}_{\mathrm{reg}}$', 'Interpreter', 'latex');
ylabel('SNDR (dB)');
title('Effect of regularization');

% ADC resolution
ax4 = nexttile;
plot(N_bits_sweep, SNDR_bits, '-o', 'LineWidth', 1.5);
hold on;

% Ideal quantization-limited SNDR
SNDR_ideal = 6.02*N_bits_sweep + 1.76;
plot(N_bits_sweep, SNDR_ideal, '--', 'LineWidth', 1.2);

grid on;
xlabel('$N_{\mathrm{bits}}$', 'Interpreter', 'latex');
ylabel('SNDR (dB)');
title('Effect of ADC resolution');
legend('Including threshold error', 'Ideal quantization', ...
    'Location', 'northwest');

sgtitle('Analytical SNDR dependence on calibration parameters','Color', 'k');

% Apply white background and black text/grid to every axes
all_axes = [ax1 ax2 ax3 ax4];

for i = 1:length(all_axes)
    set(all_axes(i), ...
        'Color', 'w', ...
        'XColor', 'k', ...
        'YColor', 'k', ...
        'GridColor', 'k', ...
        'GridAlpha', 0.2, ...
        'FontSize', 11, ...
        'LineWidth', 0.8);
end

% Make all labels and titles black
set(findall(gcf, 'Type', 'text'), 'Color', 'k');

%% plot seperately

% mu
figure('Color', 'w');
plot(mu_sweep, SNDR_mu, 'LineWidth', 1.5);
grid on;
xlabel('$\mu$', 'Interpreter', 'latex');
ylabel('SNDR (dB)');
set(gcf, 'Color', 'white')
set(gca, 'Color', 'white')
set(gca, 'XColor', 'black')
set(gca, 'YColor', 'black')
set(gca, 'FontSize', 25)
set(gca, 'GridColor', 'black')

% N
figure('Color', 'w');
semilogx(N_sweep, SNDR_N, 'LineWidth', 1.5);
grid on;
xlabel('Number of samples $N$', 'Interpreter', 'latex');
ylabel('SNDR (dB)');
set(gcf, 'Color', 'white')
set(gca, 'Color', 'white')
set(gca, 'XColor', 'black')
set(gca, 'YColor', 'black')
set(gca, 'FontSize', 25)
set(gca, 'GridColor', 'black')

% Regularization
figure('Color', 'w');
semilogx(lambda_sweep, SNDR_lambda, 'LineWidth', 1.5);
% semilogx(lambda_sweep,)
grid on;
xlabel('$\bar{\lambda}_{\mathrm{reg}}$', 'Interpreter', 'latex');
ylabel('SNDR (dB)');
set(gcf, 'Color', 'white')
set(gca, 'Color', 'white')
set(gca, 'XColor', 'black')
set(gca, 'YColor', 'black')
set(gca, 'FontSize', 25)
set(gca, 'GridColor', 'black')

% ADC resolution
figure('Color', 'w');
plot(N_bits_sweep, SNDR_bits, '-o', 'LineWidth', 1.5);
hold on;
plot(N_bits_sweep, SNDR_ideal, '--', 'LineWidth', 1.2);
grid on;
xlabel('$N_{\mathrm{bits}}$', 'Interpreter', 'latex');
ylabel('SNDR (dB)');
legend('Including threshold error', 'Ideal quantization', ...
    'Location', 'northwest','Color','w','textColor','k');
set(gcf, 'Color', 'white')
set(gca, 'Color', 'white')
set(gca, 'XColor', 'black')
set(gca, 'YColor', 'black')
set(gca, 'FontSize', 25)
set(gca, 'GridColor', 'black')



%% Function to calculate analytical SNDR
function SNDR = calculate_SNDR(N_bits, N, mu, lambda_bar)

    L = 2^N_bits - 1;

    k = (1:L).';

    g = 1 - cos(k*pi/(L+1));

    denominator = g .* ...
        (2*(g + lambda_bar) - mu*g);

    % Check that the steady-state expression is valid
    if any(denominator <= 0) || mu <= 0
        SNDR = NaN;
        return;
    end

    % Normalized average threshold-error variance
    error_variance_norm = ...
        (mu/N)*sum(1./denominator);

    % Analytical SNDR
    SNDR = 6.02*N_bits - 9.03 ...
        - 10*log10(1/12 + error_variance_norm);

end
