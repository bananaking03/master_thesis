
%% Calibration convergence analysis
clear; close all; clc;

%% Parameters
N_bits = 10;
N = 10000;
mu = 0.1;
lambda_bar = 1;

fs = 48000;                 % Sampling frequency

%% Eigenvalues of normalized calibration matrix
L = 2^N_bits - 1;
k = (1:L).';

g = 1 - cos(k*pi/(L+1));

%% Convergence factors
r = 1 - mu*g./(g + lambda_bar);

rho = max(abs(r));

if rho >= 1
    error('The calibration algorithm is not convergent.');
end

%% 1. Worst-case convergence
iterations_95_worst = ceil(log(0.05)/log(rho));

%% 2. RMS convergence
% Assumes equal initial variance in every eigenmode.
% RMS error must decrease to 5% of its initial value.

max_iterations = 1e9;
iterations = 0;

while mean(abs(r).^(2*iterations)) > 0.05^2
    iterations = iterations + 1;

    if iterations > max_iterations
        error('Maximum iteration count exceeded.');
    end
end

iterations_95_RMS = iterations;

%% Convert iterations to time
% Assumes N samples are collected for every calibration update.
time_per_update = N/fs;

time_95_worst = iterations_95_worst*time_per_update;
time_95_RMS = iterations_95_RMS*time_per_update;

%% Display results
fprintf('Convergence analysis:\n\n');

fprintf('Slowest convergence factor: %.10f\n', rho);

fprintf('Worst-case iterations: %d\n', ...
    iterations_95_worst);

fprintf('RMS iterations: %d\n', ...
    iterations_95_RMS);

fprintf('\nTime per calibration update: %.6f s\n', ...
    time_per_update);

fprintf('Worst-case convergence time: %.2f s\n', ...
    time_95_worst);

fprintf('RMS convergence time: %.2f s\n', ...
    time_95_RMS);

fprintf('Worst-case convergence time: %.2f hours\n', ...
    time_95_worst/3600);

fprintf('RMS convergence time: %.2f hours\n', ...
    time_95_RMS/3600);


%% Plot RMS convergence
plot_iterations = min(iterations_95_worst, 1e7);
i = 0:plot_iterations;

rms_error = zeros(size(i));

for j = 1:length(i)
    rms_error(j) = sqrt(mean(abs(r).^(2*i(j))));
end

figure('Color','w');
semilogy(i, rms_error, 'LineWidth', 1.5);
hold on;
yline(0.05, '--r', '95% convergence');
grid on;

xlabel('Calibration iterations');
ylabel('Normalized RMS threshold error');
title('Calibration convergence');

set(gca, 'Color','w', ...
    'XColor','k', 'YColor','k', ...
    'GridColor','k', 'GridAlpha',0.2);

%% Baseline parameters
N_bits = 8;
N = 10000;
mu = 0.1;
lambda_bar = 1;

fs = 48000;
Vrange = 2;

%% 1. Sweep calibration constant
mu_sweep = linspace(0.01, 2.0, 150);

samples_mu_RMS = zeros(size(mu_sweep));
samples_mu_worst = zeros(size(mu_sweep));

for i = 1:length(mu_sweep)

    [i_RMS, i_worst] = convergence_iterations( ...
        N_bits, mu_sweep(i), lambda_bar);

    samples_mu_RMS(i) = i_RMS * N;
    samples_mu_worst(i) = i_worst * N;
end


%% 2. Sweep number of samples
N_sweep = round(logspace(3,6,100));

samples_N_RMS = zeros(size(N_sweep));
samples_N_worst = zeros(size(N_sweep));

for i = 1:length(N_sweep)

    [i_RMS, i_worst] = convergence_iterations( ...
        N_bits, mu, lambda_bar);

    samples_N_RMS(i) = i_RMS*N_sweep(i);
    samples_N_worst(i) = i_worst*N_sweep(i);
end


%% 3. Sweep regularization parameter
lambda_sweep = logspace(-2,0,150);

samples_lambda_RMS = zeros(size(lambda_sweep));
samples_lambda_worst = zeros(size(lambda_sweep));

for i = 1:length(lambda_sweep)

    [i_RMS, i_worst] = convergence_iterations( ...
        N_bits, mu, lambda_sweep(i));

    samples_lambda_RMS(i) = i_RMS * N;
    samples_lambda_worst(i) = i_worst * N;
end


%% 4. Sweep ADC resolution
N_bits_sweep = 6:12;

samples_bits_RMS = zeros(size(N_bits_sweep));
samples_bits_worst = zeros(size(N_bits_sweep));

for i = 1:length(N_bits_sweep)

    [i_RMS, i_worst] = convergence_iterations( ...
        N_bits_sweep(i), mu, lambda_bar);

    samples_bits_RMS(i) = i_RMS * N;
    samples_bits_worst(i) = i_worst * N;
end


%% Plot results

%% Plot convergence versus total number of samples
figure('Color','w');
tiledlayout(2,2,'TileSpacing','compact');

% Calibration constant
ax1 = nexttile;
semilogy(mu_sweep,samples_mu_RMS,'LineWidth',1.5);
hold on;
semilogy(mu_sweep,samples_mu_worst,'--','LineWidth',1.5);
grid on;
xlabel('\mu');
ylabel('Total samples required');
title('Effect of calibration constant');
legend('RMS','Worst case','Location','best');

% Number of samples per iteration
ax2 = nexttile;
loglog(N_sweep,samples_N_RMS,'LineWidth',1.5);
hold on;
loglog(N_sweep,samples_N_worst,'--','LineWidth',1.5);
grid on;
xlabel('Samples per calibration update, N');
ylabel('Total samples required');
title('Effect of number of samples');
legend('RMS','Worst case','Location','best');

% Regularization
ax3 = nexttile;
semilogx(lambda_sweep,samples_lambda_RMS,'LineWidth',1.5);
hold on;
semilogx(lambda_sweep,samples_lambda_worst,'--','LineWidth',1.5);
grid on;
xlabel('\bar{\lambda}_{reg}');
ylabel('Total samples required');
title('Effect of regularization');
legend('RMS','Worst case','Location','best');

% ADC resolution
ax4 = nexttile;
semilogy(N_bits_sweep,samples_bits_RMS,'-o','LineWidth',1.5);
hold on;
semilogy(N_bits_sweep,samples_bits_worst,'--o','LineWidth',1.5);
grid on;
xlabel('N_{bits}');
ylabel('Total samples required');
title('Effect of ADC resolution');
legend('RMS','Worst case','Location','best');

sgtitle('Calibration convergence in number of samples');

% White background and black axes/grid/text
all_axes = [ax1 ax2 ax3 ax4];

for i = 1:length(all_axes)
    set(all_axes(i), ...
        'Color','w', ...
        'XColor','k', ...
        'YColor','k', ...
        'GridColor','k', ...
        'GridAlpha',0.2, ...
        'FontSize',11, ...
        'LineWidth',0.8);
end

set(findall(gcf,'Type','text'),'Color','k');

%% seperate plots

% plot mu sweep
figure('Color','w');
semilogy(mu_sweep, samples_mu_RMS, 'LineWidth', 1.5);
hold on;
semilogy(mu_sweep, samples_mu_worst, '--', 'LineWidth', 1.5);
grid on;
ylabel('Total samples required');
legend('RMS','Worst case','Location','best','Color','w','textColor','k');
set(gcf, 'Color', 'white')
set(gca, 'Color', 'white')
set(gca, 'XColor', 'black')
set(gca, 'FontSize', 25)
set(gca, 'YColor', 'black')
set(gca, 'GridColor', 'black')


% Plot regularization sweep
figure('Color','w');
semilogy(lambda_sweep, samples_lambda_RMS, 'LineWidth', 1.5);
hold on;
semilogy(lambda_sweep, samples_lambda_worst, '--', 'LineWidth', 1.5);
grid on;
xlabel('\bar{\lambda}_{reg}');
ylabel('Total samples required');
legend('RMS','Worst case','Location','best','Color','w','textColor','k');
set(gcf, 'Color', 'white')
set(gca, 'Color', 'white')
set(gca, 'XColor', 'black')
set(gca, 'YColor', 'black')
set(gca, 'FontSize', 25)
set(gca, 'GridColor', 'black')


% Plot ADC resolution sweep
figure('Color','w');
semilogy(N_bits_sweep, samples_bits_RMS, '-o', 'LineWidth', 1.5);
hold on;
semilogy(N_bits_sweep, samples_bits_worst, '--o', 'LineWidth', 1.5);
grid on;
xlabel('N_{bits}');
ylabel('Total samples required');
legend('RMS','Worst case','Location','best','Color','w','textColor','k');
set(gcf, 'Color', 'white')
set(gca, 'Color', 'white')
set(gca, 'XColor', 'black')
set(gca, 'FontSize', 25)
set(gca, 'YColor', 'black')
set(gca, 'GridColor', 'black')


% Plot N sweep
figure('Color','w');
loglog(N_sweep,samples_N_RMS,'LineWidth',1.5);
hold on;
loglog(N_sweep,samples_N_worst,'--','LineWidth',1.5);
grid on;
xlabel('Samples per calibration update, N');
ylabel('Total samples required');
legend('RMS','Worst case','Location','best','Color','w','textColor','k');
set(gcf, 'Color', 'white')
set(gca, 'Color', 'white')
set(gca, 'XColor', 'black')
set(gca, 'FontSize', 25)
set(gca, 'YColor', 'black')
set(gca, 'GridColor', 'black')




%% Function: calculate 95%% convergence iterations
function [i_RMS,i_worst] = convergence_iterations( ...
    N_bits,mu,lambda_bar)

    L = 2^N_bits-1;
    k = (1:L).';

    g = 1-cos(k*pi/(L+1));

    r = 1-mu*g./(g+lambda_bar);

    rho = max(abs(r));

    % Check stability
    if mu <= 0 || rho >= 1
        i_RMS = NaN;
        i_worst = NaN;
        return;
    end

    % Worst-case convergence
    if rho == 0
        i_worst = 1;
    else
        i_worst = ceil(log(0.05)/log(rho));
    end

    % RMS convergence:
    % sqrt(mean(r.^(2*i))) <= 0.05

    low = 0;
    high = i_worst;

    while low < high

        mid = floor((low+high)/2);

        rms_error = sqrt(mean(abs(r).^(2*mid)));

        if rms_error <= 0.05
            high = mid;
        else
            low = mid+1;
        end
    end

    i_RMS = low;

end