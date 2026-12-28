clear; close all; clc;
% Lambda regularization sweep for flash ADC dither calibration
Vhigh = 1;
Vlow = -1;
N_bits = 8;
cal_cycles = 1000000;
cal_len = 10000;
N = (2048*2^-3) - 1; % fft size
fs = 48000;  % coherent sampling
f0 = (13/N)*fs;
f1 = (15.24532/N)*fs;
non_lin_parameters = [0 1 0];
cal_cutoff = 0;
cal_constant = 0.1;

L = 2^N_bits;
LSB = (Vhigh - Vlow) / L;
Vinc = 1 * LSB;

lambda_regs = logspace(-5, 5, 11); % regularization parameter sweep

% Create ideal thresholds
ideal_thresholds = linspace(Vlow, Vhigh, L+1)';
ideal_thresholds = ideal_thresholds(2:end-1);

% Initialize noisy thresholds
init_thresholds = linspace(Vlow, Vhigh, L+1)';
init_thresholds(6) = init_thresholds(6) + LSB*0.9;
init_thresholds = init_thresholds(2:end-1);
noise_amp = 10 * LSB;
noisy = ideal_thresholds + noise_amp*(2*rand(size(ideal_thresholds))-1);
noisy = sort(noisy);
noisy = interp1(ideal_thresholds, noisy, ideal_thresholds, 'linear', 'extrap');
init_thresholds = noisy;

num_cases = length(lambda_regs);
SNDRs_cases = zeros(num_cases,1);
SNDRs_cases_max = zeros(num_cases,1);
converge_times = zeros(num_cases,1);

% Test and calibration inputs
t = (0:1/fs:(cal_len-1)/fs)';
analog_in = sin(2*pi*f1*t);
analog_in2 = sin(2*pi*f0*t);

[ideal_digi_out] = flash_adc(analog_in2, N_bits, Vhigh, Vlow, ideal_thresholds);
[initial_digi_out] = flash_adc(analog_in2, N_bits, Vhigh, Vlow, init_thresholds);
[post_calib_digi_out] = post_calib_flash(analog_in2, N_bits, Vhigh, Vlow, init_thresholds);

for i = 1:num_cases
    lambda_reg = lambda_regs(i);
    
    [digi_out, SNDRs, last_thresholds] = flash_adc_dither_sim_simple(analog_in, cal_len, cal_cycles, ...
        cal_constant, cal_cutoff, init_thresholds, Vhigh, Vlow, Vinc, N_bits, non_lin_parameters, lambda_reg, N, analog_in2);

    SNDRs_cases(i) = mean(SNDRs(end-3*cal_cycles/4:end)); 
    SNDRs_cases_max(i) = max(SNDRs);

    if max(SNDRs) <= SNDRs(1)
        converge_times(i) = 0;
    else
        SNDR_intercept = (max(SNDRs) - min(SNDRs))*0.95 + min(SNDRs);
        j = 1;
        done = false;
        while ~done && j <= cal_cycles
            if SNDRs(j) > SNDR_intercept
                converge_times(i) = j * cal_len;
                done = true;
            end
            j = j + 1;
        end
    end

    figure;
    plot(SNDRs);
    xlabel('Calibration cycle');
    ylabel('SNDR (dB)');
    title(sprintf('SNDR evolution for lambda\\_reg = %g', lambda_reg));
    grid on;

    figure;
    final_INL = (last_thresholds(1:end-1) - ideal_thresholds) / LSB;
    plot(final_INL);
    xlabel('Threshold index');
    ylabel('INL error (LSB)');
    title(sprintf('Final INL for lambda\\_reg = %g', lambda_reg));
    grid on;
end


%% Plot
figure;
yyaxis left
semilogx(lambda_regs, SNDRs_cases, '*', 'MarkerSize',12, 'Color',[0 0 1]);
hold on;
semilogx(lambda_regs, SNDRs_cases_max,'*','MarkerSize',12,'Color',[0.7 0 1 0.3]);
yline(calculate_SNDR(initial_digi_out, analog_in2, N), '--r', 'Initial SNDR');
yline(calculate_SNDR(ideal_digi_out, analog_in2, N), '--r', 'Ideal SNDR');
yline(calculate_SNDR(post_calib_digi_out, analog_in2, N), '--r', 'Post-calibration SNDR');
xlabel('\lambda_r_e_g');
ylabel('SNDR (dB)');
title('SNDR/convergence time vs \lambda_r_e_g}');
grid on;

yyaxis right
loglog(lambda_regs, max(converge_times, 1), '.', 'MarkerSize', 12);
ylabel('Convergence time (samples)');
set(gca, 'YScale', 'log')   % <-- THIS makes right axis logarithmic
set(gcf, 'Color', 'white')
set(gca, 'Color', 'white')
set(gca, 'XColor', 'black')
set(gca, 'GridColor', 'black')
legend('Final SNDR', 'Max SNDR', 'Initial SNDR', 'Ideal SNDR', 'Post-calibration SNDR', 'Convergence time','Color','w','textColor','k');
grid on;

%% Thesis plots

% theoretical SNDR
lambda_sweep = logspace(log10(min(lambda_regs)), log10(max(lambda_regs)), 800);

SNDR_theo = zeros(size(lambda_sweep));

for i = 1:length(lambda_sweep)
    SNDR_theo(i) = theo_SNDR( ...
        N_bits, cal_len, cal_constant, lambda_sweep(i));
end

% plot SNDR
figure;
semilogx(lambda_regs, SNDRs_cases, '*', 'MarkerSize',12, 'Color',[0 0 1]);
hold on;
semilogx(lambda_regs, SNDRs_cases_max,'*','MarkerSize',12,'Color',[0.7 0 1 0.3]);
semilogx(lambda_sweep, SNDR_theo,'.','MarkerSize',12);
yline(calculate_SNDR(initial_digi_out, analog_in2, N), '--r', 'Initial SNDR');
yline(calculate_SNDR(ideal_digi_out, analog_in2, N), '--r', 'Ideal SNDR');
yline(calculate_SNDR(post_calib_digi_out, analog_in2, N), '--r', 'Post-calibration SNDR');
xline(1,'-b','parameter decision','FontSize',15);
xlabel('\lambda_r_e_g');
ylabel('SNDR (dB)');
% title('SNDR/convergence time vs \lambda_r_e_g}');
grid on;
xlim([0.01 10])
set(gcf, 'Color', 'white')
set(gca, 'Color', 'white')
set(gca, 'XColor', 'black')
set(gca, 'YColor', 'black')
set(gca, 'FontSize', 25)
set(gca, 'GridColor', 'black')
legend('Final SNDR', 'Max SNDR', 'Theoretical SNDR','Initial SNDR', 'Ideal SNDR', 'Post-calibration SNDR','Parameter decision','Color','w','textColor','k');

%% theoretical convergence time
conv_times_theo = zeros(size(lambda_sweep));

for i = 1:length(lambda_sweep)
    conv_times_theo(i) = theo_time(N_bits, cal_constant, lambda_sweep(i))*cal_len;
end

% plot Convergence time
figure
loglog(lambda_regs, max(converge_times, 1), '.', 'MarkerSize', 25);
hold on
loglog(lambda_sweep, conv_times_theo,'MarkerSize', 12);
xline(1,'-b','parameter decision','FontSize',15);
ylabel('Convergence time (samples)');
set(gca, 'YScale', 'log')   % <-- THIS makes right axis logarithmic
set(gcf, 'Color', 'white')
set(gca, 'Color', 'white')
set(gca, 'XColor', 'black')
set(gca, 'YColor', 'black')
set(gca, 'GridColor', 'black')
set(gca, 'FontSize', 25)
legend('Simulated convergence times','Theoretical convergence times','Parameter decision','Color','w','textColor','k');
xlabel('\lambda_r_e_g');
grid on;
xlim([0.01 10])
