clear; close all; clc;
% change to differantial system!!!!! Check distortie
Vhigh = 1;
Vlow = -1;
N_bits =8; % probeer meer bits
cal_cycles = 100000;
N = (2048*2^-3) - 1; % fft size
fs = 48000;  % coherent sampling
f0 = (13/N)*fs;
f1 = (15.24532/N)*fs;
non_lin_parameters = [0 1 0];
cal_len = 10000;  % need increase for more bits
% cal_len = 10000
% cal_len = 10001
% N = 2048*2^4; % fft size
analyze_spesific = 1;
cal_cutoff = 0;
lambda_reg = 1;

save_video = true;

L = 2^N_bits;
LSB = (Vhigh - Vlow) / L;
Vinc = 1 * LSB;

% cal_consts = [8*10^(-5) 9*10^(-5) 10^(-4) 2*10^(-4) 3*10^(-4) 4*10^(-4)];
% cal_consts = [10^(-3) 10^(-4) 10^(-5) 10^(-6) 10^(-7) 10^(-8)];
% cal_consts = logspace(0, -2, 4)';
cal_consts = logspace(-3, 0, 10)';
% cal_consts = linspace(0.001, 1, 10);
% cal_consts = [0.1];
% cal_consts = [10^-9];

to_dB = @(x) 20*log10(abs(x) + eps);  % Safe dB conversion

% % % --- Create ideal thresholds ---
ideal_thresholds = linspace(Vlow, Vhigh, L+1)';
ideal_thresholds = ideal_thresholds(2:end-1);

% Initialize thresholds
init_thresholds = linspace(Vlow, Vhigh, L+1)'; % L+1 edges
init_thresholds(30) = init_thresholds(30) + Vinc*0.9;
% init_thresholds(4) = init_thresholds(4) + Vinc*0.9;
init_thresholds = init_thresholds(2:end-1); % remove 0 and Vref
% noise added around each threshold independently
noise_amp = 10 * Vinc;
noisy = ideal_thresholds + noise_amp*(2*rand(size(ideal_thresholds))-1);

% but ensure thresholds remain sorted and equally spaced on average
noisy = sort(noisy);

% now RE-MAP them to preserve spacing
noisy = interp1(ideal_thresholds, noisy, ideal_thresholds, 'linear', 'extrap');

init_thresholds = noisy;

% Preallocate storage
num_cases = length(cal_consts);
thresholds = zeros(L-1, (cal_cycles+1)*num_cases);
SNDRs_cases = zeros(num_cases,1);
SNDRs_cases_max = zeros(num_cases,1);
SNDRs = zeros(cal_cycles,1);
converge_times = zeros(num_cases,1);

% analog_in = 0.5 + 0.5*sin(2*pi*20*t);
t = (0:1/fs:(cal_len-1)/fs)';
analog_in =sin(2*pi*f1*t);
analog_in = -1 + 2*rand(cal_len, 1);
% analog_in = mod(t,1);

t = (0:1/fs:(cal_len-1)/fs)';
analog_in2 =sin(2*pi*f0*t);

[ideal_digi_out] = flash_adc(analog_in2,N_bits,Vhigh,Vlow,ideal_thresholds);

[initial_digi_out] = flash_adc(analog_in2,N_bits,Vhigh,Vlow,init_thresholds);

[post_calib_digi_out] = post_calib_flash(analog_in2,N_bits,Vhigh,Vlow,init_thresholds);

% Run calibration for each calibration length
%% 
for i = 1:num_cases
    cal_constant = cal_consts(i);
    
    % Call your calibration function
    [digi_out, SNDRs,last_thresholds] = flash_adc_dither_sim_simple(analog_in, cal_len, cal_cycles, ...
        cal_constant, cal_cutoff, init_thresholds, Vhigh, Vlow, Vinc, N_bits, non_lin_parameters, lambda_reg, N, analog_in2);

    % SNDRs_cases(i) = SNDRs(cal_cycles); 
    SNDRs_cases(i) = mean(SNDRs(end-3*cal_cycles/4:end)); 

    figure;
    plot(SNDRs);
    hold on
    xlabel('calibration cycle')
    ylabel('SNDR (dB)')
    set(gcf, 'Color', 'white')
    set(gca, 'Color', 'white')
    set(gca, 'XColor', 'black')
    set(gca, 'YColor', 'black')
    set(gca, 'GridColor', 'black')
    title('SNDR evolution','Color','k')

    SNDRs_cases(i) = mean(SNDRs(end-3*cal_cycles/4:end)); 
    SNDRs_cases_max(i) = max(SNDRs); 

    figure;
    final_INL = (last_thresholds(1:end-1)-ideal_thresholds)/LSB;
    plot(final_INL);
    xlabel('threshold')
    ylabel('INL error')

    % Calculate convergence time of SNDR
%     if max(SNDRs) <= SNDRs(1)
%         converge_times(i) = 0;
%     else
%         SNDR_intercept = (SNDRs_cases(i) - min(SNDRs))*0.9 + min(SNDRs);
%         j = 1;
%         done = false;
%         while (done == false)
%             if (SNDRs(j) > SNDR_intercept)
%                 converge_times(i) = j*cal_len;
%                 done = true;
%             end
%             j = j+1;
%         end
%     end
% end
    if max(SNDRs) <= SNDRs(1)
        converge_times(i) = 0;
    else
        SNDR_intercept = (SNDRs_cases(i) - min(SNDRs))*0.95 + min(SNDRs);
        j = 1;
        done = false;
        while (done == false)
            if (j == cal_cycles)
                done = true;
            end
            if (SNDRs(j) > SNDR_intercept)
                converge_times(i) = j*cal_len;
                done = true;
            end
            j = j+1;
        end
    end
end

%% Ideal SNDR
SNDR_ideal = 6.02*N_bits + 1.76;

%% Compute SNDR
% const_vals = logspace(1, -5, 200);   % cal_len range
% const_vals = linspace(0.04, 0.1, 200);
% 
% L = 2^N_bits - 1;
% 
% k = (1:L).';
% 
% g = 1 - cos(k*pi/(L+1));
% denominator = g .* ...
%         (2*(g + ones(1,200)*lambda_reg) - const_vals*g);
% % Normalized average threshold-error variance
% error_variance_norm = ...
%     (const_vals/N)*sum(1./denominator);
% 
% % Analytical SNDR
% SNDR = 6.02*N_bits - 9.03 ...
%     - 10*log10(1/12 + error_variance_norm);
% 
% 
% % scaling = (12 * 2^(N_bits)) / (2*(Vhigh-Vlow)*cal_len);
% % SNDR = SNDR_ideal - 10*log10(1 + scaling .* const_vals);
% % SNDR_fit = SNDR_ideal - 10*log10(1 + 16.*scaling .* const_vals);
% 
% %% Compute Convergence time
% converge_times_math = 1.5*cal_len*L./(const_vals);
% % converge_times_math_fit = 10*N_vals*L/(cal_constant);
% % converge_times_math_fit = 100*N_vals*L;
% converge_times_math_fit = cal_len*log(0.05)./(2*log(1-const_vals./L));

%% SNDR plot
figure;
yyaxis left
% semilogx(cal_consts, SNDRs_cases, '*','MarkerSize',12);
plot(cal_consts, SNDRs_cases, '*','MarkerSize',12);
hold on
% semilogx(cal_consts, SNDRs_cases_max, '*','MarkerSize',12,'Color',[0.7 0 1 0.3]);
plot(cal_consts, SNDRs_cases_max, '*','MarkerSize',12,'Color',[0.7 0 1 0.3]);
% semilogx(const_vals, SNDR, 'LineWidth', 2,'Color',[0 0 1 0.3]);
yline(calculate_SNDR(initial_digi_out,analog_in2,N), '--r', 'initial SNDR');
yline(calculate_SNDR(ideal_digi_out,analog_in2,N), '--r', 'ideal SNDR');
yline(calculate_SNDR(post_calib_digi_out,analog_in2,N), '--r', 'post callibration maximum SNDR');
xlabel('cal constant');
ylabel('SNDR achieved in last iteration (dB)');
title('SNDR and convergence time for each cal constant','Color','k');
grid on;

yyaxis right
% semilogx(cal_consts, converge_times, '.','MarkerSize',12);
% semilogx(const_vals, converge_times_math, 'Linewidth',2,'Color',[255/255 165/255 0 0.3]);
semilogy(cal_consts, converge_times, '.','MarkerSize',12);
% plot(const_vals, converge_times_math, 'Linewidth',2,'Color',[255/255 165/255 0 0.3]);
ylabel('Convergence time (amount of cycles)')
set(gca, 'YScale', 'log')   % <-- THIS makes right axis logarithmic
set(gcf, 'Color', 'white')
set(gca, 'Color', 'white')
set(gca, 'XColor', 'black')
set(gca, 'GridColor', 'black')
legend('simulation averaged SNDR', 'simulation max SNDR','simulation converge times', 'theoratical converge time','Color','w','textColor','k')
hold off;

%% Thesis plots

% theoretical SNDR
mu_sweep = linspace(min(cal_consts), max(cal_consts), 800);

SNDR_theo = zeros(size(mu_sweep));

for i = 1:length(mu_sweep)
    SNDR_theo(i) = theo_SNDR( ...
        N_bits, cal_len, mu_sweep(i), lambda_reg);
end

% plot SNDR
figure;
plot(cal_consts, SNDRs_cases, '*','MarkerSize',25);
hold on
% semilogx(cal_consts, SNDRs_cases_max, '*','MarkerSize',12,'Color',[0.7 0 1 0.3]);
plot(cal_consts, SNDRs_cases_max, '*','MarkerSize',12,'Color',[0.7 0 1 0.3]);
semilogx(mu_sweep, SNDR_theo,'.','MarkerSize',12);
yline(calculate_SNDR(initial_digi_out, analog_in2, N), '--r', 'Initial SNDR');
yline(calculate_SNDR(ideal_digi_out, analog_in2, N), '--r', 'Ideal SNDR');
yline(calculate_SNDR(post_calib_digi_out, analog_in2, N), '--r', 'Post-calibration SNDR');
xline(0.1,'-b','parameter decision','FontSize',15);
xlabel('\mu');
ylabel('SNDR (dB)');
% title('SNDR/convergence time vs \lambda_r_e_g}');
grid on;
% xlim([0.01 10^5])
set(gcf, 'Color', 'white')
set(gca, 'Color', 'white')
set(gca, 'XColor', 'black')
set(gca, 'YColor', 'black')
set(gca, 'FontSize', 25)
set(gca, 'GridColor', 'black')
legend('Final SNDR', 'Max SNDR', 'Theoretical SNDR','Initial SNDR', 'Ideal SNDR', 'Post-calibration SNDR','Parameter decision','Color','w','textColor','k');

%% theoretical convergence time
conv_times_theo = zeros(size(mu_sweep));

for i = 1:length(mu_sweep)
    conv_times_theo(i) = theo_time(N_bits, mu_sweep(i), lambda_reg)*cal_len;
end

% plot Convergence time
figure
semilogy(cal_consts, max(converge_times, 1), '.', 'MarkerSize', 25);
hold on
semilogy(mu_sweep, conv_times_theo,'MarkerSize', 12);
xline(0.1,'-b','parameter decision','FontSize',15);
ylabel('Convergence time (samples)');
set(gca, 'YScale', 'log')   % <-- THIS makes right axis logarithmic
set(gcf, 'Color', 'white')
set(gca, 'Color', 'white')
set(gca, 'XColor', 'black')
set(gca, 'YColor', 'black')
set(gca, 'FontSize', 25)
set(gca, 'GridColor', 'black')
legend('Simulated convergence times','Theoretical convergence times','Parameter decision','Color','w','textColor','k');
xlabel('\mu');
grid on;
% xlim([0.01 10^5])


