% clear; close all; clc;
% change to differantial system!!!!! Check distortie
Vhigh = 1;
Vlow = -1;
N_bits =10; % probeer meer bits
N_bits_algo = 8;
N_bits_caps = 14; 
cal_cycles = 100000;
N = (2048*2^-3) - 1; % fft size
% N = 100;
fs = 48000;  % coherent sampling
% fs = 1/(11*10^9);
f0 = (13/N)*fs;
% f0 = (11/N)*fs;
f1 = (15.24532/N)*fs;
% f1 = f0;
LSC = 10^-15; % least signifigant capacitance
% LSC = 10^-18;
mismatch_LSC = 0.1;
% mismatch_LSC = 0;
% cal_len = 5000000;  % need increase for more bits
cal_len = 10000;
% cal_len = 10001
% N = 2048*2^4; % fft size
analyze_spesific = 1;
cal_cutoff = 0;
lambda_reg = 0.1;
cal_const = 0.001;

N_sweep = 10;
a = linspace(1, 0.4,N_sweep)';
non_lin_parameters = [zeros(N_sweep,1) a zeros(N_sweep,1) 1-a];

save_video = true;

L = 2^N_bits;
L_algo = 2^N_bits_algo;
L_tot = 2^N_bits_caps;
N_bits_extra = N_bits_caps-N_bits;
Vinc = (Vhigh - Vlow) / L_algo; % 1 LSB
LSB = (Vhigh - Vlow) / L;

% cal_consts = [8*10^(-5) 9*10^(-5) 10^(-4) 2*10^(-4) 3*10^(-4) 4*10^(-4)];
% cal_consts = [10^(-3) 10^(-4) 10^(-5) 10^(-6) 10^(-7) 10^(-8)];
% cal_consts = logspace(-3, 0, 6)';
% cal_consts = [0.1];

to_dB = @(x) 20*log10(abs(x) + eps);  % Safe dB conversion

% % % --- Create ideal thresholds ---
ideal_thresholds = linspace(Vlow, Vhigh, L+1)';
ideal_thresholds = ideal_thresholds(2:end-1);

% Create the caps
caps = derrive_caps(N_bits_caps,mismatch_LSC,LSC);

% thresholds from caps
DAC_select = 1:2^N_bits_extra:L_tot;
% init_thresholds = cap_to_thr(caps(1:N_bits+1),Vlow,Vhigh);
pos_thresholds = cap_to_thr(caps,Vlow,Vhigh); % possible thresholds
init_thresholds = pos_thresholds(DAC_select);
[~, idx] = min(abs(pos_thresholds(:) - ideal_thresholds(:).'), [], 1);
best_thresholds = pos_thresholds(idx);

% Preallocate storage
num_cases = N_sweep;
thresholds = zeros(L-1, (cal_cycles+1)*num_cases);
SNDRs_cases = zeros(num_cases,1);
SNDRs = zeros(cal_cycles,1);

% analog_in = 0.5 + 0.5*sin(2*pi*20*t);
t = (0:1/fs:(cal_len-1)/fs)';
analog_in =sin(2*pi*f1*t);
% analog_in = mod(t,1);

t = (0:1/fs:(cal_len-1)/fs)';
analog_in2 =sin(2*pi*f0*t);
%% 

[ideal_digi_out] = flash_adc(analog_in2,N_bits,Vhigh,Vlow,ideal_thresholds);

[best_digi_out] = flash_adc(analog_in2,N_bits,Vhigh,Vlow,best_thresholds);

[initial_digi_out] = flash_adc(analog_in2,N_bits,Vhigh,Vlow,init_thresholds);
%% 

% Run calibration for each calibration constant
for i = 1:num_cases
    non_lin_parameter = non_lin_parameters(i,:);
    
    % % Call your calibration function
    % [digi_out, SNDRs] = SAR_adc_dither_sim(analog_in, cal_len, cal_cycles, ...
    %     cal_constant, cal_cutoff, init_thresholds(2:end), pos_thresholds, Vhigh, Vlow, Vinc, N_bits, non_lin_parameters,N, analog_in2);

    % Call your calibration function
    [digi_out, SNDRs,last_thresholds, DAC_select] = SAR_adc_full_un_dither_sim_simple(analog_in, cal_len, cal_cycles, ...
        cal_constant, cal_cutoff, init_thresholds(2:end), ...
        Vhigh, Vlow, Vinc, N_bits, non_lin_parameter,lambda_reg, N, analog_in2, pos_thresholds, ...
        L_algo,L_tot,N_bits_extra);

    figure;
    plot(SNDRs);

    figure;
    final_INL = (last_thresholds(1:end-1)-ideal_thresholds)/LSB;
    plot(final_INL);
    xlabel('threshold')
    ylabel('INL error')

    SNDRs_cases(i) = SNDRs(cal_cycles); 
end
%% 

% Plot SNDRs
figure;
semilogx(a, SNDRs_cases, '*');
hold on;
yline(calculate_SNDR(initial_digi_out,analog_in2,N), '--r', 'initial SNDR');
yline(calculate_SNDR(ideal_digi_out,analog_in2,N), '--r', 'ideal SNDR');
yline(calculate_SNDR(best_digi_out,analog_in2,N), '--r', 'best SNDR');
xlabel('a');
ylabel('SNDR achieved in last iteration (dB)');
title('SNDR for each cal constant');
grid on;
hold off;

%% extract delta_regs
delta_regs = zeros(L_algo,1);

delta_regs(1) = DAC_select(1);
for i=(1:255)
    delta_regs(i) = DAC_select(i*4+1) - DAC_select((i-1)*4+1);
end

%% Generate delta_thresholds.hex

% Vector containing the exact number of activated DAC elements
% Replace this with your actual vector
dac_count_vector = delta_regs;

% Verilog parameters
DAC_EXTRA_DATA_WIDTH = 4;
ALGO_DATA_WIDTH = 8;
DAC_CTRL_WIDTH = 10;

EXTRA_WIDTH_FROM_ALGO_TO_DAC = ...
    DAC_EXTRA_DATA_WIDTH + DAC_CTRL_WIDTH - ALGO_DATA_WIDTH;

NUM_HIST = 2^ALGO_DATA_WIDTH;

% Width of delta_thresholds_reg
REG_WIDTH = EXTRA_WIDTH_FROM_ALGO_TO_DAC + 2;

% Maximum representable value
MAX_VALUE = 2^REG_WIDTH - 1;

%% Write hexadecimal file

filename = 'delta_thresholds.hex';

fid = fopen(filename, 'w');

assert(fid ~= -1, 'Could not open output file.');

for i = 1:NUM_HIST
    fprintf(fid, '%02X\n', uint32(dac_count_vector(i)));
end


fclose(fid);

fprintf('Generated %s with %d threshold values.\n', ...
    filename, NUM_HIST);