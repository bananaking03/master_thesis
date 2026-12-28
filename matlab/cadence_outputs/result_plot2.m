
%% ADC output analysis
clearvars -except results_file

% Nfft = 1001;
Nfft = 100;
N_bits = 10;
% N = 1001;
% k = 111;
N = 100;
k = 11;

Ts = 11e-9;
Fs = 1/Ts;
f0 = k/N*Fs;

% results_file = 'results_done_matdeltareg_dis_va.csv';
% results_file = 'results_done_matdeltareg_va.csv';
% results_file = 'results_done_dis_va.csv';
% results_file = 'results_done_ideal_va.csv';
% results_file = 'results_done_ideal_10M_va.csv';
% results_file = 'results_done_ideal_10M2_va.csv';
results_file = 'results_done_mis_va.csv';

% [results, timestamps] = read_histogram(results_file);
data = readtable(results_file, ...
        'VariableNamingRule', 'preserve');

% First column contains timestamps
timestamps = data{:,1};
results = data{:,2};

%% Remove duplicate timestamps

[~, idx] = unique(timestamps, 'stable');

data = data(idx,:);
timestamps = timestamps(idx);

%% Determine histogram size

N_bins = width(data) - 1;
N_times = height(data);

% flip collumns
% results(:,:) = results(:,[2 1]);

%% Extract output

out = double(results(1:2:end,1));
time = timestamps(1:2:end)*1e-9 - 11*10^(-9)+0.0503e-09;
out = out(2:Nfft+1);
time = time(2:Nfft+1);
timestamps = timestamps(3:(Nfft+1)*2);

% Convert to signed 10-bit two's complement
out(out >= 2^(N_bits-1)) = ...
    out(out >= 2^(N_bits-1)) - 2^N_bits;

% Remove DC offset for spectral analysis
out_ac = out - mean(out);

%% Sampling information

dt = mean(diff(time));
% Fs = 1/dt;

N = length(out);

% Use the actual number of samples if Nfft is too small
if Nfft < N
    warning('Nfft is smaller than the number of samples. Increasing Nfft.');
    Nfft = 2^nextpow2(N);
end

fprintf('\n========== ADC INFORMATION ==========\n');
fprintf('Number of samples: %d\n', N);
fprintf('Sampling frequency: %.6f MHz\n', Fs/1e6);
fprintf('Sampling period: %.6f ns\n', dt*1e9);
fprintf('Observation time: %.6f us\n', (time(end)-time(1))*1e6);
fprintf('Number of input cycles: %.8f\n', N*f0/Fs);

%% Time-domain measurements

DC_offset = mean(out);
RMS_value = rms(out_ac);
Peak_value = max(abs(out_ac));
Peak_to_peak = max(out) - min(out);

% Check for ADC clipping
max_code = 2^(N_bits-1)-1;
min_code = -2^(N_bits-1);

clipped_samples = sum(out >= max_code | out <= min_code);

fprintf('\n========== TIME DOMAIN ==========\n');
fprintf('DC offset: %.4f LSB\n', DC_offset);
fprintf('AC RMS: %.4f LSB\n', RMS_value);
fprintf('Peak amplitude: %.4f LSB\n', Peak_value);
fprintf('Peak-to-peak: %.4f LSB\n', Peak_to_peak);
fprintf('Clipped samples: %d (%.4f%%)\n', ...
    clipped_samples, 100*clipped_samples/N);

%% FFT

N = length(out);

% Fs = 1/mean(diff(time));

% Actual input frequency used in the simulation
% f0_actual = 10e6;
f0_actual = k/N*Fs;

% Frequency required for coherent sampling, was 10.08082826264645M
f0_coherent = k*Fs/N;

fprintf('\n========== COHERENCY CHECK ==========\n');
fprintf('Actual input frequency: %.6f MHz\n', f0_actual/1e6);
fprintf('Coherent frequency: %.6f MHz\n', f0_coherent/1e6);
fprintf('Frequency difference: %.3f Hz\n', ...
    f0_actual-f0_coherent);
fprintf('Actual number of cycles: %.8f\n', ...
    N*f0_actual/Fs);

% Use the actual frequency for the moment
f0 = f0_actual;

Y = fft(out - mean(out), N);

frequency = (0:N-1)*Fs/N;
magnitudeSpectrum = abs(Y)/N;

%% Single-sided power spectrum
P2 = abs(Y).^2/N^2;
P1 = P2(1:floor(N/2)+1);

% Correct scaling for odd and even FFT lengths
if mod(N,2) == 0
    P1(2:end-1) = 2*P1(2:end-1);
else
    P1(2:end) = 2*P1(2:end);
end

frequency_single = (0:N/2)*Fs/N;

%% SNDR calculation
% fundamental_bin = 112;
fundamental_bin = 12;
signal_power = P1(fundamental_bin);

harmonic_bins = [];

for h = 2:floor((Fs/2)/f0)
    bin = round(h*f0/(Fs/N))+1;

    if bin <= length(P1)
        harmonic_bins(end+1) = bin;
    end
end

all_bins = 1:length(P1);
noise_distortion_bins = setdiff(all_bins, [1 fundamental_bin]);
noise_bins = setdiff(noise_distortion_bins, harmonic_bins);

noise_power = sum(P1(noise_bins));
distortion_power = sum(P1(harmonic_bins));

SNDR = 10*log10(signal_power/(noise_power+distortion_power));
SNR = 10*log10(signal_power/noise_power);
THD = 10*log10(distortion_power/signal_power);

fprintf('\nSNDR: %.2f dB\n', SNDR);
fprintf('SNR:  %.2f dB\n', SNR);
fprintf('THD:  %.2f dB\n', THD);
fprintf('ENOB: %.2f bits\n', (SNDR-1.76)/6.02);

magnitude_dis = magnitudeSpectrum;

%% Plot time-domain signal
figure;
plot(timestamps(1:2:end), out, 'o-');
grid on;
xlabel('Time');
ylabel('ADC output');
title('ADC output');
% xlim([12 112])

%% Plot full FFT
figure;
plot(frequency, magnitudeSpectrum);
grid on;
xlabel('Frequency (Hz)');
ylabel('Magnitude');
title('ADC output spectrum');
xlim([0 Fs/2]);

%% Plot single-sided spectrum in dB
figure;
plot(frequency_single, 10*log10(P1 + eps),'.');
grid on;
xlabel('Frequency (Hz)');
ylabel('Power (dB)');
title('Single-sided power spectrum');
xlim([0 Fs/2]);


%% IDEAL ADC COMPARISON
% Generate a perfect 10-bit ADC output using the same sampling conditions

fprintf('\n\n========== IDEAL ADC COMPARISON ==========\n');

%% Generate ideal input

ideal_time = (0:N-1)/Fs;

% Coherent input frequency: 110 cycles over N samples
ideal_f0 = k*Fs/N;

% Full-scale sine wave for a signed 10-bit ADC
% ideal_input = (2^(N_bits-1)-1)*sin(2*pi*ideal_f0*(ideal_time + 1.074*10^-9));
ideal_input = (2^(N_bits-1)-1)*sin(2*pi*ideal_f0*(time));

% Ideal quantization
ideal_out = round(ideal_input);

% Saturate to the signed 10-bit range
ideal_out = max(min(ideal_out, 2^(N_bits-1)-1), ...
    -2^(N_bits-1));

%% Ideal ADC FFT

ideal_Y = fft(ideal_out - mean(ideal_out), N);

ideal_frequency = (0:N-1)*Fs/N;
ideal_magnitudeSpectrum = abs(ideal_Y)/N;

% Single-sided power spectrum
ideal_P2 = abs(ideal_Y).^2/N^2;
ideal_P1 = ideal_P2(1:floor(N/2)+1);

% Correct scaling for odd and even FFT lengths
if mod(N,2) == 0
    ideal_P1(2:end-1) = 2*ideal_P1(2:end-1);
else
    ideal_P1(2:end) = 2*ideal_P1(2:end);
end

ideal_frequency_single = (0:N/2)*Fs/N;

%% Ideal SNDR calculation

ideal_fundamental_bin = round(ideal_f0/(Fs/N))+1;

ideal_signal_power = ideal_P1(ideal_fundamental_bin);

ideal_all_bins = 1:length(ideal_P1);

ideal_noise_distortion_bins = setdiff(ideal_all_bins, ...
    [1 ideal_fundamental_bin]);

ideal_noise_distortion_power = ...
    sum(ideal_P1(ideal_noise_distortion_bins));

ideal_SNDR = 10*log10(ideal_signal_power / ...
    ideal_noise_distortion_power);

ideal_ENOB = (ideal_SNDR-1.76)/6.02;

%% Ideal ADC results

fprintf('Number of samples: %d\n', N);
fprintf('Input frequency: %.6f MHz\n', ideal_f0/1e6);
fprintf('Number of input cycles: %.0f\n', 111);
fprintf('Fundamental bin: %d\n', ideal_fundamental_bin);

fprintf('\nIdeal ADC SNDR: %.2f dB\n', ideal_SNDR);
fprintf('Ideal ADC ENOB: %.2f bits\n', ideal_ENOB);

%% Comparison

fprintf('\n========== SNDR COMPARISON ==========\n');
fprintf('Simulated ADC SNDR: %.2f dB\n', SNDR);
fprintf('Ideal ADC SNDR:     %.2f dB\n', ideal_SNDR);
fprintf('Difference:         %.2f dB\n', ideal_SNDR-SNDR);

%% Plot ideal time-domain signal

figure;
plot(ideal_time*1e6, ideal_out, 'o-');
grid on;
xlabel('Time (us)');
ylabel('ADC output (LSB)');
title('Ideal 10-bit ADC output');
set(gca, 'Color', 'w');
set(gcf, 'Color', 'w');
% xlim([0 0.1])

%% Plot ideal FFT

figure;
plot(ideal_frequency, ideal_magnitudeSpectrum);
grid on;
xlabel('Frequency (Hz)');
ylabel('Magnitude');
title('Ideal ADC output spectrum');
xlim([0 Fs/2]);
set(gca, 'Color', 'w');
set(gcf, 'Color', 'w');

%% Plot ideal single-sided spectrum

figure;
plot(ideal_frequency_single, 10*log10(ideal_P1 + eps));
grid on;
xlabel('Frequency (Hz)');
ylabel('Power (dB)');
title(sprintf('Ideal ADC spectrum - SNDR = %.2f dB', ideal_SNDR));
xlim([0 Fs/2]);
set(gca, 'Color', 'w');
set(gcf, 'Color', 'w');

%% different way 
SNDR = calculate_SNDR(out_ac,ideal_input,N)
SNDR = calculate_SNDR(ideal_input,out_ac,N)

%% Calculate compensated dis

results_file = 'results_done_matdeltareg_dis_va.csv';
data = readtable(results_file, ...
        'VariableNamingRule', 'preserve');

timestamps = data{:,1};
results = data{:,2};

[~, idx] = unique(timestamps, 'stable');

data = data(idx,:);
timestamps = timestamps(idx);

N_bins = width(data) - 1;
N_times = height(data);

out = double(results(1:2:end,1));
time = timestamps(1:2:end)*1e-9 - 11*10^(-9)+0.0503e-09;
out = out(2:Nfft+1);
time = time(2:Nfft+1);
timestamps = timestamps(3:(Nfft+1)*2);

% Convert to signed 10-bit two's complement
out(out >= 2^(N_bits-1)) = ...
    out(out >= 2^(N_bits-1)) - 2^N_bits;

% Remove DC offset for spectral analysis
out_ac = out - mean(out);

dt = mean(diff(time));
% Fs = 1/dt;

N = length(out);

% Use the actual number of samples if Nfft is too small
if Nfft < N
    warning('Nfft is smaller than the number of samples. Increasing Nfft.');
    Nfft = 2^nextpow2(N);
end
N = length(out);

% Fs = 1/mean(diff(time));

% Actual input frequency used in the simulation
% f0_actual = 10e6;
f0_actual = k/N*Fs;

% Frequency required for coherent sampling, was 10.08082826264645M
f0_coherent = k*Fs/N;

% Use the actual frequency for the moment
f0 = f0_actual;

Y = fft(out - mean(out), N);

frequency = (0:N-1)*Fs/N;
magnitudeSpectrum = abs(Y)/N;
magnitude_dis_comp = magnitudeSpectrum;

%% Calculate mismatch result

results_file = 'results_done_mis_va.csv';
data = readtable(results_file, ...
        'VariableNamingRule', 'preserve');

timestamps = data{:,1};
results = data{:,2};

[~, idx] = unique(timestamps, 'stable');

data = data(idx,:);
timestamps = timestamps(idx);

N_bins = width(data) - 1;
N_times = height(data);

out = double(results(1:2:end,1));
time = timestamps(1:2:end)*1e-9 - 11*10^(-9)+0.0503e-09;
out = out(2:Nfft+1);
time = time(2:Nfft+1);
timestamps = timestamps(3:(Nfft+1)*2);

% Convert to signed 10-bit two's complement
out(out >= 2^(N_bits-1)) = ...
    out(out >= 2^(N_bits-1)) - 2^N_bits;

% Remove DC offset for spectral analysis
out_ac = out - mean(out);

dt = mean(diff(time));
% Fs = 1/dt;

N = length(out);

% Use the actual number of samples if Nfft is too small
if Nfft < N
    warning('Nfft is smaller than the number of samples. Increasing Nfft.');
    Nfft = 2^nextpow2(N);
end
N = length(out);

% Fs = 1/mean(diff(time));

% Actual input frequency used in the simulation
% f0_actual = 10e6;
f0_actual = k/N*Fs;

% Frequency required for coherent sampling, was 10.08082826264645M
f0_coherent = k*Fs/N;

% Use the actual frequency for the moment
f0 = f0_actual;

Y = fft(out - mean(out), N);

frequency = (0:N-1)*Fs/N;
magnitudeSpectrum = abs(Y)/N;
magnitude_mismatch = magnitudeSpectrum;

%% Plot together
figure;
plot(ideal_frequency, ideal_magnitudeSpectrum,'.','MarkerSize',10);
hold on
plot(frequency, magnitude_dis,'.','MarkerSize',10);
plot(frequency, magnitude_dis_comp,'.','MarkerSize',10);
plot(frequency, magnitude_mismatch,'.','MarkerSize',10);
grid on;
xlabel('Frequency (Hz)');
ylabel('Magnitude');
title('Ideal ADC output spectrum');
xlim([0 Fs/2]);
set(gca, 'Color', 'w');
set(gcf, 'Color', 'w');
set(gca, 'YScale', 'log')   % <-- THIS makes right axis logarithmic
set(gcf, 'Color', 'white')
set(gca, 'Color', 'white')
set(gca, 'XColor', 'black')
set(gca, 'YColor', 'black')
set(gca, 'GridColor', 'black')
legend('ideal','distortion added','distortion compensated','mismatch added')