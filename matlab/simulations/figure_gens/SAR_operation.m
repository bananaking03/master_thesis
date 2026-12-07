
clear;
clc;
close all;

%% Parameters
N_bits = 6;
Vref = 1;

% Differential input voltages
Vin_plus  = 0.45;
Vin_minus = 0.72;

%% Determine which input is lower
if Vin_plus < Vin_minus
    active_DAC = "DAC+";
    Vlow = Vin_plus;
    Vhigh = Vin_minus;
    active_plus = true;
else
    active_DAC = "DAC-";
    Vlow = Vin_minus;
    Vhigh = Vin_plus;
    active_plus = false;
end

%% SAR conversion
current_code = 0;

% Store trial and accepted DAC corrections
trial_values = zeros(1,N_bits);
accepted_values = zeros(1,N_bits);

for k = 1:N_bits

    % Add next trial bit
    trial_code = current_code + 2^(N_bits-k);

    % Trial DAC correction
    trial_correction = trial_code/(2^N_bits)*Vref;

    trial_values(k) = trial_correction;

    % Comparator decision
    if Vlow + trial_correction <= Vhigh
        current_code = trial_code;
    end

    % Store accepted value
    accepted_values(k) = ...
        current_code/(2^N_bits)*Vref;

end

%% Generate waveform
% Two points per SAR cycle:
% 1. Trial value
% 2. Accepted value after comparator decision

time = 0:2*N_bits;

DAC_waveform = zeros(size(time));
DAC_waveform(1) = 0;

for k = 1:N_bits
    DAC_waveform(2*k)   = trial_values(k);
    DAC_waveform(2*k+1) = accepted_values(k);
end

% Comparator inputs
Vlow_waveform = Vlow + DAC_waveform;
Vhigh_waveform = Vhigh*ones(size(time));

% Assign differential inputs
if active_plus
    Vcomp_plus = Vlow_waveform;
    Vcomp_minus = Vhigh_waveform;
else
    Vcomp_plus = Vhigh_waveform;
    Vcomp_minus = Vlow_waveform;
end

%% Plot
figure('Color','w','Position',[100 100 1100 600]);
hold on;

% Fixed comparator input
plot(time,Vcomp_minus,'m','LineWidth',2.5);

% Moving comparator input (including trial values)
stairs(time,Vcomp_plus,'r','LineWidth',2.5);

% Mark trial values
plot(1:2:2*N_bits-1, ...
    Vcomp_plus(2:2:end-1), ...
    'ro','MarkerFaceColor','r','MarkerSize',6);

grid on;
box on;

xlabel('SAR conversion step');
ylabel('Comparator input voltage (V)');

title('Differential SAR ADC Operation','Color','k');

lgd = legend('Fixed comparator input', ...
             'Moving comparator input (trial and accepted)', ...
             'Trial values', ...
             'Location','best');

set(lgd,'Color','w', ...
        'TextColor','k', ...
        'EdgeColor','k');

set(gca,'Color','w', ...
        'XColor','k', ...
        'YColor','k', ...
        'FontSize',12);

xlim([0 2*N_bits]);
ylim([0 1.1*Vref]);

% Label trial and decision points
xticks(0:2:2*N_bits);
xticklabels(0:N_bits);

%% Results
fprintf('Active DAC: %s\n',active_DAC);
fprintf('Fixed input: %.4f V\n',Vhigh);
fprintf('Moving input: %.4f V\n',Vlow);
fprintf('Final ADC code: %s\n',dec2bin(current_code,N_bits));
fprintf('Final differential error: %.5f V\n', ...
    Vhigh-(Vlow+accepted_values(end)));
