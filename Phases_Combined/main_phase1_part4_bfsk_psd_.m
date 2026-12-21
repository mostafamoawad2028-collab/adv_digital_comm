%% main_phase1_part4_bfsk_psd.m
%% PHASE 1 - Part 4: PSD of the BFSK signal set (baseband equivalent signal)
% Handout 1.5: "Simulate the PSD of the signal set using the baseband equivalent signal."
%
% Baseband equivalent (carrier fc = (nc + 3/2)/Tb, so fi - fc = -/+ 1/(2Tb)):
%     s_l,i(t) = sqrt(2Eb/Tb) * exp(j*2*pi*(fi - fc)*t),   0 <= t <= Tb
%              = sqrt(2Eb/Tb) * exp(+/- j*pi*t/Tb)
% Both exponentials equal (-1)^k at t = k*Tb, so the phase is continuous (Sunde's FSK).
%
% Theory (equiprobable, independent bits):
%   S_B(f) = Eb/(2Tb) * [delta(f - 1/(2Tb)) + delta(f + 1/(2Tb))]
%          + 8*Eb*cos^2(pi*Tb*f) / ( pi^2 * (4*Tb^2*f^2 - 1)^2 )
% The two delta lines carry half of the total power (Eb/Tb out of 2*Eb/Tb).
%
% Requires the Signal Processing Toolbox (pwelch).
clear; clc; close all;
rng(1);

%% Parameters
Tb  = 1;  Eb = 1;
sps = 16;                    % samples per bit
fs  = sps / Tb;              % sampling frequency
Nb  = 1e5;                   % number of simulated bits

%% Baseband BFSK waveform
bits = randi([0 1], 1, Nb);
t    = (0:Nb*sps-1) / fs;
a    = repelem(2*bits - 1, sps);                  % -1 / +1 held for one bit
x    = sqrt(2*Eb/Tb) * exp(1j * pi * a .* t / Tb);

%% Welch PSD estimate (two-sided, centered)
[Pxx, f] = pwelch(x, hamming(4096), 2048, 4096, fs, 'centered');

%% Theoretical continuous part
S = 8*Eb*cos(pi*Tb*f).^2 ./ (pi^2 * (4*Tb^2*f.^2 - 1).^2);
S(abs(abs(f*Tb) - 0.5) < 1e-9) = Eb/2;            % limit value at +/- 1/(2Tb)

%% Plot
figure('Color', 'w');
plot(f*Tb, 10*log10(Pxx), f*Tb, 10*log10(S), '--', 'LineWidth', 1.2); grid on;
xlim([-4 4]); ylim([-60 20]);
xlabel('f T_b'); ylabel('PSD (dB/Hz)');
title('PSD of baseband BFSK (Sunde): Welch estimate vs. theory');
legend('Simulated (pwelch)', 'Theory (continuous part)');
saveas(gcf, 'fig_bfsk_psd.png');

%% Power bookkeeping: half of the power sits in the two spectral lines
P_total = mean(abs(x).^2);                        % = 2*Eb/Tb
fprintf('Total baseband power          : %.3f (theory 2*Eb/Tb = %.3f)\n', P_total, 2*Eb/Tb);
fprintf('Power in the two lines (theory): %.3f  (= Eb/Tb, i.e. 50 %% of total)\n', Eb/Tb);
