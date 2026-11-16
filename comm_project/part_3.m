clear; 
clc; 
close all;

%% 1. Simulation Parameters
num_bits = 1200000;                  % Total number of bits
EbN0_dB = 0:1:14;                    % SNR per bit range in dB (extended to 14 dB for BFSK)
EbN0_lin = 10.^(EbN0_dB / 10);       % Convert dB to linear scale

% Generate random binary data stream (0s and 1s)
tx_bits = randi([0 1], 1, num_bits);

%% 2. Orthogonal Baseband Signal Space Representation (Es = Eb = 1)
% BFSK uses two orthogonal frequencies f1 and f2.
% In signal space, each bit maps to one of two orthogonal basis vectors:
% Bit 0 -> s0 = [1; 0]  (Energy concentrated on frequency f1)
% Bit 1 -> s1 = [0; 1]  (Energy concentrated on frequency f2)
tx_sym = zeros(2, num_bits);
tx_sym(1, tx_bits == 0) = 1;         % Row 1 corresponds to f1
tx_sym(2, tx_bits == 1) = 1;         % Row 2 corresponds to f2

% Preallocate BER arrays
ber_coh_sim = zeros(size(EbN0_dB));
ber_noncoh_sim = zeros(size(EbN0_dB));

%% 3. AWGN Channel & Detection Loop
for i = 1:length(EbN0_dB)
    % Calculate noise variance per dimension
    % Since Es = Eb = 1, N0 = 1 / EbN0_lin -> variance sigma^2 = N0 / 2
    N0 = 1 / EbN0_lin(i);
    noise_sigma = sqrt(N0 / 2);
    
    % --- A. Coherent BFSK Detection ---
    % Real AWGN added to both orthogonal dimensions (f1 and f2)
    noise_real = noise_sigma * randn(2, num_bits);
    rx_coh = tx_sym + noise_real;
    
    % Coherent receiver compares correlator outputs (r1 vs r2)
    % Decide Bit 1 if r2 > r1, otherwise Bit 0
    rx_bits_coh = rx_coh(2, :) > rx_coh(1, :);
    ber_coh_sim(i) = sum(rx_bits_coh ~= tx_bits) / num_bits;
    
    % --- B. Non-Coherent BFSK Detection ---
    % Unknown random carrier phase theta ~ Uniform(0, 2*pi) on each symbol
    theta = 2 * pi * rand(1, num_bits);
    tx_noncoh = tx_sym .* exp(1j * theta);
    
    % Complex AWGN added to both orthogonal frequency branches
    noise_complex = noise_sigma * (randn(2, num_bits) + 1j * randn(2, num_bits));
    rx_noncoh = tx_noncoh + noise_complex;
    
    % Non-coherent receiver uses envelope/energy detector (|r1|^2 vs |r2|^2)
    % Decide Bit 1 if |r2|^2 > |r1|^2, otherwise Bit 0
    rx_bits_noncoh = abs(rx_noncoh(2, :)).^2 > abs(rx_noncoh(1, :)).^2;
    ber_noncoh_sim(i) = sum(rx_bits_noncoh ~= tx_bits) / num_bits;
end

%% 4. Theoretical BER Calculations
% Coherent BFSK Theoretical BER: Pb = Q(sqrt(Eb / N0)) = 0.5 * erfc(sqrt(EbN0 / 2))
ber_coh_theory = 0.5 * erfc(sqrt(EbN0_lin / 2));

% Non-Coherent BFSK Theoretical BER: Pb = 0.5 * exp(-Eb / (2 * N0))
ber_noncoh_theory = 0.5 * exp(-EbN0_lin / 2);

%% 5. Plotting Results (Print-Ready White Theme)
figure('Color', 'w');
semilogy(EbN0_dB, ber_coh_sim, 'bo-', 'LineWidth', 1.5, 'MarkerSize', 6); hold on;
semilogy(EbN0_dB, ber_noncoh_sim, 'rs-', 'LineWidth', 1.5, 'MarkerSize', 6);
semilogy(EbN0_dB, ber_coh_theory, 'k--', 'LineWidth', 1.5);
semilogy(EbN0_dB, ber_noncoh_theory, 'g--', 'LineWidth', 1.5);

grid on;
set(gca, 'Color', 'w', 'XColor', 'k', 'YColor', 'k');
xlabel('E_b/N_0 (dB)', 'FontSize', 12, 'FontWeight', 'bold', 'Color', 'k');
ylabel('Bit Error Rate (BER)', 'FontSize', 12, 'FontWeight', 'bold', 'Color', 'k');
title('BFSK BER Performance: Coherent vs. Non-Coherent Detection over AWGN', 'FontSize', 13, 'Color', 'k');
legend('Coherent BFSK (Sim)', 'Non-Coherent BFSK (Sim)', ...
       'Coherent BFSK (Theory)', 'Non-Coherent BFSK (Theory)', ...
       'Location', 'southwest');
ylim([1e-6 1]);