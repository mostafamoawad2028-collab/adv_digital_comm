clear; 
clc; 
close all;

%% 1. Simulation Parameters
num_bits = 1200000;                  % Total bits (divisible by 2 for QPSK)
EbN0_dB = 0:1:12;                    % SNR per bit range in dB
EbN0_lin = 10.^(EbN0_dB / 10);       % Convert dB to linear scale
M = 4;                               % Modulation order (QPSK)
k = log2(M);                         % 2 bits per symbol

% Generate random binary data stream
tx_bits = randi([0 1], 1, num_bits);

% Reshape bits into pairs [b1; b2] for each symbol
bits_reshaped = reshape(tx_bits, k, []);

% Convert 2-bit pairs to decimal indices (0 to 3)
% Row 1 is MSB (weight 2), Row 2 is LSB (weight 1)
dec_idx = 2 * bits_reshaped(1, :) + bits_reshaped(2, :);

%% 2. Constellation Mapping (Normalized to Es = 1)
% A --- Gray Coding Mapping (Figure 2) ---
% Adjacent symbols differ by only 1 bit:
% 00 (idx 0) -> (-1 - 1j) / sqrt(2)
% 01 (idx 1) -> (-1 + 1j) / sqrt(2)
% 10 (idx 2) -> (+1 - 1j) / sqrt(2)
% 11 (idx 3) -> (+1 + 1j) / sqrt(2)
const_gray = [(-1 - 1j), (-1 + 1j), (1 - 1j), (1 + 1j)] / sqrt(2);
sym_gray = const_gray(dec_idx + 1);  % +1 for MATLAB 1-based indexing

% B --- Non-Gray (Natural Binary) Coding Mapping (Figure 3) ---
% Swapping 10 and 11 so adjacent symbols across axes differ by 2 bits:
% 00 (idx 0) -> (-1 - 1j) / sqrt(2)
% 01 (idx 1) -> (-1 + 1j) / sqrt(2)
% 10 (idx 2) -> (+1 + 1j) / sqrt(2)
% 11 (idx 3) -> (+1 - 1j) / sqrt(2)
const_nongray = [(-1 - 1j), (-1 + 1j), (1 + 1j), (1 - 1j)] / sqrt(2);
sym_nongray = const_nongray(dec_idx + 1);

% Preallocate BER arrays
ber_gray_sim = zeros(size(EbN0_dB));
ber_nongray_sim = zeros(size(EbN0_dB));

% Bit lookup table for demapping (columns correspond to indices 0, 1, 2, 3)
bit_lookup = [0 0 1 1;   % MSB
              0 1 0 1];  % LSB

%% 3. AWGN Channel & Minimum Distance Detection Loop
for i = 1:length(EbN0_dB)
    % Calculate noise variance per complex dimension
    % Since Es = 1 and k = 2, Eb = Es / k = 0.5 -> N0 = 1 / (k * EbN0_lin)
    N0 = 1 / (k * EbN0_lin(i));
    noise_sigma = sqrt(N0 / 2);
    
    % Generate identical complex AWGN noise for a fair comparison
    noise = noise_sigma * (randn(size(sym_gray)) + 1j * randn(size(sym_gray)));
    
    % --- Pass Gray-coded symbols through channel ---
    rx_gray = sym_gray + noise;
    % Compute Euclidean distance to all 4 constellation points
    dist_gray = abs(rx_gray.' - const_gray).^2;
    [~, min_idx_gray] = min(dist_gray, [], 2);
    rx_bits_gray = bit_lookup(:, min_idx_gray.');
    ber_gray_sim(i) = sum(rx_bits_gray(:) ~= tx_bits(:)) / num_bits;
    
    % --- Pass Non-Gray-coded symbols through channel ---
    rx_nongray = sym_nongray + noise;
    dist_nongray = abs(rx_nongray.' - const_nongray).^2;
    [~, min_idx_nongray] = min(dist_nongray, [], 2);
    rx_bits_nongray = bit_lookup(:, min_idx_nongray.');
    ber_nongray_sim(i) = sum(rx_bits_nongray(:) ~= tx_bits(:)) / num_bits;
end

%% 4. Theoretical BER Calculation
% Exact QPSK BER with Gray coding: Pb = Q(sqrt(2 * Eb/N0))
ber_gray_theory = 0.5 * erfc(sqrt(EbN0_lin));

% Approximate Non-Gray QPSK BER (higher bit error penalty per symbol error)
% On average, nearest-neighbor symbol errors flip 1.5 bits instead of 1 bit
ber_nongray_theory = 1.5 * ber_gray_theory;

%% 5. Plotting Results
figure('Color', 'w');
semilogy(EbN0_dB, ber_gray_sim, 'bo-', 'LineWidth', 1.5, 'MarkerSize', 6); hold on;
semilogy(EbN0_dB, ber_nongray_sim, 'rs-', 'LineWidth', 1.5, 'MarkerSize', 6);
semilogy(EbN0_dB, ber_gray_theory, 'k--', 'LineWidth', 1.5);
semilogy(EbN0_dB, ber_nongray_theory, 'g--', 'LineWidth', 1.5);

grid on;
xlabel('E_b/N_0 (dB)', 'FontSize', 12, 'FontWeight', 'bold');
ylabel('Bit Error Rate (BER)', 'FontSize', 12, 'FontWeight', 'bold');
set(gca, 'Color', 'w', 'XColor', 'k', 'YColor', 'k');
title('QPSK BER Performance: Gray vs. Non-Gray Coding over AWGN', 'Color', 'k');
legend('QPSK Gray (Sim)', 'QPSK Non-Gray (Sim)', ...
       'QPSK Gray (Theory)', 'QPSK Non-Gray (Approx. Theory)', ...
       'Location', 'southwest');
ylim([1e-6 1]);