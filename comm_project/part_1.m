clear; 
clc; 
close all;

%% 1. Simulation Parameters
EbN0_dB = 0:1:12;                   % Range of Eb/N0 in dB
EbN0_lin = 10.^(EbN0_dB / 10);      % Linear Eb/N0
num_bits = 120000;                  % Must be divisible by 1, 2, 3, and 4 (LCM = 12)

% Generate random input bit stream
tx_bits = randi([0 1], 1, num_bits);

% Preallocate BER arrays
ber_sim_bpsk  = zeros(size(EbN0_dB));
ber_sim_qpsk  = zeros(size(EbN0_dB));
ber_sim_8psk  = zeros(size(EbN0_dB));
ber_sim_16qam = zeros(size(EbN0_dB));

%% ========================================================================
%  2. MAPPER (Baseband Equivalent Symbols - Exact Figure 2 Constellations)
%  ========================================================================

% --- A. BPSK (1 bit/symbol: 0 -> -1, 1 -> +1), Es = Eb = 1 ---
sym_bpsk = 2 * tx_bits - 1;

% --- B. QPSK (2 bits/symbol: b0->I, b1->Q), Normalized so Es = 1 (Eb = 0.5) ---
bits_qpsk = reshape(tx_bits, 2, []);
I_qpsk = 2 * bits_qpsk(1, :) - 1;
Q_qpsk = 2 * bits_qpsk(2, :) - 1;
sym_qpsk = (I_qpsk + 1j * Q_qpsk) / sqrt(2);

% --- C. 8PSK (3 bits/symbol: exact Figure 2 circle mapping), Es = 1 (Eb = 1/3) ---
% Angles: 000->0, 001->pi/4, 011->pi/2, 010->3pi/4, 110->pi, 111->5pi/4, 101->3pi/2, 100->7pi/4
bits_8psk = reshape(tx_bits, 3, []);
dec_8psk  = bits_8psk(1,:)*4 + bits_8psk(2,:)*2 + bits_8psk(3,:); % 0 to 7
map_8psk_angles = [0, pi/4, 3*pi/4, pi/2, 7*pi/4, 3*pi/2, pi, 5*pi/4];
const_8psk = exp(1j * map_8psk_angles);
sym_8psk = const_8psk(dec_8psk + 1);

% --- D. 16-QAM (4 bits/symbol: b0b1->I, b2b3->Q), Normalized by sqrt(10) so Es = 1 (Eb = 0.25) ---
% Figure 2 I-axis: 00->-3, 01->-1, 11->+1, 10->+3
% Figure 2 Q-axis: 00->-3, 01->-1, 11->+1, 10->+3
bits_16qam = reshape(tx_bits, 4, []);
I_idx = bits_16qam(1,:)*2 + bits_16qam(2,:); % 00->0, 01->1, 10->2, 11->3
Q_idx = bits_16qam(3,:)*2 + bits_16qam(4,:);
gray_levels = [-3, -1, 3, 1];                % Maps index 0->-3, 1->-1, 2(10)->+3, 3(11)->+1
I_16qam = gray_levels(I_idx + 1);
Q_16qam = gray_levels(Q_idx + 1);
sym_16qam = (I_16qam + 1j * Q_16qam) / sqrt(10);

%% ========================================================================
%  3. CHANNEL (AWGN using randn) & DEMAPPER LOOP
%  ========================================================================
% Note: Since all constellations are normalized to Es = 1:
% N0 = 1 / (k * EbN0_lin), where k = log2(M) bits/symbol.
% Complex noise variance = N0, so real/imag noise std = sqrt(N0 / 2).

for idx = 1:length(EbN0_dB)
    ebno = EbN0_lin(idx);
    
    % --- 1. BPSK (k = 1) ---
    N0_bpsk = 1 / (1 * ebno);
    noise_bpsk = sqrt(N0_bpsk / 2) * randn(size(sym_bpsk)); % Real channel noise
    rx_bpsk = sym_bpsk + noise_bpsk;
    rx_bits_bpsk = rx_bpsk > 0;
    ber_sim_bpsk(idx) = sum(rx_bits_bpsk ~= tx_bits) / num_bits;
    
    % --- 2. QPSK (k = 2) ---
    N0_qpsk = 1 / (2 * ebno);
    noise_qpsk = sqrt(N0_qpsk / 2) * (randn(size(sym_qpsk)) + 1j * randn(size(sym_qpsk)));
    rx_qpsk = sym_qpsk + noise_qpsk;
    rx_bits_qpsk = zeros(size(bits_qpsk));
    rx_bits_qpsk(1, :) = real(rx_qpsk) > 0;
    rx_bits_qpsk(2, :) = imag(rx_qpsk) > 0;
    ber_sim_qpsk(idx) = sum(rx_bits_qpsk(:) ~= tx_bits(:)) / num_bits;
    
    % --- 3. 8PSK (k = 3) - Minimum Euclidean Distance Demapper ---
    N0_8psk = 1 / (3 * ebno);
    noise_8psk = sqrt(N0_8psk / 2) * (randn(size(sym_8psk)) + 1j * randn(size(sym_8psk)));
    rx_8psk = sym_8psk + noise_8psk;
    % Distance matrix: [8 constellation points x N symbols]
    dist_8psk = abs(rx_8psk - const_8psk.');
    [~, min_idx_8psk] = min(dist_8psk, [], 1);
    dec_rx_8psk = min_idx_8psk - 1;
    rx_bits_8psk = [bitget(dec_rx_8psk, 3); bitget(dec_rx_8psk, 2); bitget(dec_rx_8psk, 1)];
    ber_sim_8psk(idx) = sum(rx_bits_8psk(:) ~= tx_bits(:)) / num_bits;
    
    % --- 4. 16-QAM (k = 4) - Threshold Demapper ---
    N0_16qam = 1 / (4 * ebno);
    noise_16qam = sqrt(N0_16qam / 2) * (randn(size(sym_16qam)) + 1j * randn(size(sym_16qam)));
    rx_16qam = sym_16qam + noise_16qam;
    
    % Rescale back by sqrt(10) so decision thresholds are at -2, 0, +2
    I_rx = real(rx_16qam) * sqrt(10);
    Q_rx = imag(rx_16qam) * sqrt(10);
    
    rx_bits_16qam = zeros(size(bits_16qam));
    % Decode I bits (b0, b1): >0 -> b0=1; |I|<2 -> b1=1
    rx_bits_16qam(1, :) = I_rx > 0;
    rx_bits_16qam(2, :) = abs(I_rx) < 2;
    % Decode Q bits (b2, b3): >0 -> b2=1; |Q|<2 -> b3=1
    rx_bits_16qam(3, :) = Q_rx > 0;
    rx_bits_16qam(4, :) = abs(Q_rx) < 2;
    
    ber_sim_16qam(idx) = sum(rx_bits_16qam(:) ~= tx_bits(:)) / num_bits;
end

%% ========================================================================
%  4. THEORETICAL BER / TIGHT UPPER BOUNDS
%  ========================================================================
% Q(x) = 0.5 * erfc(x / sqrt(2))
Q_func = @(x) 0.5 * erfc(x / sqrt(2));

ber_th_bpsk  = Q_func(sqrt(2 * EbN0_lin));
ber_th_qpsk  = Q_func(sqrt(2 * EbN0_lin));
ber_th_8psk  = (2/3) * Q_func(sqrt(6 * EbN0_lin) * sin(pi/8));   % Tight upper bound
ber_th_16qam = (3/4) * Q_func(sqrt((4/5) * EbN0_lin));          % Tight upper bound

%% ========================================================================
%  5. PLOTTING ALL 4 SCHEMES ON ONE GRAPH
%  ========================================================================
figure('Color', 'w');
semilogy(EbN0_dB, ber_sim_bpsk, 'bo-', 'LineWidth', 1.5, 'MarkerSize', 6); hold on;
semilogy(EbN0_dB, ber_sim_qpsk, 'gs-', 'LineWidth', 1.5, 'MarkerSize', 6);
semilogy(EbN0_dB, ber_sim_8psk, 'm^-', 'LineWidth', 1.5, 'MarkerSize', 6);
semilogy(EbN0_dB, ber_sim_16qam, 'cd-', 'LineWidth', 1.5, 'MarkerSize', 6);

semilogy(EbN0_dB, ber_th_bpsk, 'k--', 'LineWidth', 1.5);
semilogy(EbN0_dB, ber_th_qpsk, 'r--', 'LineWidth', 1.5);
semilogy(EbN0_dB, ber_th_8psk, 'y--', 'LineWidth', 1.5);
semilogy(EbN0_dB, ber_th_16qam, 'b--', 'LineWidth', 1.5); % Changed from white to blue dashed for white background

grid on;
set(gca, 'Color', 'w', 'XColor', 'k', 'YColor', 'k', 'GridColor', [0.8 0.8 0.8]);
xlabel('E_b/N_0 (dB)', 'FontSize', 12, 'FontWeight', 'bold', 'Color', 'k');
ylabel('Bit Error Rate (BER)', 'FontSize', 12, 'FontWeight', 'bold', 'Color', 'k');
title('BER Performance Comparison over AWGN Channel', 'FontSize', 13, 'Color', 'k');

lgd = legend('BPSK (Sim)', 'QPSK (Sim)', '8PSK (Sim)', '16-QAM (Sim)', ...
             'BPSK (Theory)', 'QPSK (Theory)', '8PSK (Theory)', '16-QAM (Theory)', ...
             'Location', 'southwest');
set(lgd, 'Color', 'w', 'TextColor', 'k', 'EdgeColor', 'k');
ylim([1e-5 1]);