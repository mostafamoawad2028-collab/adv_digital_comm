%% main_phase1_part2_qpsk_gray_vs_nongray.m
%% PHASE 1 - Part 2: QPSK Gray vs Non-Gray coding over AWGN
clear; clc; close all;

%% Parameters
num_bits    = 1200000;
Eb          = 1;
EbN0_dB     = 0:1:12;
EbN0_lin    = 10.^(EbN0_dB / 10);
num_symbols = num_bits / 2;

tx_bits = randi([0 1], 1, num_bits);

%% Modulation (same bits, two mappings)
x_gray    = qpsk_modulate(tx_bits, Eb);
x_nongray = qpsk_nongray_modulate(tx_bits, Eb);

ber_gray    = zeros(size(EbN0_dB));
ber_nongray = zeros(size(EbN0_dB));

%% AWGN channel + detection (identical noise for a fair comparison)
for i = 1:length(EbN0_dB)
    N0 = Eb / EbN0_lin(i);
    n  = generate_awgn(num_symbols, N0);

    ber_gray(i)    = mean(qpsk_demodulate(x_gray + n)            ~= tx_bits);
    ber_nongray(i) = mean(qpsk_nongray_demodulate(x_nongray + n) ~= tx_bits);
end

%% Theory
ber_th_gray    = theoretical_ber('QPSK', EbN0_lin);
ber_th_nongray = theoretical_ber('QPSK_NONGRAY', EbN0_lin);

%% Plot
plot_ber(EbN0_dB, {ber_gray, ber_nongray}, {ber_th_gray, ber_th_nongray}, ...
         {'QPSK Gray', 'QPSK Non-Gray'}, ...
         'QPSK BER Performance: Gray vs. Non-Gray Coding over AWGN', [1e-6 1]);
