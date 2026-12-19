%% main_phase1_part1_awgn_modulations.m
%% PHASE 1 - Part 1: BPSK, QPSK, 8PSK, 16-QAM over AWGN
clear; clc; close all;

%% Parameters
num_bits = 120000;            % divisible by 1, 2, 3 and 4
Eb       = 1;
EbN0_dB  = 0:1:12;
EbN0_lin = 10.^(EbN0_dB / 10);

schemes = {'BPSK', 'QPSK', '8PSK', '16QAM'};
labels  = {'BPSK', 'QPSK', '8PSK', '16-QAM'};

%% Simulation + theory
ber_sim    = cell(1, numel(schemes));
ber_theory = cell(1, numel(schemes));
for s = 1:numel(schemes)
    ber_sim{s}    = simulate_ber_awgn(schemes{s}, num_bits, Eb, EbN0_dB);
    ber_theory{s} = theoretical_ber(schemes{s}, EbN0_lin);
end

%% Plot
plot_ber(EbN0_dB, ber_sim, ber_theory, labels, ...
         'BER Performance Comparison over AWGN Channel', [1e-5 1]);
