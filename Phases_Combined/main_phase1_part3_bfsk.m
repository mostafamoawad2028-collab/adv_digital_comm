%% main_phase1_part3_bfsk.m
%% PHASE 1 - Part 3: BFSK coherent vs non-coherent detection over AWGN
clear; clc; close all;

%% Parameters
num_bits = 1200000;
Eb       = 1;
EbN0_dB  = 0:1:14;
EbN0_lin = 10.^(EbN0_dB / 10);

%% Simulation + theory
[ber_coh, ber_noncoh] = simulate_bfsk_ber(num_bits, Eb, EbN0_dB);

ber_th_coh    = theoretical_ber('BFSK_COH',    EbN0_lin);
ber_th_noncoh = theoretical_ber('BFSK_NONCOH', EbN0_lin);

%% Plot
plot_ber(EbN0_dB, {ber_coh, ber_noncoh}, {ber_th_coh, ber_th_noncoh}, ...
         {'Coherent BFSK', 'Non-Coherent BFSK'}, ...
         'BFSK BER Performance: Coherent vs. Non-Coherent Detection over AWGN', [1e-6 1]);
