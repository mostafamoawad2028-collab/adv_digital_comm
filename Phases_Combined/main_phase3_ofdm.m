%% main_phase3_ofdm.m
% Digital Communications - Project Part 3
% OFDM System Performance: BPSK & 16-QAM over Flat and Frequency-Selective
% Rayleigh Channels (Uncoded vs. Rate 1/5 Repetition Coded + Interleaved)
clear; clc; close all;
rng(1); % Fixed seed for reproducible results

%% 1. OFDM & Simulation Parameters
cfg.N_fft         = 256;       % Number of OFDM subcarriers
cfg.N_cp          = 64;        % Cyclic prefix length (>= L_taps - 1)
cfg.L_taps        = 16;        % Multipath taps for frequency-selective channel
cfg.rep_factor    = 5;         % Rate 1/5 repetition code
cfg.num_ofdm_syms = 4000;      % OFDM symbols per SNR point (~1M BPSK / ~4M 16-QAM bits)
cfg.Eb            = 1;         % Normalized information bit energy
cfg.EbN0_dB       = 0:2:30;    % SNR range (matches Part 2)

EbN0_dB  = cfg.EbN0_dB;
EbN0_lin = 10.^(EbN0_dB / 10);

%% 2. Run All 8 Required Cases (4 Combinations x Uncoded/Coded)
fprintf('--- Simulating BPSK OFDM ---\n');
ber_bpsk_flat_unc = simulate_ofdm_ber('BPSK',  'flat',           false, cfg);
ber_bpsk_flat_cod = simulate_ofdm_ber('BPSK',  'flat',           true,  cfg);
ber_bpsk_fs_unc   = simulate_ofdm_ber('BPSK',  'freq_selective', false, cfg);
ber_bpsk_fs_cod   = simulate_ofdm_ber('BPSK',  'freq_selective', true,  cfg);

fprintf('--- Simulating 16-QAM OFDM ---\n');
ber_qam_flat_unc  = simulate_ofdm_ber('16QAM', 'flat',           false, cfg);
ber_qam_flat_cod  = simulate_ofdm_ber('16QAM', 'flat',           true,  cfg);
ber_qam_fs_unc    = simulate_ofdm_ber('16QAM', 'freq_selective', false, cfg);
ber_qam_fs_cod    = simulate_ofdm_ber('16QAM', 'freq_selective', true,  cfg);
fprintf('All Part 3 simulations complete!\n');

%% 3. Part 2 Theoretical Uncoded Rayleigh Reference Curves
ber_theory_bpsk = 0.5 * (1 - sqrt(EbN0_lin ./ (1 + EbN0_lin)));

rayleigh_term   = @(c) 0.5 * (1 - sqrt((c^2 * EbN0_lin) ./ (1 + c^2 * EbN0_lin)));
ber_theory_16qam = (3/4) * rayleigh_term(sqrt(2/5)) ...
                 + (2/4) * rayleigh_term(3 * sqrt(2/5)) ...
                 - (1/4) * rayleigh_term(5 * sqrt(2/5));

%% 4. Figure 1: BPSK OFDM (Flat vs. Frequency-Selective, Uncoded vs. Coded)
figure('Name', 'Part 3 - BPSK OFDM Performance', 'Color', 'w', 'Position', [80 120 820 550]);
semilogy(EbN0_dB, ber_bpsk_flat_unc, 'b-',  'LineWidth', 1.5, 'MarkerSize', 6); hold on;
semilogy(EbN0_dB, ber_bpsk_flat_cod, 'b--', 'LineWidth', 1.5, 'MarkerSize', 6);
semilogy(EbN0_dB, ber_bpsk_fs_unc,   'r-',  'LineWidth', 1.5, 'MarkerSize', 6);
semilogy(EbN0_dB, ber_bpsk_fs_cod,   'r--',  'LineWidth', 1.8, 'MarkerSize', 7);
semilogy(EbN0_dB, ber_theory_bpsk,   'k:',   'LineWidth', 1.6);

grid on; set(gca, 'FontSize', 11);
xlabel('E_b / N_0 (dB)', 'FontSize', 12, 'FontWeight', 'bold');
ylabel('Bit Error Rate (BER)', 'FontSize', 12, 'FontWeight', 'bold');
title('OFDM BPSK BER: Flat vs. Frequency-Selective Fading (Uncoded & Coded)', 'FontSize', 13);
legend('Flat Fading - Uncoded', ...
       'Flat Fading - Coded (Rate 1/5 + 16x16 Interleaver)', ...
       'Freq-Selective - Uncoded', ...
       'Freq-Selective - Coded (Rate 1/5 + 16x16 Interleaver)', ...
       'Theoretical Rayleigh (Uncoded Ref)', ...
       'Location', 'southwest', 'FontSize', 9.5);
ylim([1e-5 1]); xlim([0 30]);

%% 5. Figure 2: 16-QAM OFDM (Flat vs. Frequency-Selective, Uncoded vs. Coded)
figure('Name', 'Part 3 - 16-QAM OFDM Performance', 'Color', 'w', 'Position', [130 90 820 550]);
semilogy(EbN0_dB, ber_qam_flat_unc, 'b-',  'LineWidth', 1.5, 'MarkerSize', 6); hold on;
semilogy(EbN0_dB, ber_qam_flat_cod, 'b--', 'LineWidth', 1.5, 'MarkerSize', 6);
semilogy(EbN0_dB, ber_qam_fs_unc,   'r-',  'LineWidth', 1.5, 'MarkerSize', 6);
semilogy(EbN0_dB, ber_qam_fs_cod,   'r--',  'LineWidth', 1.8, 'MarkerSize', 7);
semilogy(EbN0_dB, ber_theory_16qam, 'k:',   'LineWidth', 1.6);

grid on; set(gca, 'FontSize', 11);
xlabel('E_b / N_0 (dB)', 'FontSize', 12, 'FontWeight', 'bold');
ylabel('Bit Error Rate (BER)', 'FontSize', 12, 'FontWeight', 'bold');
title('OFDM 16-QAM BER: Flat vs. Frequency-Selective Fading (Uncoded & Coded)', 'FontSize', 13);
legend('Flat Fading - Uncoded', ...
       'Flat Fading - Coded (Rate 1/5 + 32x32 Interleaver)', ...
       'Freq-Selective - Uncoded', ...
       'Freq-Selective - Coded (Rate 1/5 + 32x32 Interleaver)', ...
       'Theoretical Rayleigh (Uncoded Ref)', ...
       'Location', 'southwest', 'FontSize', 9.5);
ylim([1e-5 1]); xlim([0 30]);

%% 6. Figure 3: Combined Comparison Across Channel Types (All 8 Cases)
figure('Name', 'Part 3 - All 8 OFDM Cases', 'Color', 'w', 'Position', [180 60 1150 500]);

subplot(1, 2, 1);
semilogy(EbN0_dB, ber_bpsk_flat_unc, 'b-',  'LineWidth', 1.5); hold on;
semilogy(EbN0_dB, ber_bpsk_flat_cod, 'b--', 'LineWidth', 1.5);
semilogy(EbN0_dB, ber_qam_flat_unc,  'r-',  'LineWidth', 1.5);
semilogy(EbN0_dB, ber_qam_flat_cod,  'r--', 'LineWidth', 1.5);
grid on; ylim([1e-5 1]); xlim([0 30]);
xlabel('E_b / N_0 (dB)'); ylabel('BER');
title('Flat Fading Channel');
legend('BPSK Uncoded', 'BPSK Coded', '16-QAM Uncoded', '16-QAM Coded', 'Location', 'southwest');

subplot(1, 2, 2);
semilogy(EbN0_dB, ber_bpsk_fs_unc, 'b-',  'LineWidth', 1.5); hold on;
semilogy(EbN0_dB, ber_bpsk_fs_cod, 'b--', 'LineWidth', 1.5);
semilogy(EbN0_dB, ber_qam_fs_unc,  'r-',  'LineWidth', 1.5);
semilogy(EbN0_dB, ber_qam_fs_cod,  'r--', 'LineWidth', 1.5);
grid on; ylim([1e-5 1]); xlim([0 30]);
xlabel('E_b / N_0 (dB)'); ylabel('BER');
title('Frequency-Selective Channel');
legend('BPSK Uncoded', 'BPSK Coded', '16-QAM Uncoded', '16-QAM Coded', 'Location', 'southwest');

%% 7. Save the figures used in the report
exportgraphics(findobj('Type','figure','Name','Part 3 - BPSK OFDM Performance'),   'fig_1.png', 'Resolution', 200);
exportgraphics(findobj('Type','figure','Name','Part 3 - 16-QAM OFDM Performance'), 'fig_2.png', 'Resolution', 200);
exportgraphics(findobj('Type','figure','Name','Part 3 - All 8 OFDM Cases'),        'fig_3.png', 'Resolution', 200);
