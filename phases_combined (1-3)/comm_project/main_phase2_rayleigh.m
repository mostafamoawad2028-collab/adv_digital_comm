%% main_phase2_rayleigh.m
% Digital Communications - Project Part 2
% BER Performance of BPSK, QPSK, and 16-QAM over Rayleigh Flat Fading Channel
clear; clc; close all;
rng(1); % Fixed seed for reproducible results

%% 1. Simulation Parameters
num_bits = 1.2e6;          % Divisible by 1, 2, and 4 (300k symbols for 16-QAM)
Eb       = 1;              % Normalized bit energy
EbN0_dB  = 0:2:30;         % SNR range: Eb/N0 in dB
EbN0_lin = 10.^(EbN0_dB / 10);

%% 2. Run Monte Carlo Simulations (Steps a through g)
fprintf('Simulating BPSK...\n');
ber_bpsk  = simulate_ber('BPSK',  num_bits, Eb, EbN0_dB);

fprintf('Simulating QPSK...\n');
ber_qpsk  = simulate_ber('QPSK',  num_bits, Eb, EbN0_dB);

fprintf('Simulating 16-QAM...\n');
ber_16qam = simulate_ber('16QAM', num_bits, Eb, EbN0_dB);
fprintf('Simulation complete!\n');

%% 3. Theoretical Rayleigh Flat Fading BER Expressions
% BPSK and QPSK share the exact same theoretical BER vs. Eb/N0
ber_theory_bpsk_qpsk = 0.5 * (1 - sqrt(EbN0_lin ./ (1 + EbN0_lin)));

% Exact theoretical BER for Gray-coded square 16-QAM
rayleigh_term = @(c) 0.5 * (1 - sqrt((c^2 * EbN0_lin) ./ (1 + c^2 * EbN0_lin)));
ber_theory_16qam = (3/4) * rayleigh_term(sqrt(2/5)) ...
                 + (2/4) * rayleigh_term(3 * sqrt(2/5)) ...
                 - (1/4) * rayleigh_term(5 * sqrt(2/5));

%% 4. Figure 1: Combined BER vs. SNR Comparison (Step h)
figure('Name', 'BER Performance Comparison', 'Color', 'w', 'Position', [100 100 800 550]);
semilogy(EbN0_dB, ber_bpsk,             'bo',  'LineWidth', 1.5, 'MarkerSize', 7); hold on;
semilogy(EbN0_dB, ber_qpsk,             'gs',  'LineWidth', 1.5, 'MarkerSize', 8);
semilogy(EbN0_dB, ber_theory_bpsk_qpsk, 'k-',  'LineWidth', 1.5);
semilogy(EbN0_dB, ber_16qam,            'md',  'LineWidth', 1.5, 'MarkerSize', 7);
semilogy(EbN0_dB, ber_theory_16qam,     'r--', 'LineWidth', 1.5);

grid on;
set(gca, 'FontSize', 11);
xlabel('E_b / N_0 (dB)', 'FontSize', 12, 'FontWeight', 'bold');
ylabel('Bit Error Rate (BER)', 'FontSize', 12, 'FontWeight', 'bold');
title('BER Performance of BPSK, QPSK, and 16-QAM over Rayleigh Flat Fading', 'FontSize', 13);
legend('Simulated BPSK', ...
       'Simulated QPSK', ...
       'Theoretical BPSK & QPSK', ...
       'Simulated 16-QAM', ...
       'Theoretical 16-QAM', ...
       'Location', 'southwest', 'FontSize', 10);
ylim([1e-4 1]);
xlim([0 30]);

%% 5. Figure 2: Constellations Before & After Equalization (Eb/N0 = 20 dB)
N_vis  = 3000;
N0_vis = Eb / (10^(20 / 10)); % N0 at 20 dB

schemes = {'BPSK', 'QPSK', '16-QAM'};
figure('Name', 'Constellations Before and After Equalization', 'Color', 'w', 'Position', [150 150 1050 620]);

for s = 1:3
    if s == 1
        x_vis     = bpsk_modulate(randi([0 1], 1, N_vis), Eb);
        ideal_pts = [-sqrt(Eb), sqrt(Eb)] + 0j;
        bound_I   = 0;
        bound_Q   = [];
    elseif s == 2
        x_vis     = qpsk_modulate(randi([0 1], 1, 2*N_vis), Eb);
        [gi, gq]  = meshgrid([-1 1]*sqrt(Eb), [-1 1]*sqrt(Eb));
        ideal_pts = gi(:) + 1j*gq(:);
        bound_I   = 0;
        bound_Q   = 0;
    else
        x_vis     = qam16_modulate(randi([0 1], 1, 4*N_vis), Eb);
        d         = sqrt((2/5) * Eb);
        [gi, gq]  = meshgrid([-3 -1 1 3]*d, [-3 -1 1 3]*d);
        ideal_pts = gi(:) + 1j*gq(:);
        bound_I   = [-2 0 2] * d;
        bound_Q   = [-2 0 2] * d;
    end
    
    h_vis = generate_rayleigh_channel(N_vis);
    n_vis = generate_awgn(N_vis, N0_vis);
    [y_vis, x_eq_vis] = channel_and_equalize(x_vis, h_vis, n_vis);
    
    % Top row: Received y before equalization
    subplot(2, 3, s);
    plot(real(y_vis), imag(y_vis), '.', 'MarkerSize', 4);
    axis equal; grid on; xlim([-3 3]); ylim([-3 3]);
    title([schemes{s} ' Received (y)']);
    xlabel('In-Phase (I)'); ylabel('Quadrature (Q)');
    
    % Bottom row: Equalized y/h + Decision Boundaries + Ideal Zero-Noise Points
    subplot(2, 3, s + 3);
    h_eq = plot(real(x_eq_vis), imag(x_eq_vis), '.', 'MarkerSize', 4); hold on;
    
    % Draw decision boundaries (red dashed lines)
    h_bound = gobjects(0);
    for b = bound_I
        h_bound(end+1) = plot([b b], [-3.2 3.8], 'r--', 'LineWidth', 1.2); %#ok<SAGROW>
    end
    for b = bound_Q
        h_bound(end+1) = plot([-3.2 3.2], [b b], 'r--', 'LineWidth', 1.2); %#ok<SAGROW>
    end
    
    % Draw ideal zero-noise constellation points (small solid red dot)
    h_ideal = plot(real(ideal_pts), imag(ideal_pts), 'o', ...
                   'MarkerSize', 5, ...
                   'MarkerFaceColor', 'r', ...
                   'MarkerEdgeColor', 'w', ...
                   'LineWidth', 0.8);
    
    axis equal; grid on; xlim([-3.2 3.2]); ylim([-3.2 3.8]);
    title([schemes{s} ' Equalized (y / h)']);
    xlabel('In-Phase (I)'); ylabel('Quadrature (Q)');
    legend([h_eq, h_bound(1), h_ideal], ...
           {'Equalized y/h', 'Decision Boundary', 'Ideal (Zero Noise)'}, ...
           'Location', 'northeast', 'FontSize', 7.5);
end

% Allow clicking any subplot to open it in a full-screen window
all_axes = findall(gcf, 'Type', 'axes');
set(all_axes, 'ButtonDownFcn', @(src, ~) set(copyobj([src, src.Legend], ...
    figure('Color', 'w', 'WindowState', 'maximized')), {'Position'}, {[0.13 0.11 0.775 0.815]; []}));