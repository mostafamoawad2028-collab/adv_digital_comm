%% main_phase4_coded.m
%% PHASE 4: Channel coding over AWGN
%%   Part 1: BPSK  + (7,4)    Hamming
%%   Part 2: BPSK  + (15,11)  Hamming
%%   Part 3: 16QAM + (255,131) BCH   (compared with QPSK + the same BCH code)
%
% Re-uses from the previous phases (must be on the MATLAB path):
%   simulate_ber_awgn, theoretical_ber, plot_ber, q_func,
%   bpsk_modulate/demodulate, qpsk_modulate/demodulate,
%   qam16_modulate/demodulate, generate_awgn
% New in this phase:
%   fec_encode, fec_decode, simulate_coded_ber, coded_theory_ber, ebn0_at_ber
%
% Requires the Communications Toolbox (encode, decode, hammgen, bchenc, bchdec).
clear; clc; close all;
rng(2026);                                   % reproducible results

%% ------------------------------------------------------------------------
%  Common parameters
%  ------------------------------------------------------------------------
Eb            = 1;                           % energy per INFORMATION bit
num_bits_unc  = 1.2e6;                       % uncoded runs (divisible by 1,2,4)
opts_ham      = struct('cw_per_batch', 20000, 'min_errors', 200, 'max_bits', 4e6);
opts_bch      = struct('cw_per_batch', 300,   'min_errors', 100, 'max_bits', 3e5);

EbN0_dB_h = 0:1:11;                          % Hamming sweeps
EbN0_dB_b = 0:0.5:8;                         % BCH sweep (waterfall is steep)
EbN0_h    = 10.^(EbN0_dB_h/10);
EbN0_b    = 10.^(EbN0_dB_b/10);

dB_fine   = 0:0.01:14;                       % dense grid for gain / crossover numbers
lin_fine  = 10.^(dB_fine/10);
target    = 1e-5;                            % BER used for the coding-gain figures

%% ========================================================================
%  PART 1 : BPSK + (7,4) Hamming
%  ========================================================================
fprintf('\n================ PART 1: BPSK + (7,4) Hamming ================\n');
n1 = 7;  k1 = 4;

% (a) minimum distance: enumerate all 2^k codewords of the generator matrix
dmin1 = hamming_dmin(n1, k1);
fprintf('(a) Minimum distance of the (7,4) Hamming code: d_min = %d\n', dmin1);
fprintf('    -> detects %d errors, corrects t = %d error per codeword.\n', ...
        dmin1-1, floor((dmin1-1)/2));

ber_unc_bpsk = simulate_ber_awgn('BPSK', num_bits_unc, Eb, EbN0_dB_h);
ber_c1       = simulate_coded_ber('BPSK', 'hamming', n1, k1, Eb, EbN0_dB_h, opts_ham);

th_unc_bpsk  = theoretical_ber('BPSK', EbN0_h);
th_c1        = coded_theory_ber('BPSK', n1, k1, 1, EbN0_h);

plot_ber(EbN0_dB_h, {ber_unc_bpsk, ber_c1}, {th_unc_bpsk, th_c1}, ...
         {'BPSK uncoded', 'BPSK + (7,4) Hamming'}, ...
         'BPSK with (7,4) Hamming code - AWGN, E_b = energy per information bit', [1e-6 1]);

report_coding_gain('(7,4)', n1, k1, 1, 'BPSK', dB_fine, lin_fine, target);

%% ========================================================================
%  PART 2 : BPSK + (15,11) Hamming
%  ========================================================================
fprintf('\n================ PART 2: BPSK + (15,11) Hamming ================\n');
n2 = 15;  k2 = 11;

dmin2 = hamming_dmin(n2, k2);
fprintf('    Minimum distance of the (15,11) Hamming code: d_min = %d\n', dmin2);

ber_c2 = simulate_coded_ber('BPSK', 'hamming', n2, k2, Eb, EbN0_dB_h, opts_ham);
th_c2  = coded_theory_ber('BPSK', n2, k2, 1, EbN0_h);

plot_ber(EbN0_dB_h, {ber_unc_bpsk, ber_c2}, {th_unc_bpsk, th_c2}, ...
         {'BPSK uncoded', 'BPSK + (15,11) Hamming'}, ...
         'BPSK with (15,11) Hamming code - AWGN, E_b = energy per information bit', [1e-6 1]);

report_coding_gain('(15,11)', n2, k2, 1, 'BPSK', dB_fine, lin_fine, target);

% Extra: both Hamming codes together with uncoded BPSK
plot_ber(EbN0_dB_h, {ber_unc_bpsk, ber_c1, ber_c2}, {th_unc_bpsk, th_c1, th_c2}, ...
         {'BPSK uncoded', 'BPSK + (7,4)', 'BPSK + (15,11)'}, ...
         'BPSK: uncoded vs (7,4) vs (15,11) Hamming', [1e-6 1]);

%% ========================================================================
%  PART 3 : 16-QAM + (255,131) BCH, compared with QPSK + (255,131) BCH
%  ========================================================================
fprintf('\n================ PART 3: 16-QAM + (255,131) BCH ================\n');
n3 = 255;  k3 = 131;
[~, t3] = bchgenpoly(n3, k3);                % error-correcting capability
fprintf('    (255,131) BCH: rate R = %.3f, t = %d, designed d_min >= %d\n', ...
        k3/n3, t3, 2*t3+1);

ber_unc_qpsk  = simulate_ber_awgn('QPSK',  num_bits_unc, Eb, EbN0_dB_b);
ber_unc_16qam = simulate_ber_awgn('16QAM', num_bits_unc, Eb, EbN0_dB_b);
ber_c3_qpsk   = simulate_coded_ber('QPSK',  'bch', n3, k3, Eb, EbN0_dB_b, opts_bch);
ber_c3_16qam  = simulate_coded_ber('16QAM', 'bch', n3, k3, Eb, EbN0_dB_b, opts_bch);

th_unc_qpsk   = theoretical_ber('QPSK',  EbN0_b);
th_unc_16qam  = theoretical_ber('16QAM', EbN0_b);
th_c3_qpsk    = coded_theory_ber('QPSK',  n3, k3, t3, EbN0_b);
th_c3_16qam   = coded_theory_ber('16QAM', n3, k3, t3, EbN0_b);

plot_ber(EbN0_dB_b, ...
         {ber_unc_qpsk, ber_unc_16qam, ber_c3_qpsk, ber_c3_16qam}, ...
         {th_unc_qpsk,  th_unc_16qam,  th_c3_qpsk,  th_c3_16qam}, ...
         {'QPSK uncoded', '16-QAM uncoded', 'QPSK + (255,131) BCH', '16-QAM + (255,131) BCH'}, ...
         '(255,131) BCH code: coded 16-QAM vs coded QPSK - AWGN', [1e-6 1]);

% Numerical comparison (from the theory curves on the dense grid)
th_f_qpsk_u  = theoretical_ber('QPSK',  lin_fine);
th_f_16q_u   = theoretical_ber('16QAM', lin_fine);
th_f_qpsk_c  = coded_theory_ber('QPSK',  n3, k3, t3, lin_fine);
th_f_16q_c   = coded_theory_ber('16QAM', n3, k3, t3, lin_fine);

x_qu = ebn0_at_ber(dB_fine, th_f_qpsk_u, target);
x_16u= ebn0_at_ber(dB_fine, th_f_16q_u,  target);
x_qc = ebn0_at_ber(dB_fine, th_f_qpsk_c, target);
x_16c= ebn0_at_ber(dB_fine, th_f_16q_c,  target);

fprintf('\n    Eb/N0 needed for BER = %.0e (theory):\n', target);
fprintf('      QPSK   uncoded      : %5.2f dB\n', x_qu);
fprintf('      QPSK   + BCH        : %5.2f dB   (coding gain %.2f dB)\n', x_qc,  x_qu - x_qc);
fprintf('      16-QAM uncoded      : %5.2f dB\n', x_16u);
fprintf('      16-QAM + BCH        : %5.2f dB   (coding gain %.2f dB)\n', x_16c, x_16u - x_16c);
fprintf('      Coded 16-QAM vs coded QPSK: %+.2f dB (positive = 16-QAM needs more energy)\n', x_16c - x_qc);

fprintf('\n    Spectral efficiency (information bits per channel symbol):\n');
fprintf('      QPSK   + BCH : %.2f      16-QAM + BCH : %.2f      uncoded QPSK : 2.00\n', ...
        2*k3/n3, 4*k3/n3);
fprintf('    -> coded 16-QAM carries about the same bits/symbol as UNCODED QPSK,\n');
fprintf('       so compare coded 16-QAM with uncoded QPSK for an equal-bandwidth/equal-rate view.\n');
fprintf('       Eb/N0 for BER=%.0e: coded 16-QAM %.2f dB vs uncoded QPSK %.2f dB (%+.2f dB).\n', ...
        target, x_16c, x_qu, x_16c - x_qu);

%% ========================================================================
%  Written answers
%  ========================================================================
fprintf('\n================ ANSWERS ================\n');
fprintf('(a) d_min of the (7,4) Hamming code = %d (every Hamming code has d_min = 3,\n', dmin1);
fprintf('    so it corrects 1 error / detects 2 errors per codeword).\n\n');
fprintf('(b) Yes - provided the operating Eb/N0 is above the crossover point and\n');
fprintf('    transmit time/bandwidth do not matter. With energy per INFORMATION bit fixed,\n');
fprintf('    each coded bit has only R*Eb energy (R = 4/7), so the raw channel BER is worse,\n');
fprintf('    but single-error correction more than compensates at moderate/high SNR.\n');
fprintf('    Below the crossover the code is WORSE than uncoded BPSK (see Part-1 numbers above).\n');
fprintf('    The gain is small (asymptotic ~ 10log10(R(t+1)) = %.2f dB) because d_min is only 3.\n\n', ...
        10*log10((k1/n1)*2));
fprintf('(c) Yes, under the same conditions: (15,11) has a higher rate (R = 11/15), so it\n');
fprintf('    loses less energy per coded bit and its asymptotic gain, %.2f dB, is larger than\n', ...
        10*log10((k2/n2)*2));
fprintf('    that of (7,4); its crossover point is lower. Cost: longer codeword (more\n');
fprintf('    transmit time / delay), which is explicitly disregarded here.\n\n');
fprintf('Part 3: BCH (255,131) corrects t = %d errors, giving a much larger coding gain\n', t3);
fprintf('    than Hamming codes. Coded 16-QAM needs more Eb/N0 than coded QPSK for the same\n');
fprintf('    BER (denser constellation), but it sends twice the information bits per symbol\n');
fprintf('    (%.2f vs %.2f), i.e. half the bandwidth/time for the same data rate.\n', 4*k3/n3, 2*k3/n3);

%% ========================================================================
%  Local helper functions
%  ========================================================================
function dmin = hamming_dmin(n, k)
% Minimum Hamming distance of a linear code = minimum non-zero codeword weight.
    m = round(log2(n + 1));
    [~, G] = hammgen(m);                     % [parity-check, generator]; G is k x n
    msgs = mod(floor((1:(2^k - 1)).' ./ 2.^(k-1:-1:0)), 2);   % all non-zero k-bit messages
    cw   = mod(msgs * G, 2);
    dmin = min(sum(cw, 2));
end

function report_coding_gain(name, n, k, t, mod_type, dB_fine, lin_fine, target)
% Print coding gain at the target BER and the crossover Eb/N0 (theory curves).
    th_u = theoretical_ber(mod_type, lin_fine);
    th_c = coded_theory_ber(mod_type, n, k, t, lin_fine);
    xu   = ebn0_at_ber(dB_fine, th_u, target);
    xc   = ebn0_at_ber(dB_fine, th_c, target);
    ic   = find(th_c >= th_u, 1, 'last');    % last point where coding is still worse
    fprintf('    %s Hamming + %s (theory): Eb/N0 for BER=%.0e -> uncoded %.2f dB, coded %.2f dB, gain = %.2f dB\n', ...
            name, mod_type, target, xu, xc, xu - xc);
    if ~isempty(ic) && ic < numel(dB_fine)
        fprintf('    Crossover: coding beats uncoded only for Eb/N0 > about %.2f dB\n', dB_fine(ic));
    end
end
