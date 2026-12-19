function [y_noisy, H_freq] = ofdm_channel(x_cp, N_fft, channel_type, L_taps, N0)
% OFDM_CHANNEL Passes time-domain OFDM frames through a flat or frequency-selective
% Rayleigh channel with AWGN. Reuses generate_rayleigh_channel.m and generate_awgn.m.
%   channel_type : 'flat' (L=1) or 'freq_selective' (L=L_taps equal-power taps)

    [N_sym, num_syms] = size(x_cp);

    switch lower(channel_type)
        case 'flat'
            L = 1;
        case 'freq_selective'
            L = L_taps;
        otherwise
            error('channel_type must be ''flat'' or ''freq_selective''.');
    end

    % Reuse Part 2 Rayleigh generator and normalize total multipath power to 1
    h_raw = generate_rayleigh_channel(L * num_syms);
    h_td  = reshape(h_raw, L, num_syms) / sqrt(L);

    % Time-domain linear convolution (truncated to N_sym samples per OFDM symbol)
    y_ch = zeros(N_sym, num_syms);
    for l = 1:L
        y_ch(l:end, :) = y_ch(l:end, :) + x_cp(1:end-l+1, :) .* h_td(l, :);
    end

    % Reuse Part 2 AWGN generator in the time domain
    n_raw   = generate_awgn(N_sym * num_syms, N0);
    n_time  = reshape(n_raw, N_sym, num_syms);
    y_noisy = y_ch + n_time;

    % Exact frequency response H[k] across all N_fft subcarriers (for 1-tap ZF)
    H_freq = fft(h_td, N_fft, 1);
end