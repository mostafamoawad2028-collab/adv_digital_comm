function X_eq = ofdm_demodulate(y_noisy, H_freq, N_fft, N_cp)
% OFDM_DEMODULATE Strips Cyclic Prefix, applies unitary FFT, and equalizes.
%   y_noisy : ((N_fft + N_cp) x num_syms) received time-domain frames
%   H_freq  : (N_fft x num_syms) subcarrier channel frequency responses
%   X_eq    : (N_fft x num_syms) equalized frequency-domain symbols

    % Remove Cyclic Prefix
    y_no_cp = y_noisy(N_cp + 1 : N_cp + N_fft, :);

    % Unitary FFT preserves AWGN variance N0 per subcarrier
    Y_freq = (1 / sqrt(N_fft)) * fft(y_no_cp, N_fft, 1);

    % 1-tap Zero-Forcing frequency-domain channel inversion
    X_eq = Y_freq ./ H_freq;
end