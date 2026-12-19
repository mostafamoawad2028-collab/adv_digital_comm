function x_cp = ofdm_modulate(X_freq, N_fft, N_cp)
% OFDM_MODULATE Performs unitary IFFT and prepends the Cyclic Prefix.
%   X_freq : (N_fft x num_syms) frequency-domain constellation symbols
%   x_cp   : ((N_fft + N_cp) x num_syms) time-domain OFDM frames

    % Unitary IFFT preserves average symbol energy Es in the time domain
    x_time = sqrt(N_fft) * ifft(X_freq, N_fft, 1);

    % Prepend last N_cp samples of each OFDM symbol as Cyclic Prefix
    x_cp = [x_time(end - N_cp + 1 : end, :); x_time];
end