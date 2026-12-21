function [y_noisy, H_freq] = ofdm_channel(x_cp, N_fft, channel_type, ~, N0)
% OFDM_CHANNEL Passes OFDM frames through Rayleigh fading plus AWGN.
%   'flat'           : one complex gain per OFDM symbol (all subcarriers equal)
%   'freq_selective' : independent gain on every subcarrier (frequency domain)
%   The 4th input (number of taps) is not used by this model.

    [N_sym, num_syms] = size(x_cp);

    switch lower(channel_type)
        case 'flat'
            h      = generate_rayleigh_channel(num_syms);
            y_ch   = x_cp .* h;
            H_freq = repmat(h, N_fft, 1);
        case 'freq_selective'
            H_freq = reshape(generate_rayleigh_channel(N_fft*num_syms), N_fft, num_syms);
            y      = ifft(H_freq .* fft(x_cp(end-N_fft+1:end,:), N_fft, 1), N_fft, 1);
            y_ch   = [y(end-(N_sym-N_fft)+1:end,:); y];     % restore cyclic prefix
        otherwise
            error('channel_type must be ''flat'' or ''freq_selective''.');
    end

    y_noisy = y_ch + reshape(generate_awgn(N_sym*num_syms, N0), N_sym, num_syms);
end
