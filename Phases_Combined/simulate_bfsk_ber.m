function [ber_coh, ber_noncoh] = simulate_bfsk_ber(num_bits, Eb, EbN0_dB)
% SIMULATE_BFSK_BER Monte Carlo BER of coherent and non-coherent BFSK over AWGN.
%   Non-coherent case uses a random carrier phase theta ~ U(0, 2*pi) per symbol.

    EbN0_lin   = 10.^(EbN0_dB / 10);
    ber_coh    = zeros(size(EbN0_dB));
    ber_noncoh = zeros(size(EbN0_dB));

    for idx = 1:length(EbN0_dB)
        N0   = Eb / EbN0_lin(idx);
        bits = randi([0 1], 1, num_bits);
        x    = bfsk_modulate(bits, Eb);                  % 2 x N

        % Independent complex AWGN on both frequency branches
        n = [generate_awgn(num_bits, N0); generate_awgn(num_bits, N0)];

        % Coherent: no phase offset (demodulator uses the real part)
        bits_hat_coh = bfsk_demodulate_coherent(x + n);
        ber_coh(idx) = mean(bits_hat_coh ~= bits);

        % Non-coherent: unknown random phase
        theta = 2 * pi * rand(1, num_bits);
        bits_hat_nc   = bfsk_demodulate_noncoherent(x .* exp(1j * theta) + n);
        ber_noncoh(idx) = mean(bits_hat_nc ~= bits);
    end
end
