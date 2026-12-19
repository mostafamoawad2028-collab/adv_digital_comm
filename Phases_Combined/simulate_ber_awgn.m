function ber = simulate_ber_awgn(mod_type, num_bits, Eb, EbN0_dB)
% SIMULATE_BER_AWGN Monte Carlo BER simulation over a pure AWGN channel.
%   (AWGN counterpart of simulate_ber.m, which is for Rayleigh fading.)
%   mod_type : 'BPSK', 'QPSK', '8PSK' or '16QAM'
%   num_bits : bits per SNR point (divisible by bits/symbol)
%   Eb       : bit energy
%   EbN0_dB  : vector of Eb/N0 values in dB

    switch upper(mod_type)
        case 'BPSK',  bits_per_sym = 1;
        case 'QPSK',  bits_per_sym = 2;
        case '8PSK',  bits_per_sym = 3;
        case '16QAM', bits_per_sym = 4;
        otherwise
            error('Unsupported modulation type. Choose BPSK, QPSK, 8PSK or 16QAM.');
    end

    if mod(num_bits, bits_per_sym) ~= 0
        error('num_bits must be divisible by %d for %s.', bits_per_sym, mod_type);
    end

    num_symbols = num_bits / bits_per_sym;
    EbN0_lin    = 10.^(EbN0_dB / 10);
    ber         = zeros(size(EbN0_dB));

    for idx = 1:length(EbN0_dB)
        N0   = Eb / EbN0_lin(idx);
        bits = randi([0 1], 1, num_bits);

        switch upper(mod_type)
            case 'BPSK',  x = bpsk_modulate(bits, Eb);
            case 'QPSK',  x = qpsk_modulate(bits, Eb);
            case '8PSK',  x = psk8_modulate(bits, Eb);
            case '16QAM', x = qam16_modulate(bits, Eb);
        end

        % Complex AWGN (BPSK demodulator only looks at the real part,
        % whose variance is N0/2, exactly as for real AWGN)
        y = x + generate_awgn(num_symbols, N0);

        switch upper(mod_type)
            case 'BPSK',  bits_hat = bpsk_demodulate(y);
            case 'QPSK',  bits_hat = qpsk_demodulate(y);
            case '8PSK',  bits_hat = psk8_demodulate(y, Eb);
            case '16QAM', bits_hat = qam16_demodulate(y, Eb);
        end

        ber(idx) = mean(bits_hat ~= bits);
    end
end
