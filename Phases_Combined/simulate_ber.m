function ber = simulate_ber(mod_type, num_bits, Eb, EbN0_dB)
% SIMULATE_BER Runs Monte Carlo BER simulation over a Rayleigh flat-fading
% channel with AWGN and zero-forcing channel inversion.
%   mod_type : 'BPSK', 'QPSK', or '16QAM'
%   num_bits : Total bits simulated per SNR point (must be divisible by 4)
%   Eb       : Bit energy
%   EbN0_dB  : Vector of Eb/N0 values in dB

    switch upper(mod_type)
        case 'BPSK'
            bits_per_sym = 1;
        case 'QPSK'
            bits_per_sym = 2;
        case '16QAM'
            bits_per_sym = 4;
        otherwise
            error('Unsupported modulation type. Choose BPSK, QPSK, or 16QAM.');
    end

    if mod(num_bits, bits_per_sym) ~= 0
        error('num_bits must be divisible by %d for %s.', bits_per_sym, mod_type);
    end

    num_symbols = num_bits / bits_per_sym;
    EbN0_lin    = 10.^(EbN0_dB / 10);
    ber         = zeros(size(EbN0_dB));

    for idx = 1:length(EbN0_dB)
        % Noise spectral density N0 from SNR = Eb / N0
        N0 = Eb / EbN0_lin(idx);

        % Step a: Generate random bit stream
        bits = randi([0 1], 1, num_bits);

        % Step b: Map bits to baseband constellation symbols
        switch upper(mod_type)
            case 'BPSK'
                x = bpsk_modulate(bits, Eb);
            case 'QPSK'
                x = qpsk_modulate(bits, Eb);
            case '16QAM'
                x = qam16_modulate(bits, Eb);
        end

        % Step c: Generate Rayleigh fading channel and complex AWGN
        h = generate_rayleigh_channel(num_symbols);
        n = generate_awgn(num_symbols, N0);

        % Step d & e (part 1): Channel transmission and channel inversion
        [~, x_eq] = channel_and_equalize(x, h, n);

        % Step e (part 2): Hard-decision decoding
        switch upper(mod_type)
            case 'BPSK'
                bits_hat = bpsk_demodulate(x_eq);
            case 'QPSK'
                bits_hat = qpsk_demodulate(x_eq);
            case '16QAM'
                bits_hat = qam16_demodulate(x_eq, Eb);
        end

        % Step f: Compute Bit-Error Rate (BER)
        ber(idx) = mean(bits_hat ~= bits);
    end
end