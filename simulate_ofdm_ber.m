function ber = simulate_ofdm_ber(mod_type, channel_type, use_coding, cfg)
% SIMULATE_OFDM_BER End-to-end Monte Carlo BER simulation for Part 3 OFDM.
%   mod_type     : 'BPSK' or '16QAM'
%   channel_type : 'flat' or 'freq_selective'
%   use_coding   : false (uncoded) or true (rate 1/5 repetition + block interleaver)
%   cfg          : Struct with N_fft, N_cp, L_taps, rep_factor, num_ofdm_syms, Eb, EbN0_dB

    switch upper(mod_type)
        case 'BPSK'
            bits_per_sc = 1;
            inter_dim   = 16; % 16 x 16 = 256 bits
        case '16QAM'
            bits_per_sc = 4;
            inter_dim   = 32; % 32 x 32 = 1024 bits
        otherwise
            error('Unsupported modulation. Choose ''BPSK'' or ''16QAM''.');
    end

    N_fft         = cfg.N_fft;
    N_cp          = cfg.N_cp;
    L_taps        = cfg.L_taps;
    rep_factor    = cfg.rep_factor;
    num_ofdm_syms = cfg.num_ofdm_syms;
    Eb            = cfg.Eb;
    EbN0_dB       = cfg.EbN0_dB;

    if strcmpi(channel_type, 'freq_selective') && (L_taps > N_cp + 1)
        error('Cyclic prefix N_cp must be at least L_taps - 1 to prevent ISI.');
    end

    coded_bits_per_sym = N_fft * bits_per_sc; % 256 (BPSK) or 1024 (16-QAM)

    if use_coding
        info_bits_per_sym = floor(coded_bits_per_sym / rep_factor); % 51 or 204
        % Fair Eb/N0 comparison: energy per coded bit Ec = R * Eb
        Ec = (1 / rep_factor) * Eb;
    else
        info_bits_per_sym = coded_bits_per_sym;
        Ec = Eb;
    end

    EbN0_lin = 10.^(EbN0_dB / 10);
    ber      = zeros(size(EbN0_dB));

    for idx = 1:length(EbN0_dB)
        N0 = Eb / EbN0_lin(idx);

        % 1. Generate random information bits (K x num_ofdm_syms)
        info_bits = randi([0 1], info_bits_per_sym, num_ofdm_syms);

        % 2. Channel Coding + Interleaving (if enabled)
        if use_coding
            coded_bits = rep_encode(info_bits, rep_factor, coded_bits_per_sym);
            tx_bits    = block_interleave(coded_bits, inter_dim, inter_dim);
        else
            tx_bits    = info_bits;
        end

        % 3. Baseband Modulation (reusing Part 2 mappers)
        tx_bits_row = tx_bits(:).';
        if strcmpi(mod_type, 'BPSK')
            X_row = bpsk_modulate(tx_bits_row, Ec);
        else
            X_row = qam16_modulate(tx_bits_row, Ec);
        end
        X_freq = reshape(X_row, N_fft, num_ofdm_syms);

        % 4. OFDM Modulation (Unitary IFFT + Add Cyclic Prefix)
        x_cp = ofdm_modulate(X_freq, N_fft, N_cp);

        % 5. Rayleigh Channel (Flat or Freq-Selective) + Time-Domain AWGN
        [y_noisy, H_freq] = ofdm_channel(x_cp, N_fft, channel_type, L_taps, N0);

        % 6. OFDM Demodulation (Remove CP + Unitary FFT + 1-Tap ZF Equalizer)
        X_eq = ofdm_demodulate(y_noisy, H_freq, N_fft, N_cp);

        % 7. Baseband Demodulation (reusing Part 2 demappers)
        if strcmpi(mod_type, 'BPSK')
            rx_bits_row = bpsk_demodulate(X_eq(:).');
        else
            rx_bits_row = qam16_demodulate(X_eq(:).', Ec);
        end
        rx_bits = reshape(rx_bits_row, coded_bits_per_sym, num_ofdm_syms);

        % 8. De-interleaving + Majority-Vote Decoding (if enabled)
        if use_coding
            deint_bits    = block_deinterleave(rx_bits, inter_dim, inter_dim);
            info_bits_hat = rep_decode(deint_bits, rep_factor, info_bits_per_sym);
        else
            info_bits_hat = rx_bits;
        end

        % 9. Compute Bit Error Rate (BER)
        ber(idx) = mean(info_bits_hat(:) ~= info_bits(:));
    end
end