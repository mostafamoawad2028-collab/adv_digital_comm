function [ber, raw_ber] = simulate_coded_ber(mod_type, code_type, n, k, Eb, EbN0_dB, opts)
% SIMULATE_CODED_BER Monte-Carlo BER of a hard-decision coded system over AWGN.
%   Chain: info bits -> (n,k) encoder -> modulator -> AWGN -> demodulator
%          -> hard-decision decoder -> BER measured on the INFORMATION bits.
%
%   Eb/N0 refers to the energy per INFORMATION bit. Since only k of every n
%   transmitted bits carry information, the energy per CODED bit is
%        Ec = (k/n) * Eb
%   (same total energy per information bit as the uncoded system).
%
%   mod_type  : 'BPSK', 'QPSK' or '16QAM'
%   code_type : 'hamming' or 'bch'
%   opts (struct, all optional):
%       .cw_per_batch : codewords per batch              (default 1000)
%       .min_errors   : stop an SNR point after this many info-bit errors (default 100)
%       .max_bits     : max info bits per SNR point                       (default 1e6)
%   ber     : BER of the decoded information bits
%   raw_ber : channel (pre-decoding) BER of the coded bits

    if nargin < 7, opts = struct(); end
    if ~isfield(opts, 'cw_per_batch'), opts.cw_per_batch = 1000; end
    if ~isfield(opts, 'min_errors'),   opts.min_errors   = 100;  end
    if ~isfield(opts, 'max_bits'),     opts.max_bits     = 1e6;  end

    switch upper(mod_type)
        case 'BPSK',  bps = 1;
        case 'QPSK',  bps = 2;
        case '16QAM', bps = 4;
        otherwise, error('Unsupported modulation. Choose BPSK, QPSK or 16QAM.');
    end

    R        = k / n;                    % code rate
    Ec       = R * Eb;                   % energy per coded bit
    EbN0_lin = 10.^(EbN0_dB / 10);
    ber      = zeros(size(EbN0_dB));
    raw_ber  = zeros(size(EbN0_dB));

    for idx = 1:length(EbN0_dB)
        N0 = Eb / EbN0_lin(idx);         % N0 from info-bit Eb/N0

        err_info = 0;  tot_info = 0;
        err_raw  = 0;  tot_raw  = 0;

        while err_info < opts.min_errors && tot_info < opts.max_bits
            % a) random information bits, k per codeword
            info = randi([0 1], 1, opts.cw_per_batch * k);

            % b) channel encoding
            coded = fec_encode(info, code_type, n, k);

            % c) pad so the coded stream fills whole modulation symbols
            %    (e.g. 255 is not a multiple of 2 or 4); padding is discarded at the Rx
            num_pad = mod(-numel(coded), bps);
            tx_bits = [coded, zeros(1, num_pad)];

            % d) modulate (energy per coded bit = Ec), add AWGN
            switch upper(mod_type)
                case 'BPSK',  x = bpsk_modulate(tx_bits, Ec);
                case 'QPSK',  x = qpsk_modulate(tx_bits, Ec);
                case '16QAM', x = qam16_modulate(tx_bits, Ec);
            end
            y = x + generate_awgn(numel(x), N0);

            % e) hard-decision demodulation
            switch upper(mod_type)
                case 'BPSK',  rx_bits = bpsk_demodulate(y);
                case 'QPSK',  rx_bits = qpsk_demodulate(y);
                case '16QAM', rx_bits = qam16_demodulate(y, Ec);
            end
            rx_bits = rx_bits(1:numel(coded));      % drop padding

            % f) channel decoding
            info_hat = fec_decode(rx_bits, code_type, n, k);

            err_info = err_info + sum(info_hat ~= info);
            tot_info = tot_info + numel(info);
            err_raw  = err_raw  + sum(rx_bits ~= coded);
            tot_raw  = tot_raw  + numel(coded);
        end

        ber(idx)     = err_info / tot_info;
        raw_ber(idx) = err_raw  / tot_raw;
    end
end
