function ber = theoretical_ber(scheme, EbN0_lin)
% THEORETICAL_BER AWGN theoretical BER (or tight upper bound) for each scheme.
%   scheme : 'BPSK','QPSK','8PSK','16QAM','QPSK_NONGRAY','BFSK_COH','BFSK_NONCOH'

    switch upper(scheme)
        case {'BPSK', 'QPSK'}
            ber = q_func(sqrt(2 * EbN0_lin));
        case '8PSK'        % tight upper bound
            ber = (2/3) * q_func(sqrt(6 * EbN0_lin) * sin(pi/8));
        case '16QAM'       % tight upper bound
            ber = (3/4) * q_func(sqrt((4/5) * EbN0_lin));
        case 'QPSK_NONGRAY' % approx: a nearest-neighbour error flips 1.5 bits on average
            ber = 1.5 * q_func(sqrt(2 * EbN0_lin));
        case 'BFSK_COH'
            ber = q_func(sqrt(EbN0_lin));
        case 'BFSK_NONCOH'
            ber = 0.5 * exp(-EbN0_lin / 2);
        otherwise
            error('Unknown scheme: %s', scheme);
    end
end
