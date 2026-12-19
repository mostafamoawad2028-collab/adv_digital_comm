function bits_hat = qpsk_nongray_demodulate(x_eq)
% QPSK_NONGRAY_DEMODULATE Hard-decision decoder for the non-Gray QPSK mapping.
%   Quadrant detection (qpsk_demodulate) followed by undoing b1' = b0 XOR b1.

    bits_g   = qpsk_demodulate(x_eq);
    bits_hat = bits_g;
    bits_hat(2:2:end) = double(xor(bits_g(1:2:end), bits_g(2:2:end)));
end
