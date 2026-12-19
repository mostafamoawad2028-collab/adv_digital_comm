function bits_hat = bpsk_demodulate(x_eq)
% BPSK_DEMODULATE Hard-decision decoder for equalized BPSK symbols.
%   Uses Threshold = 0 on the real part: > 0 -> 1, <= 0 -> 0.

    bits_hat = double(real(x_eq) > 0);
end