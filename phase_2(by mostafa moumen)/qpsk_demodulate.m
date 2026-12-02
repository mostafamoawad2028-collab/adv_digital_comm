function bits_hat = qpsk_demodulate(x_eq)
% QPSK_DEMODULATE Hard-decision decoder for equalized QPSK symbols.
%   Decodes real part -> b0_hat and imaginary part -> b1_hat using threshold = 0.

    b0_hat = double(real(x_eq) > 0);
    b1_hat = double(imag(x_eq) > 0);

    % Interleave b0_hat and b1_hat back into [b0_1, b1_1, b0_2, b1_2, ...]
    bits_hat = zeros(1, 2 * length(x_eq));
    bits_hat(1:2:end) = b0_hat;
    bits_hat(2:2:end) = b1_hat;
end