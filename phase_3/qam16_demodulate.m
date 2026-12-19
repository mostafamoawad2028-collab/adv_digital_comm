function bits_hat = qam16_demodulate(x_eq, Eb)
% QAM16_DEMODULATE Hard-decision decoder for equalized 16-QAM symbols.
%   Normalizes by d = sqrt((2/5)*Eb) and slices around thresholds {-2, 0, +2}.

    d = sqrt((2/5) * Eb);

    % Normalize received equalized symbols to {-3, -1, +1, +3} grid
    u_I = real(x_eq) / d;
    u_Q = imag(x_eq) / d;

    % Decode [b0, b1] from I-axis and [b2, b3] from Q-axis
    b0_hat = double(u_I > 0);
    b1_hat = double(abs(u_I) < 2);
    b2_hat = double(u_Q > 0);
    b3_hat = double(abs(u_Q) < 2);

    % Interleave back into [b0, b1, b2, b3, ...]
    bits_hat = zeros(1, 4 * length(x_eq));
    bits_hat(1:4:end) = b0_hat;
    bits_hat(2:4:end) = b1_hat;
    bits_hat(3:4:end) = b2_hat;
    bits_hat(4:4:end) = b3_hat;
end