function bits_hat = psk8_demodulate(x_rx, Eb)
% PSK8_DEMODULATE Minimum-Euclidean-distance decoder for 8PSK symbols.

    const = psk8_constellation(Eb);

    % Distance matrix: [8 constellation points x N symbols]
    dist = abs(x_rx - const.');
    [~, idx] = min(dist, [], 1);
    dec = idx - 1;                                % 0..7

    bits_hat = zeros(1, 3 * length(x_rx));
    bits_hat(1:3:end) = bitget(dec, 3);           % b0 (MSB)
    bits_hat(2:3:end) = bitget(dec, 2);           % b1
    bits_hat(3:3:end) = bitget(dec, 1);           % b2 (LSB)
end
