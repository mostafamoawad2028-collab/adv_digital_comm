function x = psk8_modulate(bits, Eb)
% PSK8_MODULATE Maps binary bits to 8PSK symbols (3 bits/symbol, Es = 3*Eb).

    if mod(length(bits), 3) ~= 0
        error('Number of bits for 8PSK must be a multiple of 3.');
    end

    const = psk8_constellation(Eb);
    b     = reshape(bits, 3, []);
    dec   = b(1,:) * 4 + b(2,:) * 2 + b(3,:);    % 0..7
    x     = const(dec + 1);
end
