function x = qpsk_modulate(bits, Eb)
% QPSK_MODULATE Maps binary bits {0, 1} to Gray-coded QPSK symbols.
%   Bit pair [b0, b1] maps as:
%     b0 -> I-axis (0 -> -sqrt(Eb), 1 -> +sqrt(Eb))
%     b1 -> Q-axis (0 -> -sqrt(Eb), 1 -> +sqrt(Eb))

    % Ensure bit stream length is a multiple of 2
    if mod(length(bits), 2) ~= 0
        error('Number of bits for QPSK must be even.');
    end

    b0 = bits(1:2:end); % Odd-indexed bits -> In-phase (I)
    b1 = bits(2:2:end); % Even-indexed bits -> Quadrature (Q)

    I = (2 * b0 - 1) * sqrt(Eb);
    Q = (2 * b1 - 1) * sqrt(Eb);

    x = I + 1j * Q;
end