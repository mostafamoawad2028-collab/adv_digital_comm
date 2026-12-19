function x = qam16_modulate(bits, Eb)
% QAM16_MODULATE Maps binary bits {0, 1} to Gray-coded 16-QAM symbols.
%   Bit group [b0, b1, b2, b3] maps [b0, b1] -> I and [b2, b3] -> Q using:
%     00 -> -3,  01 -> -1,  11 -> +1,  10 -> +3
%   Scaled by d = sqrt((2/5)*Eb) so average symbol energy Es = 4*Eb.

    if mod(length(bits), 4) ~= 0
        error('Number of bits for 16-QAM must be a multiple of 4.');
    end

    d = sqrt((2/5) * Eb); % Normalization factor for Es = 4*Eb

    % Extract bit positions [b0, b1, b2, b3] for each 4-bit symbol
    b0 = bits(1:4:end);
    b1 = bits(2:4:end);
    b2 = bits(3:4:end);
    b3 = bits(4:4:end);

    % Gray-coded 4-PAM mapping on I and Q axes
    I = (2 * b0 - 1) .* (3 - 2 * b1) * d;
    Q = (2 * b2 - 1) .* (3 - 2 * b3) * d;

    x = I + 1j * Q;
end