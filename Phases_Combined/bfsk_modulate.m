function x = bfsk_modulate(bits, Eb)
% BFSK_MODULATE Orthogonal signal-space representation of BFSK (Es = Eb).
%   Bit 0 -> [sqrt(Eb); 0]  (frequency f1)
%   Bit 1 -> [0; sqrt(Eb)]  (frequency f2)

    x = zeros(2, length(bits));
    x(1, bits == 0) = sqrt(Eb);
    x(2, bits == 1) = sqrt(Eb);
end
