function x = qpsk_nongray_modulate(bits, Eb)
% QPSK_NONGRAY_MODULATE Natural-binary (non-Gray) QPSK mapping, Es = 2*Eb:
%     00 -> (-1-1j), 01 -> (-1+1j), 10 -> (+1+1j), 11 -> (+1-1j)  (x sqrt(Eb))
%   This is the Gray mapping (qpsk_modulate) applied after the bit precoding
%   b1' = b0 XOR b1, so the existing QPSK modulator is reused.

    if mod(length(bits), 2) ~= 0
        error('Number of bits for QPSK must be even.');
    end

    bits_g = bits;
    bits_g(2:2:end) = xor(bits(1:2:end), bits(2:2:end));
    x = qpsk_modulate(double(bits_g), Eb);
end
