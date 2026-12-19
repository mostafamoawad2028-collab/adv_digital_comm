function x = bpsk_modulate(bits, Eb)
% BPSK_MODULATE Maps binary bits {0, 1} to polar NRZ BPSK symbols.

%   0 -> -sqrt(Eb), 1 -> +sqrt(Eb)
    x = (2 * bits - 1) * sqrt(Eb);
end