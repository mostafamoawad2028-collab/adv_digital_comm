function bits_hat = bfsk_demodulate_coherent(r)
% BFSK_DEMODULATE_COHERENT Compares real correlator outputs: decide 1 if r2 > r1.

    bits_hat = double(real(r(2, :)) > real(r(1, :)));
end
