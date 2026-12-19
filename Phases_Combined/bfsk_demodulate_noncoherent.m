function bits_hat = bfsk_demodulate_noncoherent(r)
% BFSK_DEMODULATE_NONCOHERENT Envelope/energy detector: decide 1 if |r2|^2 > |r1|^2.

    bits_hat = double(abs(r(2, :)).^2 > abs(r(1, :)).^2);
end
