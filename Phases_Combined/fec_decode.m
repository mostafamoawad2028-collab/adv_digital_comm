function info_hat = fec_decode(rx_bits, code_type, n, k)
% FEC_DECODE Hard-decision decoder matching fec_encode.m.
%   rx_bits   : row vector of hard-decided coded bits (length multiple of n)
%   code_type : 'hamming' -> MATLAB decode(...,'hamming/binary')  (corrects 1 error)
%               'bch'     -> bchdec (bounded-distance, corrects up to t errors)

    if mod(numel(rx_bits), n) ~= 0
        error('Number of received bits must be a multiple of n = %d.', n);
    end

    rx = reshape(rx_bits, n, []).';             % each ROW is one received word

    switch lower(code_type)
        case 'hamming'
            dec = decode(rx, n, k, 'hamming/binary');   % (numCW x k)
        case 'bch'
            dec = bchdec(gf(rx, 1), n, k);
            dec = double(dec.x);
        otherwise
            error('code_type must be ''hamming'' or ''bch''.');
    end

    info_hat = reshape(dec.', 1, []);
end
