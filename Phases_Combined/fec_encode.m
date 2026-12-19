function coded = fec_encode(info_bits, code_type, n, k)
% FEC_ENCODE Block-encodes a bit stream with a (n,k) Hamming or BCH code.
%   info_bits : row vector, length must be a multiple of k
%   code_type : 'hamming' -> MATLAB encode(...,'hamming/binary')
%               'bch'     -> Communications Toolbox bchenc (Galois arrays)
%   coded     : row vector of length (numel(info_bits)/k)*n

    if mod(numel(info_bits), k) ~= 0
        error('Number of information bits must be a multiple of k = %d.', k);
    end

    msg = reshape(info_bits, k, []).';          % each ROW is one k-bit message word

    switch lower(code_type)
        case 'hamming'
            cw = encode(msg, n, k, 'hamming/binary');   % (numCW x n)
        case 'bch'
            cw = bchenc(gf(msg, 1), n, k);              % GF(2) array
            cw = double(cw.x);
        otherwise
            error('code_type must be ''hamming'' or ''bch''.');
    end

    coded = reshape(cw.', 1, []);               % back to one row vector
end
