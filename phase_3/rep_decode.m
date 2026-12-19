function bits_hat = rep_decode(coded_hat, rep_factor, K)
% REP_DECODE Removes zero-padding and performs hard-decision majority voting.
%   coded_hat  : (N_coded x num_syms) matrix of demodulated coded bits
%   rep_factor : Repetition factor (e.g., 5)
%   K          : Number of information bits per OFDM symbol (51 or 204)

    num_syms = size(coded_hat, 2);

    % Strip trailing zero-padded bits
    useful = coded_hat(1 : K * rep_factor, :);

    % Group into rep_factor copies per information bit and take majority vote
    grouped  = reshape(useful, rep_factor, K, num_syms);
    votes    = sum(grouped, 1);
    bits_hat = double(reshape(votes, K, num_syms) > (rep_factor / 2));
end