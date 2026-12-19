function coded_mat = rep_encode(info_mat, rep_factor, N_coded)
% REP_ENCODE Rate 1/rep_factor repetition encoder with zero-padding.
%   info_mat   : (K x num_syms) matrix of information bits
%   rep_factor : Repetition factor (e.g., 5 for rate 1/5)
%   N_coded    : Target coded bits per OFDM symbol (256 for BPSK, 1024 for 16-QAM)

    [K, num_syms] = size(info_mat);
    num_pad = N_coded - K * rep_factor;

    if num_pad < 0
        error('Input bits exceed N_coded after repetition.');
    end

    % Repeat each bit rep_factor times, then pad remaining bits with zeros
    repeated  = repelem(info_mat, rep_factor, 1);
    coded_mat = [repeated; zeros(num_pad, num_syms)];
end