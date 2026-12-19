function out_mat = block_deinterleave(in_mat, num_rows, num_cols)
% BLOCK_DEINTERLEAVE Matrix block de-interleaver (write col-by-col, read row-by-row).
%   in_mat : ((num_rows*num_cols) x num_syms) bit matrix

    if size(in_mat, 1) ~= num_rows * num_cols
        error('Input length must equal num_rows * num_cols.');
    end

    % Build inverse permutation: fill num_rows x num_cols col-by-col, read row-by-row
    idx_mat = reshape(1 : num_rows * num_cols, num_rows, num_cols).';
    out_mat = in_mat(idx_mat(:), :);
end