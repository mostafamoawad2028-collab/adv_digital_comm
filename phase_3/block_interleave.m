function out_mat = block_interleave(in_mat, num_rows, num_cols)
% BLOCK_INTERLEAVE Matrix block interleaver (write row-by-row, read col-by-col).
%   in_mat : ((num_rows*num_cols) x num_syms) bit matrix

    if size(in_mat, 1) ~= num_rows * num_cols
        error('Input length must equal num_rows * num_cols.');
    end

    % Build permutation: fill num_rows x num_cols row-by-row, read col-by-col
    idx_mat = reshape(1 : num_rows * num_cols, num_cols, num_rows).';
    out_mat = in_mat(idx_mat(:), :);
end