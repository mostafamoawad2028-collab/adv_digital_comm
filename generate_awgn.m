function n = generate_awgn(num_symbols, N0)
% GENERATE_AWGN Generates complex Additive White Gaussian Noise.
%   n = (nc + j*ns), where nc and ns ~ N(0, N0/2).

    sigma_n = sqrt(N0 / 2); % Standard deviation for variance = N0/2
    nc = sigma_n * randn(1, num_symbols);
    ns = sigma_n * randn(1, num_symbols);
    
    n = nc + 1j * ns;
end