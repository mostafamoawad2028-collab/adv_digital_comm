function h = generate_rayleigh_channel(num_symbols)
% GENERATE_RAYLEIGH_CHANNEL Generates complex Rayleigh flat-fading coefficients.
%   h = (hr + j*hi), where hr and hi ~ N(0, 1/2).

    %to achive variance =1/2 as required we mult the RV(hr,hi) with sqrt(1/2)   
    %Var(c·X) = c² · Var(X)
    hr = sqrt(0.5) * randn(1, num_symbols);
    hi = sqrt(0.5) * randn(1, num_symbols);
    
    h = hr + 1j * hi;
end