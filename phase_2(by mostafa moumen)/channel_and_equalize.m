function [y, x_eq] = channel_and_equalize(x, h, n)
% CHANNEL_AND_EQUALIZE Passes symbols through fading + AWGN and performs
% zero-forcing channel inversion assuming perfect channel knowledge.

    % Received symbols: y_k = (hr + j*hi)_k * x_k + (nc + j*ns)_k
    y = h .* x + n;
    
    % Channel inversion at the receiver
    x_eq = y ./ h;
end