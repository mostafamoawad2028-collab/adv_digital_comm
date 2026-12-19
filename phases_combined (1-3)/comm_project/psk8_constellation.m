function const = psk8_constellation(Eb)
% PSK8_CONSTELLATION Returns the 8PSK constellation (Es = 3*Eb) indexed by the
% decimal value of the bit group [b0 b1 b2] (index = dec + 1).
%   000->0, 001->pi/4, 010->3pi/4, 011->pi/2,
%   100->7pi/4, 101->3pi/2, 110->pi, 111->5pi/4

    angles = [0, pi/4, 3*pi/4, pi/2, 7*pi/4, 3*pi/2, pi, 5*pi/4];
    const  = sqrt(3 * Eb) * exp(1j * angles);   % 1x8 row vector
end
