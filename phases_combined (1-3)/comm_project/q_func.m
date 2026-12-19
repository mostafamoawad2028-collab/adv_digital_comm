function q = q_func(x)
% Q_FUNC Gaussian tail probability Q(x) = 0.5*erfc(x/sqrt(2)).

    q = 0.5 * erfc(x / sqrt(2));
end
