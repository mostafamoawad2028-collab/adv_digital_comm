function ber = coded_theory_ber(mod_type, n, k, t, EbN0_lin)
% CODED_THEORY_BER Approximate BER of a hard-decision bounded-distance (n,k,t)
% block code (Hamming t=1, BCH t=18 ...) over AWGN.
%
%   1) Channel (raw) bit error probability, using the SAME uncoded formulas as
%      theoretical_ber.m but at the coded-bit SNR  Ec/N0 = (k/n)*Eb/N0 :
%          p = theoretical_ber(mod_type, (k/n)*EbN0_lin)
%   2) Decoded information-bit error rate (Proakis/Lin-Costello approximation):
%          Pb ~= (1/n) * sum_{j=t+1}^{n} j * C(n,j) * p^j * (1-p)^(n-j)
%
%   mod_type : 'BPSK', 'QPSK' or '16QAM'

    p   = theoretical_ber(mod_type, (k / n) * EbN0_lin);
    ber = zeros(size(p));
    j   = (t + 1):n;

    for i = 1:numel(p)
        pi_ = min(max(p(i), realmin), 0.5);
        % log-domain binomial pmf to avoid overflow for n = 255
        logC = gammaln(n + 1) - gammaln(j + 1) - gammaln(n - j + 1);
        pmf  = exp(logC + j .* log(pi_) + (n - j) .* log(1 - pi_));
        ber(i) = sum(j .* pmf) / n;
    end
end
