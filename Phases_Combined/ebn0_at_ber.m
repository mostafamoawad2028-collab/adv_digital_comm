function x = ebn0_at_ber(EbN0_dB, ber, target)
% EBN0_AT_BER Eb/N0 (dB) at which a (decreasing) BER curve first reaches 'target'.
%   Log-linear interpolation. Returns NaN if the curve never reaches it.

    ber = max(ber, realmin);
    idx = find(ber <= target, 1, 'first');
    if isempty(idx) || idx == 1
        x = NaN;
        return;
    end
    x = interp1(log10(ber([idx-1 idx])), EbN0_dB([idx-1 idx]), log10(target));
end
