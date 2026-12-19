function plot_ber(EbN0_dB, ber_sim, ber_theory, labels, plot_title, y_lim)
% PLOT_BER Semilog BER plot: simulation (solid + markers) vs theory (dashed).
%   ber_sim, ber_theory : cell arrays of BER vectors
%   labels              : cell array of scheme names

    n = numel(ber_sim);
    colors  = lines(n);
    markers = {'o','s','^','d','v','>'};

    figure('Color', 'w');
    for i = 1:n
        semilogy(EbN0_dB, ber_sim{i}, ['-' markers{mod(i-1,6)+1}], ...
                 'Color', colors(i,:), 'LineWidth', 1.5, 'MarkerSize', 6);
        hold on;
    end
    for i = 1:n
        semilogy(EbN0_dB, ber_theory{i}, '--', 'Color', colors(i,:), 'LineWidth', 1.5);
    end

    grid on;
    set(gca, 'Color', 'w', 'XColor', 'k', 'YColor', 'k');
    xlabel('E_b/N_0 (dB)', 'FontSize', 12, 'FontWeight', 'bold');
    ylabel('Bit Error Rate (BER)', 'FontSize', 12, 'FontWeight', 'bold');
    title(plot_title, 'FontSize', 13, 'Color', 'k');
    legend([strcat(labels, ' (Sim)'), strcat(labels, ' (Theory)')], 'Location', 'southwest');
    ylim(y_lim);
end
