function SNDR = theo_SNDR(N_bits, N, mu, lambda_bar)

    L = 2^N_bits - 1;

    k = (1:L).';

    g = 1 - cos(k*pi/(L+1));

    denominator = g .* ...
        (2*(g + lambda_bar) - mu*g);

    % Check that the steady-state expression is valid
    if any(denominator <= 0) || mu <= 0
        SNDR = NaN;
        return;
    end

    % Normalized average threshold-error variance
    error_variance_norm = ...
        (mu/N)*sum(1./denominator);

    % Analytical SNDR
    SNDR = 6.02*N_bits - 9.03 ...
        - 10*log10(1/12 + error_variance_norm);

end