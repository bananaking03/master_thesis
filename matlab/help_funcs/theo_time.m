%% Function: calculate 95%% convergence iterations
function [i_RMS,i_worst] = theo_time(N_bits,mu,lambda_bar)

    L = 2^N_bits-1;
    k = (1:L).';

    g = 1-cos(k*pi/(L+1));

    r = 1-mu*g./(g+lambda_bar);

    rho = max(abs(r));

    % Check stability
    if mu <= 0 || rho >= 1
        i_RMS = NaN;
        i_worst = NaN;
        return;
    end

    % Worst-case convergence
    if rho == 0
        i_worst = 1;
    else
        i_worst = ceil(log(0.05)/log(rho));
    end

    % RMS convergence:
    % sqrt(mean(r.^(2*i))) <= 0.05

    low = 0;
    high = i_worst;

    while low < high

        mid = floor((low+high)/2);

        rms_error = sqrt(mean(abs(r).^(2*mid)));

        if rms_error <= 0.05
            high = mid;
        else
            low = mid+1;
        end
    end

    i_RMS = low;

end