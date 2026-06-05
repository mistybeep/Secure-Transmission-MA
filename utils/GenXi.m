function Xi = GenXi(L, rho, alpha, link_data, sigma)
    % variance = db2pow(rho) * link_data.d^(-alpha);
    variance = db2pow(rho) * link_data.d^(-alpha);
    % PL_dB = rho - 10 * alpha * log10(link_data.d);
    % sigma2 = 10^(PL_dB / 10);
    Xi = zeros(L, 1);
    Xi(1) = sqrt(variance) * (randn() + 1j * randn()) / sqrt(2);

    for i = 2 : L
        Xi(i) = (1 / (L-1)) * sqrt(variance) * (randn() + 1j * randn()) / sqrt(2); % 
    end

    Xi = Xi / sigma;

end

