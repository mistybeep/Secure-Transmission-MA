function w = UpdatePrecoder(w, v, G, hRoubust, gRoubust, Pt, p, Q1, Q2)
    K = size(gRoubust, 2);
    Nt = size(w, 1);
    nSample = Q1 * Q2;
    
    D_flat = reshape(hRoubust, size(v, 1), size(hRoubust, 2) * nSample);
    T1 = (D_flat * D_flat') / nSample;
    sigma2_tot = p * real(v' * T1 * v) + norm(v, 2)^2;
    h_u = (v' * G)';
    A = h_u * h_u' + (sigma2_tot / Pt) * eye(Nt);
    B = (sigma2_tot / Pt) * eye(Nt);
    
    C = zeros(Nt, Nt, K);
    D = zeros(Nt, Nt, K);
    for k = 1 : K
        f_k = reshape(gRoubust(:, k, :), Nt, nSample); 
        term1 = (f_k * f_k') / nSample;
        C(:, :, k) = (1 / (K * Pt)) * eye(Nt) + term1;
        D(:, :, k) = (1 / Pt) * eye(Nt);
    end

    w_B = sqrt(Pt) * (v' * G)' / norm(v' * G, 2);
    % w_B = w;
    L_history = [];
    
    max_iter = 30;
    
    for iter = 1 : max_iter
        val_U1 = real(w_B' * A * w_B);
        val_V1 = real(w_B' * B * w_B);
        
        U2 = zeros(K, 1);
        V2 = zeros(K, 1);
        for k = 1:K
            U2(k) = real(w_B' * C(:, :, k) * w_B);
            V2(k) = real(w_B' * D(:, :, k) * w_B);
        end
        
        sum_term = sum(U2 ./ V2);
        L_val = (val_U1 / val_V1) / sum_term;
        % L_val = CalSecRateWorst(w, v, W1, V1, P, Q, G, h, g, p, Q1, Q2);
        L_history = [L_history; L_val];
        
        N_mat = A / val_U1;
        M_mat = B / val_V1;
        
        for k = 1:K
            weight_k = (U2(k) / V2(k)) / sum_term;
            N_mat = N_mat + weight_k * (D(:, :, k) / V2(k));
            M_mat = M_mat + weight_k * (C(:, :, k) / U2(k));
        end
        
        N_mat = N_mat * (val_U1 / val_V1);
        M_mat = M_mat * sum_term;
        
        N_mat = (N_mat + N_mat') / 2;
        M_mat = (M_mat + M_mat') / 2;
        
        % [V_eig, D_eig] = eig(N_mat, M_mat);
        % [~, max_idx] = max(real(diag(D_eig)));
        w_B = M_mat \ N_mat * w_B;
        
        % 满足功率约束
        w_B = sqrt(Pt) * w_B / norm(w_B);
        
        if iter > 1
            if abs(L_val - L_history(end-1)) < 1e-5
                break;
            end
        end
    end
    
    w = w_B;
    % figure;
    % plot(1:length(L_history), L_history, '-ob', 'LineWidth', 1.5, 'MarkerSize', 5, 'MarkerFaceColor', 'b');
    % title('UpdatePrecoder Convergence'); grid on;
end