function [tPos, u] = UpdateTransPosition(dataset, tPos, rPos, u, w, v, G, hRoubust, gRoubust, thetaEveDisc, phiEveDisc, p, XiUser, XiEve, K, Q1, Q2, lambda, rhoSize, rho)
    
    BarG = [cosd(dataset.BS_User.theta_tx)' .* cosd(dataset.BS_User.phi_tx)', sind(dataset.BS_User.theta_tx)'];
    BarF = [cosd(dataset.BS_User.theta_rx)' .* cosd(dataset.BS_User.phi_rx)', sind(dataset.BS_User.theta_rx)'];
    F_U = exp(1j * (2*pi/lambda) * BarF * rPos);
    % G_U = exp(1j * (2*pi/lambda) * BarG * tPos);    
    N = size(tPos, 2);
    L = size(thetaEveDisc, 1);

    nSample = Q1 * Q2;
    
    D_flat = reshape(hRoubust, size(v, 1), size(hRoubust, 2) * nSample);
    T1 = (D_flat * D_flat') / nSample;
    sigma2_tot = p * real(v' * T1 * v) + norm(v, 2)^2;

    iota = abs(v' * G * w)^2 / sigma2_tot;
    tau = sqrt(1 + iota) * v' * G * w / (abs(v' * G * w)^2 + sigma2_tot);
    f = reshape(gRoubust, N, K * nSample); 
    term1 = (f * f') / nSample;
    nu = real(w' * term1 * w) / (1 + real(w' * term1 * w));

    W = w * w';
    V = v * v';
    for ii = 1 : 300
        
        f1 = obj_func(tPos, v, w, tau, iota, nu, lambda, BarG, F_U, XiUser, thetaEveDisc, phiEveDisc, XiEve, K, nSample, u, rho);
        for n = 1 : N
            grad = CalGrad(n, BarG, tPos, XiUser, F_U, iota, tau, nu, v, w, V, W, lambda, thetaEveDisc, phiEveDisc, XiEve, K, nSample, N, L, u, rho);
            D = size(tPos, 1);
            Hessian = zeros(D, D);
            epsilon_fd = 1e-8; 
            for d = 1 : D
                tPos_plus = tPos;
                tPos_plus(d, n) = tPos_plus(d, n) + epsilon_fd;
                grad_plus = CalGrad(n, BarG, tPos_plus, XiUser, F_U, iota, tau, nu, v, w, V, W, lambda, thetaEveDisc, phiEveDisc, XiEve, K, nSample, N, L, u, rho);
                tPos_minus = tPos;
                tPos_minus(d, n) = tPos_minus(d, n) - epsilon_fd;
                grad_minus = CalGrad(n, BarG, tPos_minus, XiUser, F_U, iota, tau, nu, v, w, V, W, lambda, thetaEveDisc, phiEveDisc, XiEve, K, nSample, N, L, u, rho);
                Hessian(:, d) = (grad_plus - grad_minus) / (2 * epsilon_fd);
            end
            Hessian = (Hessian + Hessian') / 2;
            [~, D_eig] = eig(Hessian);
            eigenvalues = max(max(real(diag(D_eig))), 0) + 1e3;
            tPos(:, n) = min(max(tPos(:, n) - grad / eigenvalues, - rhoSize * lambda / 2), rhoSize * lambda / 2);
        end
        f2 = obj_func(tPos, v, w, tau, iota, nu, lambda, BarG, F_U, XiUser, thetaEveDisc, phiEveDisc, XiEve, K, nSample, u, rho);
        if abs(f1 - f2) < 1e-6
            break;
        end
    end

    u = UpdateAul(tPos, u, lambda / 2, N);
end

function grad_tn = CalGrad(n, BarG, tPos, XiUser, F_U, iota, tau, nu, v, w, V, W, lambda, thetaEveDisc, phiEveDisc, XiEve, K, nSample, N, L, z, rho)
    % max_physical_step = lambda / 100;
    G_U = exp(1j * (2*pi/lambda) * BarG * tPos);
    G = F_U' * diag(XiUser) * G_U;
    J_G = -sqrt(1+iota) * tau * v * w' + abs(tau)^2 * V * G * W;
    P_U = diag(XiUser)' * F_U * J_G;
    p_Un = P_U(:, n);
    g_Un = G_U(:, n);
    grad_tn = -(4*pi/lambda) * imag( BarG' * (conj(p_Un) .* g_Un) ) + 2*rho*(tPos(:, n) - z(:, n));

    for k = 1 : K
        XiE = XiEve(:, k);
        theta_all = thetaEveDisc(:, k, :); theta_vec = theta_all(:);
        phi_all   = phiEveDisc(:, k, :);   phi_vec   = phi_all(:);
        BarGEve_all = [cosd(theta_vec) .* cosd(phi_vec), sind(theta_vec)];
        G_Ek_tx_all = exp(1j * (2*pi/lambda) * BarGEve_all * tPos);
        G_tensor = reshape(G_Ek_tx_all, L, nSample * N);
        g_temp   = XiE.' * G_tensor;    % 1 x (S*N)
        g_all    = reshape(g_temp, nSample, N); % S x N，每行即为一个样本的 g_k_H
        gW_all = g_all * W; % S x N
        gW_n = gW_all(:, n);
        u_stretched_n = repelem(conj(gW_n), L, 1); % 维度: (L*S) x 1
        x_rep = repmat(XiE, nSample, 1);                % 维度: (L*S) x 1
        J_n_conj = (1-nu) * (x_rep .* u_stretched_n); % 维度: (L*S) x 1
        G_Ek_tx_n = G_Ek_tx_all(:, n); % 维度: (L*S) x 1
        grad_tn = grad_tn - (4*pi/lambda) * imag( BarGEve_all' * (J_n_conj .* G_Ek_tx_n) ) / nSample;
    end
end
% % for index = 1 : nSample
            %     BarGEve = [cos(thetaEveDisc(:, k, index)) .* cos(phiEveDisc(:, k, index)), sin(thetaEveDisc(:, k, index))];
            %     G_Ek_tx = exp(1j * (2*pi/lambda) * BarGEve * tPos);
            %     g_k_H = ones(1, size(diag(XiEve(:, k)), 1)) * diag(XiEve(:, k)) * G_Ek_tx;
            %     J_Ek = (1-nu) * diag(XiEve(:, k))' * ones(size(diag(XiEve(:, k)), 1), 1) * g_k_H * W;
            %     p_Ekn = J_Ek(:, n);
            %     g_Ekn = G_Ek_tx(:, n);
            %     grad_tn = grad_tn - (4*pi/lambda) * imag(BarGEve' * (conj(p_Ekn) .* g_Ekn) ) / (nSample);
            % end

function f = obj_func(tPos, v, w, tau, iota, nu, lambda, BarG, F_U, XiUser, thetaEveDisc, phiEveDisc, XiEve, K, nSample, z, rho)
    G_U = exp(1j * (2*pi/lambda) * BarG * tPos);
    G = F_U' * diag(XiUser) * G_U;

    term1 = -2 * sqrt(1+iota) * real(conj(tau) * v' * G * w);
    term2 = abs(tau)^2 * abs(v' * G * w)^2; 
    
    term3 = 0;
    for k = 1:K
        for index = 1 : nSample
            BarGEve = [cosd(thetaEveDisc(:, k, index)) .* cosd(phiEveDisc(:, k, index)), sind(thetaEveDisc(:, k, index))];
            G_Ek_tx = exp(1j * (2*pi/lambda) * BarGEve * tPos);
            g_k_H = ones(1, size(diag(XiEve(:, k)), 1)) * diag(XiEve(:, k)) * G_Ek_tx;
            term3 = term3 + abs(g_k_H * w)^2;
        end
    end
    %  + rho * norm(tPos - z, 'fro')^2
    f = term1 + term2 + (1-nu) * term3 / (nSample);
end

function b = UpdateAul(r, b, D, M)
    for m = 1 : M
        r_m = r(:, m);
        
        A = [];
        for l = 1:M
            if l ~= m
                if norm(r_m - b(:, l)) < D - 1e-6
                    A = [A, l];
                end
            end
        end
        
        if isempty(A)
            b(:, m) = r_m;
            continue;
        end
        
        candidates = [];
        for l = 1:M
            if l ~= m
                vec = r_m - b(:, l);
                dist = norm(vec);
                if dist < 1e-9
                    vec = [1; 0];
                    dist = 1;
                end
                cand = b(:, l) + D * (vec / dist);
                candidates = [candidates, cand];
            end
        end
        for i = 1:M
            if i ~= m
                for j = (i+1):M
                    if j ~= m
                        c1 = b(:, i);
                        c2 = b(:, j);
                        d_centers = norm(c1 - c2);
                        if d_centers > 1e-7 && d_centers <= 2*D + 1e-6
                            mid = (c1 + c2) / 2;
                            h = sqrt(max(0, D^2 - (d_centers/2)^2));
                            dir = (c2 - c1) / d_centers;
                            dir_perp = [-dir(2); dir(1)]; 
                            cand1 = mid + h * dir_perp;
                            cand2 = mid - h * dir_perp;
                            candidates = [candidates, cand1, cand2];
                        end
                    end
                end
            end
        end
        
        best_cand = r_m; 
        min_dist = inf;
        for idx = 1:size(candidates, 2)
            cand = candidates(:, idx);
            is_feasible = true;
            for l = 1:M
                if l ~= m
                    if norm(cand - b(:, l)) < D - 1e-5
                        is_feasible = false;
                        break;
                    end
                end
            end
            if is_feasible
                cost = norm(cand - r_m);
                if cost < min_dist
                    min_dist = cost;
                    best_cand = cand;
                end
            end
        end
        
        b(:, m) = best_cand;
    end
end