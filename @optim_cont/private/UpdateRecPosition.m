function [rPos, z] = UpdateRecPosition(dataset, tPos, rPos, z, w, v, G, hRoubust, thetaJamDisc, phiJamDisc, p, XiUser, XiJam, R, Q1, Q2, lambda, rhoSize, rho)
    BarG = [cosd(dataset.BS_User.theta_tx)' .* cosd(dataset.BS_User.phi_tx)', sind(dataset.BS_User.theta_tx)'];
    BarF = [cosd(dataset.BS_User.theta_rx)' .* cosd(dataset.BS_User.phi_rx)', sind(dataset.BS_User.theta_rx)'];
    G_U = exp(1j * (2*pi/lambda) * BarG * tPos);

    M = size(rPos, 2);
    L = size(thetaJamDisc, 1);

    nSample = Q1 * Q2;

    D_flat = reshape(hRoubust, size(v, 1), size(hRoubust, 2) * nSample);
    T1 = (D_flat * D_flat') / nSample;
    sigma2_tot = p * real(v' * T1 * v) + norm(v, 2)^2;

    kappa = abs(v' * G * w)^2 / sigma2_tot;

    W = w * w';
    V = v * v';

    for ii = 1 : 300
        
        f1 = obj_func(rPos, v, w, kappa, lambda, BarF, G_U, XiUser, thetaJamDisc, phiJamDisc, XiJam, R, nSample, p, z, rho);
        for m = 1 : M
            grad = CalGrad(m, BarF, rPos, XiUser, G_U, kappa, v, w, V, W, lambda, thetaJamDisc, phiJamDisc, XiJam, p, R, nSample, M, L, z, rho);
            D = size(rPos, 1);
            Hessian = zeros(D, D);
            epsilon_fd = 1e-8; 
            for d = 1 : D
                rPos_plus = rPos;
                rPos_plus(d, m) = rPos_plus(d, m) + epsilon_fd;
                grad_plus = CalGrad(m, BarF, rPos_plus, XiUser, G_U, kappa, v, w, V, W, lambda, thetaJamDisc, phiJamDisc, XiJam, p, R, nSample, M, L, z, rho);
                rPos_minus = rPos;
                rPos_minus(d, m) = rPos_minus(d, m) - epsilon_fd;
                grad_minus = CalGrad(m, BarF, rPos_minus, XiUser, G_U, kappa, v, w, V, W, lambda, thetaJamDisc, phiJamDisc, XiJam, p, R, nSample, M, L, z, rho);
                Hessian(:, d) = (grad_plus - grad_minus) / (2 * epsilon_fd);
            end
            Hessian = (Hessian + Hessian') / 2;
            [~, D_eig] = eig(Hessian);
            eigenvalues = max(max(real(diag(D_eig))), 0) + 1e3;
            rPos(:, m) = min(max(rPos(:, m) - grad / eigenvalues, - rhoSize * lambda / 2), rhoSize * lambda / 2);
        end
        f2 = obj_func(rPos, v, w, kappa, lambda, BarF, G_U, XiUser, thetaJamDisc, phiJamDisc, XiJam, R, nSample, p, z, rho);
        if abs(f1 - f2) < 1e-6
            break;
        end
    end

    z = UpdateAul(rPos, z, lambda / 2, M);

end

function grad_rm = CalGrad(m, BarF, rPos, XiUser, G_U, kappa, v, w, V, W, lambda, thetaJamDisc, phiJamDisc, XiJam, p, R, nSample, M, L, z, rho)
    % max_physical_step = lambda / 100;
    F_U = exp(1j * (2*pi/lambda) * BarF * rPos);
    G = F_U' * diag(XiUser) * G_U;
    J_G = - V * G * W;
    Q_U = (J_G * G_U' * diag(XiUser)').';
    q_Un = Q_U(:, m);
    f_Un = F_U(:, m);
    grad_rm = - (4*pi/lambda) * imag( BarF.' * ((q_Un) .* f_Un) ) + 2*rho*(rPos(:, m) - z(:, m));

    for r = 1 : R
        XiJ = XiJam(:, r);
        theta_all = thetaJamDisc(:, r, :); theta_vec = theta_all(:);
        phi_all   = phiJamDisc(:, r, :);   phi_vec   = phi_all(:);
        BarFJam_all = [cosd(theta_vec) .* cosd(phi_vec), sind(theta_vec)]; 
        F_Jr_rx_all = exp(1j * (2*pi/lambda) * BarFJam_all * rPos);
        F_tensor = reshape(F_Jr_rx_all, L, nSample * M);
        s_H = conj(XiJ).';         % 1 x L 的行向量
        h_H_temp = s_H * F_tensor; % 1 x (S*N)
        h_H_all = reshape(h_H_temp, nSample, M);
        c_all = h_H_all * v; % 维度: S x 1
        v_m = v(m);
        cv_m_scaled = kappa * p * (conj(c_all) * v_m);
        u_stretched_m = repelem(cv_m_scaled, L, 1); 
        s_conj_rep    = repmat(conj(XiJ), nSample, 1);   
        q_m = s_conj_rep .* u_stretched_m; 
        f_m = F_Jr_rx_all(:, m);
        grad_rm = grad_rm - (4*pi/lambda) * imag( BarFJam_all' * (q_m .* f_m) ) / nSample;
    end
end

function f = obj_func(rPos, v, w, kappa, lambda, BarF, G_U, XiUser, thetaJamDisc, phiJamDisc, XiJam, R, nSample, p, z, rho)
    F_U = exp(1j * (2*pi/lambda) * BarF * rPos);
    G = F_U' * diag(XiUser) * G_U;
    
    term3 = 0;
    for r = 1:R
        for index = 1 : nSample
            BarFJam = [cosd(thetaJamDisc(:, r, index)) .* cosd(phiJamDisc(:, r, index)), sind(thetaJamDisc(:, r, index))];
            F = exp(1j * (2*pi/lambda) * BarFJam * rPos);
            h = F' * diag(XiJam(:, r)) * ones(length(XiJam(:, r)), 1);
            term3 = term3 + abs(v' * h)^2;
        end
    end
    f = kappa * (p * term3 / (nSample) + norm(v, 2)^2) - abs(v' * G * w)^2;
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