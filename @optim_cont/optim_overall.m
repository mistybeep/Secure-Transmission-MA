function [rate, w, v, tPos, rPos] = optim_overall(obj)

    % =========================================================================
    dataset   = obj.dataset;
    Pt        = obj.Pt;
    N         = obj.N;
    M         = obj.M;
    MP        = obj.MP;
    R         = obj.R;
    K         = obj.K;
    Q1        = obj.Q1;
    Q2        = obj.Q2;
    DeltaJam  = obj.DeltaJam;
    DeltaEve  = obj.DeltaEve;
    XiUser    = obj.XiUser;
    XiJam     = obj.XiJam;
    XiEve     = obj.XiEve;
    tPos      = obj.tPos;
    rPos      = obj.rPos;
    v         = obj.v;       
    w         = obj.w;      
    rhoSize   = obj.rhoSize;
    lambda    = obj.lambda;
    p         = obj.p;
    sigma2    = obj.sigma2;
    % =========================================================================

    h = zeros(M, R);
    thetaJammerDisc = zeros(MP, R, Q1*Q2);
    phiJammerDisc = zeros(MP, R, Q1*Q2);
    [~, G, ~] = GenChannel(tPos, rPos, lambda, dataset.BS_User.theta_tx, dataset.BS_User.phi_tx, dataset.BS_User.theta_rx, dataset.BS_User.phi_rx, XiUser);
    G = G / sqrt(sigma2);
    for r = 1 : R
        fieldNameJam_User = sprintf('J%d_User', r);
        thetaJamEst = dataset.(fieldNameJam_User).theta_rx - DeltaJam * 0.2;
        phiJamEst = dataset.(fieldNameJam_User).phi_rx + DeltaJam * 0.2;
        % hEst(:, r) = GenChannel(dataset.(fieldName).theta_tx, dataset.(fieldName).phi_tx, thetaJamEst, phiJamEst, 1, 1, sqrt(Mu), sqrt(Mu), XiJam(:, r, jj)) / sqrt(sigma2);
        [~, h(:, r), ~] = GenChannel(zeros(2, 1), rPos, lambda, dataset.(fieldNameJam_User).theta_tx, dataset.(fieldNameJam_User).phi_tx, dataset.(fieldNameJam_User).theta_rx, dataset.(fieldNameJam_User).phi_rx, XiJam(:, r));
        h(:, r) = h(:, r) / sqrt(sigma2);
        for pp = 1 : Q1
            for q = 1 : Q2
                thetaJammerDisc(:, r, (pp - 1) * Q2 + q) = thetaJamEst - DeltaJam/2 + (pp-1)*DeltaJam/(Q1-1);
                phiJammerDisc(:, r, (pp - 1) * Q2 + q) = phiJamEst - DeltaJam/2 + (q-1)*DeltaJam/(Q2-1);
            end
        end
    end
    hRoubust = zeros(M, R, Q1 * Q2);
    for r = 1 : R
        fieldNameJam_User = sprintf('J%d_User', r);
        for index = 1 : Q1 * Q2
            [~, hRoubust(:, r, index), ~] = GenChannel(zeros(2, 1), rPos, lambda, dataset.(fieldNameJam_User).theta_tx, dataset.(fieldNameJam_User).phi_tx, thetaJammerDisc(:, r, index), phiJammerDisc(:, r, index), XiJam(:, r));
            hRoubust(:, r, index) = hRoubust(:, r, index) / sqrt(sigma2);
        end
    end
    
    g = zeros(N, K);
    gRoubust = zeros(N, K, Q1 * Q2);
    thetaEveDisc = zeros(MP, K, Q1*Q2);
    phiEveDisc = zeros(MP, K, Q1*Q2);
    for k = 1 : K
        fieldName = sprintf('BS_Eve%d', k);
        thetaEveEst = dataset.(fieldName).theta_tx - DeltaEve * 0.2; %  
        phiEveEst = dataset.(fieldName).phi_tx + DeltaEve * 0.2;
        [~, g(:, k), ~] = GenChannel(tPos, zeros(2, 1), lambda, dataset.(fieldName).theta_tx, dataset.(fieldName).phi_tx, dataset.(fieldName).theta_rx, dataset.(fieldName).phi_rx, XiEve(:, k));
        g(:, k) = g(:, k) / sqrt(sigma2);
        for pp = 1 : Q1
            for q = 1 : Q2
                thetaEveDisc(:, k, (pp - 1) * Q2 + q) = thetaEveEst - DeltaEve/2 + (pp-1)*DeltaEve/(Q1-1);
                phiEveDisc(:, k, (pp - 1) * Q2 + q) = phiEveEst - DeltaEve/2 + (q-1)*DeltaEve/(Q2-1);
                [~, gRoubust(:, k, (pp - 1) * Q2 + q), ~] = GenChannel(tPos, zeros(2, 1), lambda, thetaEveDisc(:, k, (pp - 1) * Q2 + q), phiEveDisc(:, k, (pp - 1) * Q2 + q), dataset.(fieldName).theta_rx, dataset.(fieldName).phi_rx, XiEve(:, k));
                gRoubust(:, k, (pp - 1) * Q2 + q) = gRoubust(:, k, (pp - 1) * Q2 + q) / sqrt(sigma2);
            end
        end
    end
    rate = zeros(11, 1);
    rate(1) = CalSecRate(w, v, G, h, g, p);
    rho = 5;

    u = tPos;
    z = rPos;
    
    for iter = 1 : 10
        v = UpdateDecoder(w, v, G, hRoubust, p, Q1, Q2);
        % CalSecRate(w, v, G, h, g, p)
        [rPos, z] = UpdateRecPosition(dataset, tPos, rPos, z, w, v, G, hRoubust, thetaJammerDisc, phiJammerDisc, p, XiUser, XiJam, R, Q1, Q2, lambda, rhoSize, rho);
        [~, G, ~] = GenChannel(tPos, rPos, lambda, dataset.BS_User.theta_tx, dataset.BS_User.phi_tx, dataset.BS_User.theta_rx, dataset.BS_User.phi_rx, XiUser);
        G = G / sqrt(sigma2);
        for r = 1 : R
            fieldNameJam_User = sprintf('J%d_User', r);
            [~, h(:, r), ~] = GenChannel(zeros(2, 1), rPos, lambda, dataset.(fieldNameJam_User).theta_tx, dataset.(fieldNameJam_User).phi_tx, dataset.(fieldNameJam_User).theta_rx, dataset.(fieldNameJam_User).phi_rx, XiJam(:, r));
            h(:, r) = h(:, r) / sqrt(sigma2);
            for index = 1 : Q1 * Q2
                [~, hRoubust(:, r, index), ~] = GenChannel(zeros(2, 1), rPos, lambda, dataset.(fieldNameJam_User).theta_tx, dataset.(fieldNameJam_User).phi_tx, thetaJammerDisc(:, r, index), phiJammerDisc(:, r, index), XiJam(:, r));
                hRoubust(:, r, index) = hRoubust(:, r, index) / sqrt(sigma2);
            end
        end
        w = UpdatePrecoder(w, v, G, hRoubust, gRoubust, Pt, p, Q1, Q2);
        [tPos, u] = UpdateTransPosition(dataset, tPos, rPos, u, w, v, G, hRoubust, gRoubust, thetaEveDisc, phiEveDisc, p, XiUser, XiEve, K, Q1, Q2, lambda, rhoSize, rho);
        [~, G, ~] = GenChannel(tPos, rPos, lambda, dataset.BS_User.theta_tx, dataset.BS_User.phi_tx, dataset.BS_User.theta_rx, dataset.BS_User.phi_rx, XiUser);
        G = G / sqrt(sigma2);
        for k = 1 : K
            fieldName = sprintf('BS_Eve%d', k);
            [~, g(:, k), ~] = GenChannel(tPos, zeros(2, 1), lambda, dataset.(fieldName).theta_tx, dataset.(fieldName).phi_tx, dataset.(fieldName).theta_rx, dataset.(fieldName).phi_rx, XiEve(:, k));
            g(:, k) = g(:, k) / sqrt(sigma2);
            for index = 1 : Q1 * Q2
                [~, gRoubust(:, k, index), ~] = GenChannel(tPos, zeros(2, 1), lambda, thetaEveDisc(:, k, index), phiEveDisc(:, k, index), dataset.(fieldName).theta_rx, dataset.(fieldName).phi_rx, XiEve(:, k));
                gRoubust(:, k, index) = gRoubust(:, k, index) / sqrt(sigma2);
            end
        end
        rho = 1.2*rho;
        rate(iter + 1) = CalSecRate(w, v, G, h, g, p);
    end
end