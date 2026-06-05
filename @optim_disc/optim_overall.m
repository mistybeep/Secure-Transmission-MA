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

    Gr = (2 * rhoSize + 1)^2;
    Gt = (2 * rhoSize + 1)^2;
    RPos = zeros(2, Gr);
    TPos = zeros(2, Gt);
    C = zeros(Gr, M);
    isInRange = @(pos, limit) (pos >= -1e-9) && (pos <= limit + 1e-9);
    ind = 0;
    xLow =  - rhoSize * lambda / 2;
    yLow = - rhoSize * lambda / 2;
    fla = 0;
    for gx=1:sqrt(Gr)
        for gy=1:sqrt(Gr)
            fla=fla+1;
            RPos(:, fla) = [(gx-1)*lambda/2 + xLow; (gy-1)*lambda/2+yLow];
            if isInRange((gx - 1) * lambda / 2 + xLow, 0.5 * (sqrt(M) - 1) * lambda) && isInRange((gy - 1) * lambda / 2 + yLow, 0.5 * (sqrt(M) - 1) * lambda)
                ind = ind + 1;
                C(fla, ind) = 1;
            end
        end
    end
    B = zeros(Gt, N);
    xLow =  - rhoSize * lambda / 2;
    yLow = - rhoSize * lambda / 2;
    fla = 0;
    ind = 0;
    for gx=1:sqrt(Gt)
        for gy=1:sqrt(Gt)
            fla=fla+1;
            TPos(:, fla) = [(gx-1)*lambda/2 + xLow; (gy-1)*lambda/2+yLow];
            if isInRange((gx - 1) * lambda / 2 + xLow, 0.5 * (sqrt(N) - 1) * lambda) && isInRange((gy - 1) * lambda / 2 + yLow, 0.5 * (sqrt(N) - 1) * lambda)
                ind = ind + 1;
                B(fla, ind) = 1;
            end
        end
    end
    h = zeros(M, R);
    
    thetaJammerDisc = zeros(MP, R, Q1*Q2);
    phiJammerDisc = zeros(MP, R, Q1*Q2);
    
    [~, HatG, ~] = GenChannel(TPos, RPos, lambda, dataset.BS_User.theta_tx, dataset.BS_User.phi_tx, dataset.BS_User.theta_rx, dataset.BS_User.phi_rx, XiUser);
    HatG = HatG / sqrt(sigma2);
    Hath = zeros(Gr, R);
    
    for r = 1 : R
        fieldNameJam_User = sprintf('J%d_User', r);
        thetaJamEst = dataset.(fieldNameJam_User).theta_rx - DeltaJam * 0.2;
        phiJamEst = dataset.(fieldNameJam_User).phi_rx + DeltaJam * 0.2;
        [~, Hath(:, r), ~] = GenChannel(zeros(2, 1), RPos, lambda, dataset.(fieldNameJam_User).theta_tx, dataset.(fieldNameJam_User).phi_tx, dataset.(fieldNameJam_User).theta_rx, dataset.(fieldNameJam_User).phi_rx, XiJam(:, r));
        Hath(:, r) = Hath(:, r) / sqrt(sigma2);
        for pp = 1 : Q1
            for q = 1 : Q2
                thetaJammerDisc(:, r, (pp - 1) * Q2 + q) = thetaJamEst - DeltaJam/2 + (pp-1)*DeltaJam/(Q1-1);
                phiJammerDisc(:, r, (pp - 1) * Q2 + q) = phiJamEst - DeltaJam/2 + (q-1)*DeltaJam/(Q2-1);
            end
        end
    end
    
    HathRoubust = zeros(Gr, R, Q1 * Q2);
    for r = 1 : R
        fieldNameJam_User = sprintf('J%d_User', r);
        for index = 1 : Q1 * Q2
            [~, HathRoubust(:, r, index), ~] = GenChannel(zeros(2, 1), RPos, lambda, dataset.(fieldNameJam_User).theta_tx, dataset.(fieldNameJam_User).phi_tx, thetaJammerDisc(:, r, index), phiJammerDisc(:, r, index), XiJam(:, r));
            HathRoubust(:, r, index) = HathRoubust(:, r, index) / sqrt(sigma2);
        end
    end
    
    g = zeros(N, K);
    Hatg = zeros(Gt, K);
    HatgRoubust = zeros(Gt, K, Q1 * Q2);
    
    thetaEveDisc = zeros(MP, K, Q1*Q2);
    phiEveDisc = zeros(MP, K, Q1*Q2);
    for k = 1 : K
        fieldName = sprintf('BS_Eve%d', k);
        thetaEveEst = dataset.(fieldName).theta_tx - DeltaEve * 0.2; 
        phiEveEst = dataset.(fieldName).phi_tx + DeltaEve * 0.2;
        [~, Hatg(:, k), ~] = GenChannel(TPos, zeros(2, 1), lambda, dataset.(fieldName).theta_tx, dataset.(fieldName).phi_tx, dataset.(fieldName).theta_rx, dataset.(fieldName).phi_rx, XiEve(:, k));
        Hatg(:, k) = Hatg(:, k) / sqrt(sigma2);
        for pp = 1 : Q1
            for q = 1 : Q2
                thetaEveDisc(:, k, (pp - 1) * Q2 + q) = thetaEveEst - DeltaEve/2 + (pp-1)*DeltaEve/(Q1-1);
                phiEveDisc(:, k, (pp - 1) * Q2 + q) = phiEveEst - DeltaEve/2 + (q-1)*DeltaEve/(Q2-1);
                [~, HatgRoubust(:, k, (pp - 1) * Q2 + q), ~] = GenChannel(TPos, zeros(2, 1), lambda, thetaEveDisc(:, k, (pp - 1) * Q2 + q), phiEveDisc(:, k, (pp - 1) * Q2 + q), dataset.(fieldName).theta_rx, dataset.(fieldName).phi_rx, XiEve(:, k));
                HatgRoubust(:, k, (pp - 1) * Q2 + q) = HatgRoubust(:, k, (pp - 1) * Q2 + q) / sqrt(sigma2);
            end
        end
    end
    
    rate = zeros(11, 1);
    G = C' * HatG * B;
    for r = 1 : R
        h(:, r) = C' * Hath(:, r);
    end
    for k = 1 : K
        g(:, k) = (Hatg(:, k)' * B)';
    end
    rate(1) = CalSecRate(w, v, G, h, g, p);
    
    for iter = 1 : 10
        [C, v] = UpdateDecoderSOMP(w, v, B, C, RPos, HatG, HathRoubust, p, Gr, M, Q1, Q2);
        for r = 1 : R
            h(:, r) = C' * Hath(:, r);
        end
        
        [w, B] = UpdatePrecoderSOMP(w, v, B, C, TPos, HatG, HatgRoubust, HathRoubust, Gt, Pt, p, Q1, Q2);
        G = C' * HatG * B;
        for k = 1 : K
            g(:, k) = (Hatg(:, k)' * B)';
        end
        rate(iter + 1) = CalSecRate(w, v, G, h, g, p);
    end
    rPos = RPos * C;
    tPos = TPos * B;
end