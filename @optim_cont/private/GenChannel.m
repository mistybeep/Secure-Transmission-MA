function [F, H, G] = GenChannel(tPos, rPos, lambda, thetaTransmit, phiTransmit, thetaReceive, phiReceive, Sigma)
    Nt = size(tPos, 2); % 发射端天线数
    Nr = size(rPos, 2); % 接收端天线数
    L = length(thetaTransmit);
    thetaTransmit = deg2rad(thetaTransmit);
    phiTransmit = deg2rad(phiTransmit);
    thetaReceive = deg2rad(thetaReceive);
    phiReceive = deg2rad(phiReceive);
    if size(Sigma, 2) == 1
        Sigma = diag(Sigma);
    end

    % 初始化发射端场响应矩阵
    if Nt == 1
        G = ones(L, 1);
    else
        G = zeros(L, Nt); % 发射端场响应矩阵 G (L x Nt)

        % 计算发射端波矢量和场响应向量
        for m = 1:L
            n_t = [cos(thetaTransmit(m)) * cos(phiTransmit(m)); sin(thetaTransmit(m))];
            for nt = 1:Nt
                % 计算信号传播距离差 rho_t
                rho_t = n_t' * tPos(:, nt);
                % 计算相位差并填入场响应向量
                G(m, nt) = exp(1j * 2 * pi * rho_t / lambda);
            end
        end
    end

    % 初始化接收端场响应矩阵
    if Nr == 1
        F = ones(L, 1);
    else
        F = zeros(L, Nr); % 接收端场响应矩阵 F (M x Nr)

        for m = 1:L
            n_r = [cos(thetaReceive(m)) * cos(phiReceive(m)); sin(thetaReceive(m))];
            for nr = 1:Nr
                % 计算信号传播距离差 rho_r
                rho_r = n_r' * rPos(:, nr);
                % 计算相位差并填入场响应向量
                F(m, nr) = exp(1j * 2 * pi * rho_r / lambda);
            end
        end
    end

    % 计算信道矩阵 H = F^H * Sigma * G
    if Nr ~= 1
        H = F' * Sigma * G;
    else
        H = (F' * Sigma * G)';
    end

end