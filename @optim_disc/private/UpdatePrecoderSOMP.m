function [w, B] = UpdatePrecoderSOMP(w, v, B, C, TPos, HatG, HatgRoubust, HathRoubust, Gt, Pt, p, Q1, Q2)

    K = size(HatgRoubust, 2);
    Nt = size(w, 1);
    nSample = Q1 * Q2;
    e = zeros(K * Q1 * Q2 + 1, 1);
    B = zeros(Gt, Nt);
    e(1) = 1;

    D_flat = reshape(pagemtimes(C', HathRoubust), size(v, 1), size(HathRoubust, 2) * nSample);
    T1 = (D_flat * D_flat') / nSample;
    sigma2_tot = p * real(v' * T1 * v) + norm(v, 2)^2;
    % temp = norm(e - [(v' * V1 * Q * G * P * W1)', (reshape(g, size(P, 1), [])' * P * W1)' / sqrt(Q1 * Q2)]' * w, 2)^2 + sigma2_tot / Pt * norm(w ,2)^2;
    HAug = (v' * C' * HatG)';
    
    for k = 1: K
        HAug = [HAug, (reshape(squeeze(HatgRoubust(:, k, :)), Gt, [])')' / sqrt(Q1 * Q2)];
    end
    HAug = HAug';
    [pos, w] = RLS_SOMP(e, HAug, Gt, Nt, sigma2_tot / Pt);
    % tPos = TPos(:, pos);
    for m = 1 : Nt
        B(pos(m), m) = 1;
        % vCurrent(m, k) = VTemp(pos(m), :);
    end
    % W = zeros(Gt, 1);
    % W(pos, :) = wTemp;
    % temp2 = norm(e - [(v' * V1 * Q * G * P * HatW1)', (reshape(g, size(P, 1), [])' * P * HatW1)' / sqrt(Q1 * Q2)]' * W, 2)^2 + sigma2_tot / Pt * norm(W ,2)^2;
    % 
    % if temp2 < temp
    %     w = sqrt(Pt) * wTemp / norm(wTemp);
    %     tPos = TPos(:, pos);
    % end

    w = sqrt(Pt) * w / norm(w);
end