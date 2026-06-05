function [C, v] = UpdateDecoderSOMP(w, v, B, C, RPos, HatG, HathRoubust, p, Gr, M, Q1, Q2)
    Gamma = 1;
    R = size(HathRoubust, 2);
    e = zeros(R * Q1 * Q2 + 1, 1);
    C = zeros(Gr, M);
    e(1) = 1;
    % temp = norm(e - [C' * HatG * B * w, sqrt(p / (Q1 * Q2)) * C' * reshape(HathRoubust, Gr, [])]' * v, 2)^2 + Gamma * norm(v ,2)^2;
    Phi = [HatG * B * w, sqrt(p) * reshape(HathRoubust, Gr, R*Q1*Q2) / sqrt(Q1 * Q2)];
    Phi = Phi';
    
    [pos, v] = RLS_SOMP(e, Phi, Gr, M, Gamma);
    % rPos = RPos(:, pos);
    for m = 1 : M
        C(pos(m), m) = 1;
        % vCurrent(m, k) = VTemp(pos(m), :);
    end
    v = v / norm(v, 2);
    % temp2 = norm(e - [C' * HatG * B * w, sqrt(p / (Q1 * Q2)) * C' * reshape(HathRoubust, Gr, [])]' * v, 2)^2 + Gamma * norm(v ,2)^2;
    % log2(1/temp2)
end