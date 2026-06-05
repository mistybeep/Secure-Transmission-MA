function v = UpdateDecoder(w, v, G, hRoubust, p, Q1, Q2)
    nSample = Q1 * Q2;
    Gw = G * w;
    H_flat = reshape(hRoubust, size(v, 1), size(hRoubust, 2) * nSample);
    T = (H_flat * H_flat') / nSample;
    v = (Gw * Gw' + p * T + eye(size(v, 1))) \ Gw;
    v = v / norm(v, 2);
end