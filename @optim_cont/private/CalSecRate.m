function rate = CalSecRate(w, v, G, h, g, p)

    Ru = log2(1 + abs(v' * G * w)^2 / (p * norm(v' * h, 'fro')^2 + norm(v, 2)^2));

    Re = log2(1 + norm(g' * w, 2)^2);
    % abs(g(:, 1)' * w)^2
    % abs(g(:, 2)' * w)^2
    rate = Ru-Re;
    % rate = max(Ru-Re, 0);

end