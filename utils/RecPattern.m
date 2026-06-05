function RecPattern(dataset, rPos, v, R, Nr, lambda)
    
    N1 = sqrt(Nr);
    N2 = sqrt(Nr);
    thetaUser = (squeeze(dataset.BS_User.theta_rx(1)));
    phiUser = (squeeze(dataset.BS_User.phi_rx(1)));
    
    thetaJam = zeros(R, 1);
    phiJam = zeros(R, 1);
    for r = 1 : R
        fieldName = sprintf('J%d_User', r);
        thetaJam(r) = (squeeze(dataset.(fieldName).theta_rx(1)));
        phiJam(r) = (squeeze(dataset.(fieldName).phi_rx(1)));
    end
    % a = CreateSteer(thetaJam(1), phiJam(1), N1, N2);
    % abs(v' * V1 * Q * a)^2
    % a = CreateSteer(thetaJam(2), phiJam(2), N1, N2);
    % abs(v' * V1 * Q * a)^2
    thetaSample = 0 : 1 : 90;
    phiSample = -180 : 1 : 0;

    PatternResult = zeros(length(thetaSample), length(phiSample));

    for i = 1 : length(thetaSample)
        for j = 1 : length(phiSample)
            theta = (thetaSample(i));
            phi = (phiSample(j));
            F = CreateSteer(rPos, theta, phi, Nr, lambda);
            PatternResult(i, j) = abs(v' * conj(F))^2;
        end
    end
    % 创建网格坐标
    [PHI, THETA] = meshgrid(phiSample, thetaSample);

    disp('=== 位置对应的方向图强度 ===');

    % 显示用户位置的PatternResult值
    if ~isempty(thetaUser) && ~isempty(phiUser)
        % 找到最接近的网格点
        [~, theta_idx] = min(abs(thetaSample - thetaUser));
        [~, phi_idx] = min(abs(phiSample - phiUser));
        user_value = PatternResult(theta_idx, phi_idx);
        user_value_dB = 10*log10(user_value /  max(PatternResult(:)));

        disp(['用户位置 (Phi=', num2str(phiUser), '°, Theta=', num2str(thetaUser), '°):']);
        disp(['  线性值: ', num2str(user_value)]);
        disp(['  dB值: ', num2str(user_value_dB), ' dB']);
    else
        disp('用户位置: 无数据');
    end

    % 显示干扰源位置的PatternResult值
    disp(['干扰源数量: ', num2str(R)]);

    for r = 1:R
        if ~isnan(thetaJam(r)) && ~isnan(phiJam(r))
            % 找到最接近的网格点
            [~, theta_idx] = min(abs(thetaSample - thetaJam(r)));
            [~, phi_idx] = min(abs(phiSample - phiJam(r)));
            interfer_value = PatternResult(theta_idx, phi_idx);
            interfer_value_dB = 10*log10(interfer_value /  max(PatternResult(:)));

            disp(['干扰源', num2str(r), ' (Phi=', num2str(phiJam(r)), '°, Theta=', num2str(thetaJam(r)), '°):']);
            disp(['  线性值: ', num2str(interfer_value)]);
            disp(['  dB值: ', num2str(interfer_value_dB), ' dB']);
        else
            disp(['干扰源', num2str(r), ': 无数据']);
        end
    end
    
    % 绘制三维曲面
    figure;
    % 获取当前图形和坐标轴
    fig = gcf;
    ax = gca;
    
    % 设置当前图形内所有文本为 Times New Roman
    set(fig, 'DefaultAxesFontName', 'Times New Roman');
    set(ax, 'FontName', 'Times New Roman');
    % surfc(PHI, THETA, 10*log10(PatternResult / max(PatternResult(:))), 'EdgeColor', 'none', 'FaceColor', 'flat');
    % pcolor(PHI, THETA, 10*log10(PatternResult / max(PatternResult(:))));
    surf(PHI, THETA, 10*log10(PatternResult / max(PatternResult(:))), 'EdgeColor', 'none');
    view(2);               % 俯视 = 2D
    % hold on;
    % contour(PHI, THETA, 10*log10(PatternResult / max(PatternResult(:))), -20:10:-10, 'k', 'LineWidth', 0.8, 'LineStyle', '-.');  % 白色等高线
    shading interp;
    xlabel('\phi (deg)', 'FontSize',12);
    ylabel('\theta (deg)', 'FontSize',12);
    colormap(colormap1000)
    colorbar;
    grid on;
    clim([-50 0]);  % 设置颜色轴范围为-50到0

    % 设置坐标轴范围
    xlim([-180, 0]);
    xticks(-180:30:0)
    ylim([0, 90]);
    yticks(0:15:90)

    hold on;

    % 标注用户位置
    if ~isempty(thetaUser) && ~isempty(phiUser)
        plot(phiUser, thetaUser, 'p', ...
            'MarkerSize', 13, ...
            'MarkerFaceColor', 'r', ...
            'MarkerEdgeColor', 'none');
    end
    
    % 标注干扰源位置[29 76 168]/255
    % R = length(thetaInterfer);
    for r = 1:R
        if ~isnan(thetaJam(r)) && ~isnan(phiJam(r))
            plot(phiJam(r), thetaJam(r), '^', ...
                'MarkerSize', 9, ...
                'MarkerFaceColor', '#FF40FF', ...
                'MarkerEdgeColor', 'none');
        end
    end

    hold off;

end


function a = CreateSteer(tPos, theta, phi, N, lambda)
    a = zeros(N, 1);
    theta = deg2rad(theta);
    phi = deg2rad(phi);
    n_r = [cos(theta) * cos(phi); sin(theta)];
    for nr = 1:N
        % 计算信号传播距离差 rho_r
        rho_r = n_r' * tPos(:, nr);
        % 计算相位差并填入场响应向量
        a(nr) = exp(1j * 2 * pi * rho_r / lambda);
    end
end