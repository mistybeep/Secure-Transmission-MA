function TransPattern(dataset, tPos, w, K, Nt, lambda)
    N1 = sqrt(Nt);
    N2 = sqrt(Nt);
    thetaUser = (squeeze(dataset.BS_User.theta_tx(1)));
    phiUser = (squeeze(dataset.BS_User.phi_tx(1)));
    
    thetaEve = zeros(K, 1);
    phiEve = zeros(K, 1);
    for k = 1 : K
        fieldName = sprintf('BS_Eve%d', k);
        thetaEve(k) = (squeeze(dataset.(fieldName).theta_tx(1)));
        phiEve(k) = (squeeze(dataset.(fieldName).phi_tx(1)));
        a = CreateSteer(tPos, thetaEve(k), phiEve(k), Nt, lambda);
        abs(a.' * w)^2
    end

    thetaSample = -90 : 1 : 0;
    phiSample = 0 : 1 : 180;
    a = CreateSteer(tPos, thetaUser, phiUser, Nt, lambda);
    abs(a.' * w)^2
    PatternResult = zeros(length(thetaSample), length(phiSample));
    
    for i = 1 : length(thetaSample)
        for j = 1 : length(phiSample)
            theta = thetaSample(i);
            phi = phiSample(j);
            F = CreateSteer(tPos, theta, phi, Nt, lambda);
            PatternResult(i, j) = abs(F.' * w)^2;
        end
    end
    max(PatternResult(:))
    % 创建网格坐标
    [PHI, THETA] = meshgrid(phiSample, thetaSample);

    disp('=== 位置对应的方向图强度 ===');

    % for k = 1 : K
    %     if ~isnan(thetaUser) && ~isnan(phiUser)
    %         % 找到最接近的网格点
    %         [~, theta_idx] = min(abs(thetaSample - thetaUser));
    %         [~, phi_idx] = min(abs(phiSample - phiUser));
    %         interfer_value = PatternResult(theta_idx, phi_idx);
    %         interfer_value_dB = 10*log10(interfer_value /  max(PatternResult(:)));
    % 
    %         % disp(['源', num2str(k), ' (Phi=', num2str(phiUser(k)), '°, Theta=', num2str(thetaUser(k)), '°):']);
    %         % disp(['  线性值: ', num2str(interfer_value)]);
    %         % disp(['  dB值: ', num2str(interfer_value_dB), ' dB']);
    %     else
    %         disp(['干扰源', num2str(k), ': 无数据']);
    %     end
    % end
    % for k = 1:K
    %     if ~isnan(thetaEve(k)) && ~isnan(phiEve(r))
    %         % 找到最接近的网格点
    %         [~, theta_idx] = min(abs(thetaSample - thetaEve(k)));
    %         [~, phi_idx] = min(abs(phiSample - phiEve(k)));
    %         % interfer_value = PatternResult(theta_idx, phi_idx);
    %         % interfer_value_dB = 10*log10(interfer_value /  max(PatternResult(:)));
    % 
    %         % disp(['干扰源', num2str(r), ' (Phi=', num2str(phiInterfer(r)), '°, Theta=', num2str(thetaInterfer(r)), '°):']);
    %         % disp(['  线性值: ', num2str(interfer_value)]);
    %         % disp(['  dB值: ', num2str(interfer_value_dB), ' dB']);
    %     else
    %         disp(['干扰源', num2str(r), ': 无数据']);
    %     end
    % end
    
    % 绘制三维曲面
    figure;
    % 获取当前图形和坐标轴
    fig = gcf;
    ax = gca;
    
    % 设置当前图形内所有文本为 Times New Roman
    set(fig, 'DefaultAxesFontName', 'Times New Roman');
    set(ax, 'FontName', 'Times New Roman');
    % surfc(PHI, THETA, 10*log10(PatternResult / max(PatternResult(:))), 'EdgeColor', 'none', 'FaceColor', 'flat');
    pcolor(PHI, THETA, 10*log10(PatternResult / max(PatternResult(:))));
    shading interp;
    
    % 美化坐标轴（极坐标常用）
    xlabel('\phi (deg)', 'FontSize',12);
    ylabel('\theta (deg)', 'FontSize',12);
    grid on;
    clim([-50 0]);  % 设置颜色轴范围为-50到0
    % colormap(load('colormap256_bottom_to_top.txt')/255);
    colormap(colormap1000)
    % 使用示例
    colorbar;
    % colorbar;
    % 设置坐标轴范围
    xlim([0, 180]);
    xticks(0:30:180)
    ylim([-90, 0]);
    yticks(-90:15:0)

    hold on;

    % % 标注用户位置
    % if ~isempty(thetaUser) && ~isempty(phiUser)
    %     plot(phiUser, thetaUser, 'pentagram', 'MarkerSize', 15, 'MarkerFaceColor', 'red', 'MarkerEdgeColor', 'black', 'LineWidth', 2, 'DisplayName', '用户');
    % end
    
    % 标注干扰源位置
    % R = length(thetaInterfer);
    % for k = 1:K
    if ~isnan(thetaUser) && ~isnan(phiUser)
        plot(phiUser, thetaUser, 'p', ...
            'MarkerSize', 12, ...
            'MarkerFaceColor', 'red', ...
            'MarkerEdgeColor', 'none');
    end
    for k = 1:K
        if ~isnan(thetaEve(k)) && ~isnan(phiEve(k))
            plot(phiEve(k), thetaEve(k), '^', ...
                'MarkerSize', 9, ...
                'MarkerFaceColor', '#FF40FF', ...
                'MarkerEdgeColor', 'none');
        end
    end
    % end
    
    % legend('show', 'Location', 'best');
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