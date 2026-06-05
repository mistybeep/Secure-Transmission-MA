% =========================================================================
% 3D Communication Topology & Multipath Channel Setup
% =========================================================================
clear; clc; close all;

% 设置随机种子，保证每次生成的多径偏移结果一致（方便论文复现）
rng(42); 

% 1. 定义网络节点的具体位置 [x, y, z] (单位: m)
% -------------------------------------------------------------------------
RIS = [-10, 100, 20];

% BS = [0, 0, 30];
% J1 = [4, -13.5, 48.5];
% J2 = [-10, 10, 66];
% % J1 = [40, -60, 55];
% % J2 = [-40, 20, 45];
% 
% % 用户(User): 距离BS 110m, theta=-45, phi=60
% User = [100 * cosd(30) * sind(50), 100 * sind(30) * sind(50), 30 - 100 * cosd(50)]; 
% 
% % 窃听者(Eves): 拉开与用户的距离，处于基站和用户之间，分布类似Jammers
% Eve1 = [80, 20, -20];  % 距离 BS 75m, 距离 User 约 38m
% Eve2 = [50, 50, -30];  % 距离 BS 85m, 距离 User 约 29m
BS = [0, 0, 60];
% J1 = [-5, 0, 55];
% J2 = [10, -20, 45];
J1 = [10, -30, 55];
J2 = [-30, 0, 45];

% 用户(User): 距离BS 110m, theta=-45, phi=60
User = [110 * cosd(80) * sind(60), 110 * sind(80) * sind(60), 60 - 110 * cosd(60)]; 

% 窃听者(Eves): 拉开与用户的距离，处于基站和用户之间，分布类似Jammers
Eve1 = [25, 65, 10];  % 距离 BS 75m, 距离 User 约 38m
Eve2 = [5, 60, -10];  % 距离 BS 85m, 距离 User 约 29m
% -------------------------------------------------------------------------

% 2. 定义多径生成函数
num_paths = 8;

% 3. 生成各条链路的数据并存入 dataset
dataset = struct();

% BS - User 链路
[dataset.BS_User.d, dataset.BS_User.theta_tx, dataset.BS_User.phi_tx, ...
 dataset.BS_User.theta_rx, dataset.BS_User.phi_rx] = generate_multipath(BS, User, num_paths);

% Jammers - User 链路
[dataset.J1_User.d, dataset.J1_User.theta_tx, dataset.J1_User.phi_tx, ...
 dataset.J1_User.theta_rx, dataset.J1_User.phi_rx] = generate_multipath(J1, User, num_paths);
dataset.J1_User.theta_rx(1)
dataset.J1_User.phi_rx(1)
[dataset.J2_User.d, dataset.J2_User.theta_tx, dataset.J2_User.phi_tx, ...
 dataset.J2_User.theta_rx, dataset.J2_User.phi_rx] = generate_multipath(J2, User, num_paths);
dataset.J2_User.theta_rx(1)
dataset.J2_User.phi_rx(1)
% BS - Eves 链路
[dataset.BS_Eve1.d, dataset.BS_Eve1.theta_tx, dataset.BS_Eve1.phi_tx, ...
 dataset.BS_Eve1.theta_rx, dataset.BS_Eve1.phi_rx] = generate_multipath(BS, Eve1, num_paths);

[dataset.BS_Eve2.d, dataset.BS_Eve2.theta_tx, dataset.BS_Eve2.phi_tx, ...
 dataset.BS_Eve2.theta_rx, dataset.BS_Eve2.phi_rx] = generate_multipath(BS, Eve2, num_paths);

% 4. 保存到 dataset.mat
save('dataset.mat', 'dataset');
fprintf('数据已成功保存至 dataset.mat 中。\n');
fprintf('新增：现在每条链路都包含了 Tx 端 (AoD) 和 Rx 端 (AoA) 的仰角与方位角。\n');

% =========================================================================
% 3D 可视化拓扑图
% =========================================================================
figure('Name', 'System Topology Map', 'Color', 'w', 'Position', [100, 100, 800, 600]);
hold on; grid on;

% 绘制各个节点
scatter3(BS(1), BS(2), BS(3), 150, '^', 'MarkerFaceColor', 'b', 'DisplayName', 'BS');
scatter3(User(1), User(2), User(3), 120, 'o', 'MarkerFaceColor', 'g', 'DisplayName', 'User');
scatter3(J1(1), J1(2), J1(3), 100, 's', 'MarkerFaceColor', 'r', 'DisplayName', 'Jammer 1');
scatter3(J2(1), J2(2), J2(3), 100, 's', 'MarkerFaceColor', 'r', 'DisplayName', 'Jammer 2');
scatter3(Eve1(1), Eve1(2), Eve1(3), 100, 'd', 'MarkerFaceColor', 'm', 'DisplayName', 'Eve 1');
scatter3(Eve2(1), Eve2(2), Eve2(3), 100, 'd', 'MarkerFaceColor', 'm', 'DisplayName', 'Eve 2');

% 绘制主要通信和干扰链路
plot3([BS(1), User(1)], [BS(2), User(2)], [BS(3), User(3)], 'b-', 'LineWidth', 1.5, 'DisplayName', 'BS-User Link');
plot3([BS(1), Eve1(1)], [BS(2), Eve1(2)], [BS(3), Eve1(3)], 'm--', 'LineWidth', 1.2, 'DisplayName', 'BS-Eve1 Link');
plot3([BS(1), Eve2(1)], [BS(2), Eve2(2)], [BS(3), Eve2(3)], 'm--', 'LineWidth', 1.2, 'DisplayName', 'BS-Eve2 Link');
plot3([J1(1), User(1)], [J1(2), User(2)], [J1(3), User(3)], 'r-.', 'LineWidth', 1.2, 'DisplayName', 'J1-User Interference');
plot3([J2(1), User(1)], [J2(2), User(2)], [J2(3), User(3)], 'r-.', 'LineWidth', 1.2, 'DisplayName', 'J2-User Interference');

% 图形设置
xlabel('X (m)'); ylabel('Y (m)'); zlabel('Z (m)');
title('3D Secure Communication System Topology');
legend('Location', 'bestoutside');
view(3); % 设置为 3D 视角

% 函数: 计算主路径距离，并生成 Tx (出发) 和 Rx (到达) 的多径角度
function [d_main, theta_tx_mp, phi_tx_mp, theta_rx_mp, phi_rx_mp] = generate_multipath(tx, rx, L)
    
    % 1. 计算主路径 (LoS) 距离
    v_tx2rx = rx - tx;           % Tx 指向 Rx 的向量
    d_main = norm(v_tx2rx);
    
    % 2. 计算 Tx 端主路径角度 (AoD)
    theta_tx_main = asind(v_tx2rx(3) / d_main);
    phi_tx_main = atan2d(v_tx2rx(2), v_tx2rx(1));
    
    % 3. 计算 Rx 端主路径角度 (AoA)
    v_rx2tx = tx - rx;           % Rx 指向 Tx 的向量 (反方向)
    theta_rx_main = asind(v_rx2tx(3) / d_main);
    phi_rx_main = atan2d(v_rx2tx(2), v_rx2tx(1));
    
    % 4. 初始化多径角度数组 (1 x L)
    theta_tx_mp = zeros(1, L); phi_tx_mp = zeros(1, L);
    theta_rx_mp = zeros(1, L); phi_rx_mp = zeros(1, L);
    
    % 第一径为主路径 (LoS)
    theta_tx_mp(1) = theta_tx_main; phi_tx_mp(1) = phi_tx_main;
    theta_rx_mp(1) = theta_rx_main; phi_rx_mp(1) = phi_rx_main;
    
    % 后续路径为微小偏移的 NLoS 径
    for i = 2:L
        % Tx 角度随机偏移 [-2, +2] 度
        theta_tx_mp(i) = theta_tx_main + (-4 + 8 * rand()); 
        phi_tx_mp(i) = phi_tx_main + (-4 + 8 * rand());
        
        % Rx 角度随机偏移 [-2, +2] 度
        theta_rx_mp(i) = theta_rx_main + (-4 + 8 * rand()); 
        phi_rx_mp(i) = phi_rx_main + (-4 + 8 * rand());
    end
end

