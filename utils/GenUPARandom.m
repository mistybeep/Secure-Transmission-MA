function t = GenUPARandom(N, lambda, rhoSize)
% 高效、防死锁的随机稀疏 UPA 阵列生成器
% 机制：批量随机投点 + 向量化极速距离判定 + 拥塞自动回退

    % === 参数设置 ===
    d_min = lambda / 2;
    L = lambda / 2 * rhoSize;
    
    % 1. 严谨的物理极限前置检查
    % 计算如果严格按照半波长排布，理论最大能放多少根天线
    axis_ticks = -L : d_min : L;
    max_grid_capacity = length(axis_ticks)^2;
    
    if N > max_grid_capacity
        error('物理空间绝对不足：在 rhoSize=%g 的区域内，按照最小间距约束，最多只能放下 %d 根天线，无法满足 N=%d 的要求。', rhoSize, max_grid_capacity, N);
    end

    % === 阶段一：极速连续随机投点 (Optimized Dart Throwing) ===
    % 使用距离平方，彻底避开开根号运算，1.0001 为防浮点误差容差
    d_min_sq = d_min^2 * 1.0001; 
    points = zeros(2, N);
    count = 0;
    
    batch_size = max(N * 5, 1000); % 一次性撒一大批点
    consecutive_fails = 0;
    max_fails = 10000; % 连续失败上限
    
    while count < N && consecutive_fails < max_fails
        % 批量生成候选点
        cands = (rand(2, batch_size) * 2 - 1) * L;
        
        for i = 1:batch_size
            cand = cands(:, i);
            
            % 第一个点直接无条件收下
            if count == 0
                count = 1;
                points(:, count) = cand;
                consecutive_fails = 0;
                continue;
            end
            
            % 核心加速：隐式扩展向量化计算距离平方 (比 vecnorm 快几十倍)
            dist_sq = sum((points(:, 1:count) - cand).^2, 1);
            
            % 检查是否满足所有距离约束
            if all(dist_sq >= d_min_sq)
                count = count + 1;
                points(:, count) = cand;
                consecutive_fails = 0;
                
                % 如果找齐了，直接返回成功结果
                if count == N
                    t = points;
                    return; 
                end
            else
                consecutive_fails = consecutive_fails + 1;
                % 如果连续失败次数爆表，直接打断，交由阶段二处理
                if consecutive_fails >= max_fails
                    break; 
                end
            end
        end
    end
    
    [X, Y] = meshgrid(axis_ticks, axis_ticks);
    all_grid_points = [X(:)'; Y(:)'];
    
    % 随机打乱并抽取 N 个阵子
    idx = randperm(size(all_grid_points, 2), N);
    t = all_grid_points(:, idx);
end