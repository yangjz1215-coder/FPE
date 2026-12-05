function [best_fit, bestUAV, cg_curve, best_energy, pareto_archive, front_history] = MOEA_D_UAV(N_User, User, N_RRH, RRH, RRH_type, N_UAV, UAV_type, Ub, Lb, params, priorities)
% MOEA_D_UAV - MOEA/D 适配 UAV-MEC 灾后救援场景
% 分解方法: Tchebycheff (适合 3 目标非凸前沿)
% 生成算子: DE rand/1/bin + 多项式变异
% 目标: [U↑, L↓, E↓] -> 内部转为 [min: -U, L, E]
% 输出接口与 GA_UAV/GOA_UAV 等对比算法一致

    max_iter = 300;
    if isfield(params, 'FES_max')
        max_iter = params.FES_max;
    end

    % --- 场景对齐: 兵力等同主算法 (K * 3) ---
    if isfield(params, 'K')
        pop_size = params.K * 3;
    else
        pop_size = 120;
    end

    if ~isfield(params, 'enable_bilevel'); params.enable_bilevel = true; end
    if ~isfield(params, 'B_total'); params.B_total = 20e6; end
    if ~isfield(params, 'F_total'); params.F_total = 10e9; end
    if ~isfield(params, 'max_latency'); params.max_latency = 1.0; end
    if ~isfield(params, 'kappa'); params.kappa = 1e-27; end
    if ~isfield(params, 'P_tx'); params.P_tx = 1; end
    if ~isfield(params, 'noise'); params.noise = 1e-13; end
    if ~isfield(params, 'RRH_radius'); params.RRH_radius = 120; end
    params.RRH = RRH;

    n_vars = N_UAV * 2;
    T_neighbors = max(10, round(pop_size * 0.15));   % 邻居规模
    CR = 0.9;     % DE 交叉率
    F_DE = 0.5;   % DE 缩放因子
    eta_m = 20;   % 多项式变异分布指数
    pm_rate = 1 / n_vars;

    %% ===== 1. 生成均匀权重向量 (Simplex-Lattice Design) =====
    [lambda, ~] = generateWeightVectors(pop_size, 3);

    %% ===== 2. 计算邻居 B(i) =====
    B = zeros(pop_size, T_neighbors);
    for i = 1:pop_size
        dist = sqrt(sum((lambda - repmat(lambda(i, :), pop_size, 1)).^2, 2));
        [~, sort_idx] = sort(dist);
        B(i, :) = sort_idx(1:T_neighbors);
    end

    %% ===== 3. 初始化种群 =====
    population = zeros(pop_size, n_vars);
    % ===== 统一种群初始化 (与 AOA 完全相同: 决策域内均匀随机) =====
    population = Lb(1) + (Ub(1) - Lb(1)) * rand(pop_size, n_vars);
    population(:, 2:2:end) = Lb(2) + (Ub(2) - Lb(2)) * rand(pop_size, N_UAV);

    % 约束修复
    for i = 1:pop_size
        uav_pos = reshape(population(i, :), N_UAV, 2);
        if ~checkConstraints(uav_pos, params.D_UU, params.D_RU, RRH)
            uav_pos = enforceConstraints(uav_pos, params.D_UU, params.D_RU, RRH);
            population(i, :) = reshape(uav_pos, 1, n_vars);
        end
    end

    %% ===== 4. 评估初始种群, 初始化理想点 z* =====
    obj_vals = zeros(pop_size, 3);   % [min:-U, L, E]
    pareto_archive = struct('UAV_pos', {}, 'Utility', {}, 'Latency', {}, 'Energy', {});
    front_history = struct('gen', {}, 'front', {});
    snapshot_interval = 10;
    if isfield(params, 'snapshot_interval'); snapshot_interval = params.snapshot_interval; end

    for i = 1:pop_size
        uav_pos = reshape(population(i, :), N_UAV, 2);
        [cand_util, cand_lat, cand_nrg, ~] = calcMEC_Objectives(uav_pos, User, priorities, params);
        obj_vals(i, :) = [-cand_util, cand_lat, cand_nrg];
        pareto_archive = updateParetoArchive3D(pareto_archive, uav_pos, cand_util, cand_lat, cand_nrg);
    end

    z_star = min(obj_vals, [], 1);   % 理想点 (最小化空间)

    %% ===== 5. 记录最佳解 =====
    [best_fit_neg, best_idx] = min(obj_vals(:, 1));   % -U 最小 = U 最大
    bestUAV = reshape(population(best_idx, :), N_UAV, 2);
    best_fit = -best_fit_neg;
    best_energy = obj_vals(best_idx, 3);

    cg_curve = zeros(1, max_iter);
    cg_curve(1) = -obj_vals(best_idx, 1);

    %% ===== 6. 主循环 =====
    for iter = 1:max_iter
        for i = 1:pop_size
            % --- 6.1 邻居中随机选两个个体做 DE ---
            neigh = B(i, :);
            if length(neigh) < 3
                continue;
            end
            sel = neigh(randperm(length(neigh), 3));
            r1 = sel(1); r2 = sel(2); r3 = sel(3);
            if r1 == i; r1 = sel(2); end

            x_r1 = population(r1, :);
            x_r2 = population(r2, :);
            x_r3 = population(r3, :);
            x_i = population(i, :);

            % DE rand/1
            v = x_r1 + F_DE * (x_r2 - x_r3);
            v = max(repmat(Lb, 1, N_UAV), min(repmat(Ub, 1, N_UAV), v));

            % DE 交叉 bin
            mask = rand(1, n_vars) < CR;
            mask(randi(n_vars)) = true;
            u = x_i;
            u(mask) = v(mask);

            % --- 6.2 多项式变异 ---
            for d = 1:n_vars
                if rand() < pm_rate
                    y = u(d);
                    dim_idx = mod(d - 1, 2) + 1;   % x/y 交替
                    yl = Lb(dim_idx); yu = Ub(dim_idx);
                    if yu - yl < 1e-6; continue; end
                    delta1 = (y - yl) / (yu - yl);
                    delta2 = (yu - y) / (yu - yl);
                    rnd = rand();
                    mut_pow = 1 / (eta_m + 1);
                    if rnd <= 0.5
                        xy = 1 - delta1;
                        val = 2 * rnd + (1 - 2 * rnd) * xy^(eta_m + 1);
                        deltaq = val^mut_pow - 1;
                    else
                        xy = 1 - delta2;
                        val = 2 * (1 - rnd) + 2 * (rnd - 0.5) * xy^(eta_m + 1);
                        deltaq = 1 - val^mut_pow;
                    end
                    y = y + deltaq * (yu - yl);
                    y = max(yl, min(yu, y));
                    u(d) = y;
                end
            end

            % --- 6.3 约束修复 ---
            uav_pos_new = reshape(u, N_UAV, 2);
            if ~checkConstraints(uav_pos_new, params.D_UU, params.D_RU, RRH)
                uav_pos_new = enforceConstraints(uav_pos_new, params.D_UU, params.D_RU, RRH);
                u = reshape(uav_pos_new, 1, n_vars);
            end

            % --- 6.4 评估新解 ---
            [cand_util, cand_lat, cand_nrg, ~] = calcMEC_Objectives(uav_pos_new, User, priorities, params);
            f_new = [-cand_util, cand_lat, cand_nrg];

            % --- 6.5 更新理想点 ---
            z_star = min(z_star, f_new);

            % --- 6.6 Tchebycheff 标量值, 在邻居中替换 ---
            for j_idx = 1:T_neighbors
                j = B(i, j_idx);
                g_old = max(lambda(j, :) .* abs(obj_vals(j, :) - z_star));
                g_new = max(lambda(i, :) .* abs(f_new - z_star));
                if g_new <= g_old
                    population(j, :) = u;
                    obj_vals(j, :) = f_new;
                end
            end

            % --- 6.7 更新帕累托档案 ---
            pareto_archive = updateParetoArchive3D(pareto_archive, uav_pos_new, cand_util, cand_lat, cand_nrg);
        end

        % --- 6.8 记录当前最佳 Utility (档案最大 Utility) ---
        if ~isempty(pareto_archive)
            arch_utils = [pareto_archive.Utility];
            [curr_best_u, curr_best_idx] = max(arch_utils);
            cg_curve(iter) = curr_best_u;
            if curr_best_u > best_fit
                best_fit = curr_best_u;
                bestUAV = pareto_archive(curr_best_idx).UAV_pos;
                best_energy = pareto_archive(curr_best_idx).Energy;
            end
        else
            cg_curve(iter) = cg_curve(iter - 1);
        end

        % ===== 前沿快照 (HV 收敛曲线数据源) =====
        if mod(iter, snapshot_interval) == 0 || iter == max_iter
            front_history(end+1) = struct('gen', iter, 'front', archiveToFront(pareto_archive)); %#ok<AGROW>
        end

        if mod(iter, 50) == 0
            fprintf('MOEA/D iter %d/%d, Archive: %d, BestU: %.2f\n', ...
                iter, max_iter, length(pareto_archive), cg_curve(iter));
        end
    end

    %% ===== 7. 最终结果取档案最大 Utility 解 =====
    if ~isempty(pareto_archive) && length(pareto_archive) >= 1
        arch_utils = [pareto_archive.Utility];
        [~, max_u_idx] = max(arch_utils);
        bestUAV = pareto_archive(max_u_idx).UAV_pos;
        best_fit = pareto_archive(max_u_idx).Utility;
        best_energy = pareto_archive(max_u_idx).Energy;
    end
end


%% ============== 辅助函数 ==============
function [lambda, H] = generateWeightVectors(N, m)
% Simplex-Lattice Design 生成均匀权重向量 (sum(λ)=1, λ_i>=0)
%   对 3 目标: combos 数量 = (H+1)(H+2)/2
%   反解 H 使 combos 数量最接近 N
    if m == 3
        % 反解 H: (H+1)(H+2)/2 >= N  =>  H^2 + 3H + 2 - 2N >= 0
        % 取较大根: H = ceil((-3 + sqrt(1 + 8N)) / 2)
        H = max(1, ceil((-3 + sqrt(1 + 8*N)) / 2));
        combos = [];
        for i = 0:H
            for j = 0:(H-i)
                k = H - i - j;
                combos = [combos; i, j, k]; %#ok<AGROW>
            end
        end
        lambda = combos / H;
        % 数量与 N 不符: 随机采样补齐或截断
        if size(lambda, 1) < N
            while size(lambda, 1) < N
                idx = randi(size(lambda, 1));
                lambda = [lambda; lambda(idx, :)]; %#ok<AGROW>
            end
        elseif size(lambda, 1) > N
            sel = randperm(size(lambda, 1), N);
            lambda = lambda(sel, :);
        end
    else
        H = 0;
        lambda = rand(N, m);
        lambda = lambda ./ sum(lambda, 2);
    end
end


function feasible = checkConstraints(uav_pos, D_UU, D_RU, RRH)
    N_UAV = size(uav_pos, 1);
    feasible = true;
    for i = 1:N_UAV
        for j = i+1:N_UAV
            dist = sqrt(sum((uav_pos(i, :) - uav_pos(j, :)).^2, 2));
            if dist < D_UU
                feasible = false; return;
            end
        end
    end
    for i = 1:N_UAV
        for j = 1:size(RRH, 1)
            dist = sqrt(sum((uav_pos(i, :) - RRH(j, :)).^2, 2));
            if dist < D_RU
                feasible = false; return;
            end
        end
    end
end


function uav_pos = enforceConstraints(uav_pos, D_UU, D_RU, RRH)
    N_UAV = size(uav_pos, 1);
    max_iter = 100;
    for iter = 1:max_iter
        changed = false;
        for i = 1:N_UAV
            for j = i+1:N_UAV
                dist = sqrt(sum((uav_pos(i, :) - uav_pos(j, :)).^2, 2));
                if dist < D_UU && dist > 0
                    direction = (uav_pos(i, :) - uav_pos(j, :)) / dist;
                    uav_pos(i, :) = uav_pos(i, :) + direction * (D_UU - dist) * 0.5;
                    uav_pos(j, :) = uav_pos(j, :) - direction * (D_UU - dist) * 0.5;
                    changed = true;
                end
            end
        end
        for i = 1:N_UAV
            for j = 1:size(RRH, 1)
                dist = sqrt(sum((uav_pos(i, :) - RRH(j, :)).^2, 2));
                if dist < D_RU && dist > 0
                    direction = (uav_pos(i, :) - RRH(j, :)) / dist;
                    uav_pos(i, :) = uav_pos(i, :) + direction * (D_RU - dist);
                    changed = true;
                end
            end
        end
        uav_pos = max(0, min(1000, uav_pos));
        if ~changed; break; end
    end
end

function fr = archiveToFront(pareto_archive)
    n = length(pareto_archive);
    fr = zeros(n, 3);
    for k = 1:n
        fr(k, :) = [pareto_archive(k).Utility, pareto_archive(k).Latency, pareto_archive(k).Energy];
    end
end
