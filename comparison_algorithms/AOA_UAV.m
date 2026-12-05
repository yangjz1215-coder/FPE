function [best_fit, bestUAV, cg_curve, best_energy, pareto_archive, front_history] = AOA_UAV(N_User, User, N_RRH, RRH, RRH_type, N_UAV, UAV_type, Ub, Lb, params, priorities)
% AOA_UAV - Arithmetic Optimization Algorithm (Abualigah et al., CMAME, 2021)
%
% 场景适配 (与 GOA/cSA/NSGA2/MOEAD 完全同口径):
%   - 兵力: pop_size = K*3 = 120, 迭代 300 代 -> 36,120 次真实目标评估
%   - 适应度: 同一个 scalarizeFitness (G1 权重), 同一可行域修复
%   - 档案: 同一个 updateParetoArchive3D, 同一前沿快照
%   - 评测: 同一个 calcMEC_Objectives (模型 v4: 往返飞行 + 整时隙悬停 + 电池约束)
%
% AOA 适配说明 (三处必要修正, 否则算法在本场景退化):
%   1. 初始化: 原文为标准均匀随机初始化 U[Lb,Ub] (非中心聚簇);
%      本场景决策域为 1000x1000 m, 必须保留空间多样性, 否则 AOA 的
%      乘除算子只会把全部 UAV 映射到同一点, 永远无法展开部署.
%   2. 探索算子归一化: 原文的 ((UB-LB)*mu + LB) 是 [0,1] 归一化域下的尺度,
%      直接用于 1000 单位域会使 X/(MOP)*500 ~ 1e5 恒被裁剪到边界,
%      探索退化为"全体 UAV 打到同一角点". 本实现先归一化到 [0,1] 再映射回.
%   3. 最优个体同步: 吸引中心 best_idx 随适应度改进实时更新 (原文实现遗漏),
%      否则所有算子永远围绕初始化最优解收缩, 改进无法传播.
%
% 原始机制 (忠实实现):
%   - MOA(t): 0.5 -> 2.3 线性上升 (探索 -> 开发)
%   - MOP(t): 1 - (t/T)^(1/alpha), alpha = 5, 随迭代下降
%   - r1 > MOA: 探索 (除法/乘法算子)
%   - r1 <= MOA: 开发 (减法算子, 向最优收缩)

    max_iter = 300;
    if isfield(params, 'FES_max')
        max_iter = params.FES_max;
    end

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
    if ~isfield(params, 'RRH_radius'); params.RRH_radius = 150; end
    snapshot_interval = 10;
    if isfield(params, 'snapshot_interval'); snapshot_interval = params.snapshot_interval; end

    n_vars = N_UAV * 2;
    dim = n_vars;

    % AOA 敏感参数 (论文默认)
    mu_a = 0.5;
    alpha_p = 5;
    span_n = (1 - 0) * mu_a + 0;      % 归一化域 [0,1] 下的探索尺度 = 0.5
    dom = Ub(1) - Lb(1);              % 决策域边长 (m)

    % ===== 1. 标准均匀随机初始化 (原文口径) =====
    population = Lb(1) + dom * rand(pop_size, dim);
    % 保证每个个体内 UAV 位置在 x/y 两个维度上都落在 [Lb, Ub]
    population(:, 2:2:end) = Lb(2) + (Ub(2) - Lb(2)) * rand(pop_size, N_UAV);

    pareto_archive = struct('UAV_pos', {}, 'Utility', {}, 'Latency', {}, 'Energy', {});
    front_history = struct('gen', {}, 'front', {});
    fitness_pop = zeros(pop_size, 1);

    for i = 1:pop_size
        uav_pos = reshape(population(i, :), N_UAV, 2);
        if ~checkConstraints(uav_pos, params.D_UU, params.D_RU, RRH)
            uav_pos = enforceConstraints(uav_pos, params.D_UU, params.D_RU, RRH);
            population(i, :) = reshape(uav_pos, 1, N_UAV * 2);
        end
        [cand_util, cand_lat, cand_nrg, ~] = calcMEC_Objectives(uav_pos, User, priorities, params);
        fitness_pop(i) = scalarizeFitness(cand_util, cand_lat, cand_nrg, uav_pos, priorities, params);
        pareto_archive = updateParetoArchive3D(pareto_archive, uav_pos, cand_util, cand_lat, cand_nrg);
    end

    [best_fit, best_idx] = max(fitness_pop);
    bestUAV = reshape(population(best_idx, :), N_UAV, 2);

    cg_curve = [];
    MX = zeros(pop_size, dim);

    for iter = 1:max_iter
        % ===== AOA 时变参数 =====
        MOA_t = min(2.3, 0.5 + iter * (2.3 - 0.5) / max_iter);        % 0.5 -> 2.3
        MOP_t = 1 - (iter^(1 / alpha_p)) / (max_iter^(1 / alpha_p));  % 1 -> 0
        best_x = population(best_idx, :);

        for i = 1:pop_size
            r1 = rand;

            if r1 > MOA_t
                % ===== 2. 探索阶段: 归一化域上的除法/乘法算子 =====
                r2 = rand;
                best_n = (best_x - Lb(1)) / dom;       % [0,1]
                if r2 < 0.5
                    x_n = best_n ./ (MOP_t + 1e-9) .* span_n;
                else
                    x_n = best_n .* MOP_t .* span_n;
                end
                MX(i, :) = Lb(1) + x_n * dom;
            else
                % ===== 开发阶段: 减法算子 (向当前最优收缩) =====
                r3 = rand;
                rr = randi(pop_size);
                if r3 < 0.5
                    MX(i, :) = best_x - MOP_t .* abs(population(rr, :) - best_x) .* MOP_t;
                else
                    MX(i, :) = best_x - MOP_t .* abs(population(rr, :) - population(i, :)) .* MOP_t;
                end
            end
        end

        for i = 1:pop_size
            MX(i, :) = max(Lb(1), min(Ub(1), MX(i, :)));

            uav_pos = reshape(MX(i, :), N_UAV, 2);
            if ~checkConstraints(uav_pos, params.D_UU, params.D_RU, RRH)
                uav_pos = enforceConstraints(uav_pos, params.D_UU, params.D_RU, RRH);
                MX(i, :) = reshape(uav_pos, 1, N_UAV * 2);
            end

            [cand_util, cand_lat, cand_nrg, ~] = calcMEC_Objectives(uav_pos, User, priorities, params);
            fitness = scalarizeFitness(cand_util, cand_lat, cand_nrg, uav_pos, priorities, params);

            if fitness > fitness_pop(i)
                fitness_pop(i) = fitness;
                population(i, :) = MX(i, :);
            end

            % ===== 3. 最优个体同步更新 (吸引中心随改进迁移) =====
            if fitness > best_fit
                best_fit = fitness;
                best_idx = i;
                bestUAV = uav_pos;
            end

            pareto_archive = updateParetoArchive3D(pareto_archive, uav_pos, cand_util, cand_lat, cand_nrg);
        end

        cg_curve = [cg_curve, max([pareto_archive.Utility])]; %#ok<AGROW>

        % ===== 前沿快照 =====
        if mod(iter, snapshot_interval) == 0 || iter == max_iter
            front_history(end+1) = struct('gen', iter, 'front', archiveToFront(pareto_archive)); %#ok<AGROW>
        end

        if mod(iter, 50) == 0
            fprintf('AOA iter %d/%d, Best fitness: %.4f\n', iter, max_iter, best_fit);
        end
    end

    arch_utils = [pareto_archive.Utility];
    [~, max_u_idx] = max(arch_utils);
    bestUAV = pareto_archive(max_u_idx).UAV_pos;
    best_fit = pareto_archive(max_u_idx).Utility;
    best_energy = pareto_archive(max_u_idx).Energy;
end

function fr = archiveToFront(pareto_archive)
    n = length(pareto_archive);
    fr = zeros(n, 3);
    for k = 1:n
        fr(k, :) = [pareto_archive(k).Utility, pareto_archive(k).Latency, pareto_archive(k).Energy];
    end
end

function feasible = checkConstraints(uav_pos, D_UU, D_RU, RRH)
    N_UAV = size(uav_pos, 1);
    feasible = true;
    for i = 1:N_UAV
        for j = i+1:N_UAV
            dist = sqrt(sum((uav_pos(i, :) - uav_pos(j, :)).^2, 2));
            if dist < D_UU
                feasible = false;
                return;
            end
        end
    end
    for i = 1:N_UAV
        for j = 1:size(RRH, 1)
            dist = sqrt(sum((uav_pos(i, :) - RRH(j, :)).^2, 2));
            if dist < D_RU
                feasible = false;
                return;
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
        if ~changed
            break;
        end
    end
end
