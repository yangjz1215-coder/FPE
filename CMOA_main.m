function [best_fit, bestUAV, cg_curve, energy_consumption, E_remaining_history, final_E_remaining, ...
          curr_curve, actual_iter, best_sol, pareto_archive, front_history, eval_stats] = ...
        CMOA_main(N_User, User, N_RRH, RRH, RRH_type, N_UAV, UAV_type, Ub, Lb, params, priorities)
% CMOA_main - CMOA v2 (全面重构版)
%
% 设计原则: 机制之间形成闭环, 不是拼接
%   PICS (播种) -> ALS (塑形) -> ARB (分配) -> ADAU (跟随) -> DBET (控制成本)
%
% 机制清单 (每个都有开关, 供消融与小场景增量验证):
%   1. PICS  Priority-weighted Initialization from Cluster Seeds
%            初始种群按 p̃ 加权 k-means 用户簇质心播种 (场景绑定: 覆盖驱动部署)
%   2. ALS  Anisotropic Local Sampling
%            每区域从档案精英邻居估计收缩协方差 (决策空间),
%            采样形状贴合局部 Pareto 前沿流形 (替代 v1 的标量 sigma)
%   3. ARB  Adaptive Region Portfolio (budget allocation)
%            UCB 按档案产出率动态分配各区域采样预算; 产出饱和区域分裂,
%            持续饥饿区域合并 -> 吸引子数量由前沿结构自动决定 (回应 R1-C1)
%   4. DBET Dominance-Based Evaluation Tiers
%            两级保真评估: 一级 = 优先级分层抽样子集快速估计;
%            二级 = 仅对估计前沿头部候选做全量精确评估.
%            精确评估量减半 (回应 R1-C4 评估成本质疑), 所有报告数值均精确
%   5. ADAU Archive-Driven Attractor Update (保留, 目标改为协方差)
%   6. GOA U/V/Turn+Levy 降频保留 (全局逃逸通道)
%   7. SHR Shoulder-anchored Refinement (v4 新增)
%           在"效用 >= 97% U_max 且能耗最小"的档案点处增设肩部区域,
%           直接服务论文报告点 (MaxU/膝点) 与 HV 增益最集中的前沿肩部;
%           预算从固定候选池内部分摊 (总评估量不变, 消融变体 CMOA_noSH)
%   已删除: KRR 与固定膝点吸引子 (v1 消融数据证明贡献为零, 回应 R3#3);
%           膝点改为区域组合中的一个普通方向, 由 ARB 决定其存续
%
% 输出: 新增 front_history (每 snapshot_interval 代前沿快照, HV 收敛曲线数据源)
%       eval_stats (筛选/精确评估计数, 论文成本分析数据源)

    %% ===== 参数配置 =====
    max_iter = 300;
    if isfield(params, 'FES_max'); max_iter = params.FES_max; end

    pop_size = 120;                          % NSGA-II 精英种群 (K x 3, K=40)
    if isfield(params, 'K'); pop_size = params.K * 3; end
    B_cand = pop_size;                       % 每代候选采样预算 (= 基线子代数, 预算公平)

    sigma_init = 150;
    sigma_min  = 15;
    if isfield(params, 'sigma_init'); sigma_init = params.sigma_init; end
    if isfield(params, 'sigma_min');  sigma_min  = params.sigma_min;  end
    learning_rate = 0.3;
    if isfield(params, 'learning_rate'); learning_rate = params.learning_rate; end
    top_M = 12;
    if isfield(params, 'top_M'); top_M = params.top_M; end

    % 机制开关 (消融注入)
    Sw = struct('als', true, 'arb', false, 'dbet', false, 'pics', true, ...
                'goa', true, 'adau', true, 'levy', true, 'mapm', true, 'sh', true);
    if isfield(params, 'enable_als');  Sw.als  = params.enable_als;  end
    if isfield(params, 'enable_arb');  Sw.arb  = params.enable_arb;  end
    if isfield(params, 'enable_dbet'); Sw.dbet = params.enable_dbet; end
    if isfield(params, 'enable_pics'); Sw.pics = params.enable_pics; end
    if isfield(params, 'enable_goa');  Sw.goa  = params.enable_goa;  end
    if isfield(params, 'enable_adau'); Sw.adau = params.enable_adau; end
    if isfield(params, 'enable_levy'); Sw.levy = params.enable_levy; end
    if isfield(params, 'enable_mapm'); Sw.mapm = params.enable_mapm; end
    if isfield(params, 'enable_sh');   Sw.sh   = params.enable_sh;   end

    screen_frac = 0.3;   if isfield(params, 'screen_frac'); screen_frac = params.screen_frac; end
    exact_frac  = 0.5;   if isfield(params, 'exact_frac');  exact_frac  = params.exact_frac;  end
    region_max  = 8;     if isfield(params, 'region_max');  region_max  = params.region_max;  end
    als_lambda  = 0.3;   if isfield(params, 'als_lambda');  als_lambda  = params.als_lambda;  end
    archive_limit = 500; if isfield(params, 'archive_limit'); archive_limit = params.archive_limit; end
    goa_prob    = 0.25;  if isfield(params, 'goa_prob');    goa_prob    = params.goa_prob;    end
    adau_interval = 10;  if isfield(params, 'adau_interval'); adau_interval = params.adau_interval; end
    adapt_interval = 30;                 % 区域分裂/合并检查周期
    snapshot_interval = 10;
    if isfield(params, 'snapshot_interval'); snapshot_interval = params.snapshot_interval; end

    % 统一 params 内的场景引用 (calcMEC_Objectives 依赖)
    params.RRH = RRH;
    params.RRH_type = RRH_type;
    params.UAV_type = UAV_type;
    if ~isfield(params, 'D_UU'); params.D_UU = 10; end
    if ~isfield(params, 'D_RU'); params.D_RU = 10; end
    if ~isfield(params, 'E_max'); params.E_max = 30000; end

    n_vars = N_UAV * 2;
    knee_weights = [0.30, 0.35, 0.35];
    if isfield(params, 'knee_weights'); knee_weights = params.knee_weights; end

    %% ===== DBET 筛选集 (每 run 一次, 分层无偏) =====
    if Sw.dbet
        screen = build_screen_set(N_User, priorities, screen_frac);
        screen_scale = screen.scale;
    else
        screen_scale = ones(N_User, 1);
    end

    %% ===== 初始种群 (PICS 播种 / v1 回退) =====
    population = initPopulationPICS(User, priorities, N_User, pop_size, n_vars, N_UAV, ...
        Lb, Ub, sigma_init, Sw.pics, params, RRH);

    %% ===== 评估初始种群 (全量精确) =====
    pareto_archive = struct('UAV_pos', {}, 'Utility', {}, 'Latency', {}, 'Energy', {});
    objs_pop = zeros(pop_size, 3);   % [U, L, E] 精确值
    for i = 1:pop_size
        uav_pos = reshape(population(i, :), N_UAV, 2);
        [u, l, e, ~] = calcMEC_Objectives(uav_pos, User, priorities, params);
        objs_pop(i, :) = [u, l, e];
        pareto_archive = updateParetoArchive3D(pareto_archive, uav_pos, u, l, e, archive_limit);
    end

    %% ===== 初始化区域组合 (U/L/E 三角 + SHR 肩部区域; 膝点方向 |A|>=5 后加入) =====
    regions = initRegions(pareto_archive, N_UAV, sigma_init, Sw.mapm, Sw.sh);
    region_last_yield = ones(numel(regions), 1) * max_iter;

    eval_stats = struct('n_candidates', 0, 'n_screened', 0, 'n_exact', 0, 'n_archive_enter', 0);

    cg_curve = zeros(1, max_iter);
    curr_curve = zeros(1, max_iter);
    energy_consumption = zeros(1, max_iter);
    E_remaining_history = zeros(N_UAV, max_iter);
    front_history = struct('gen', {}, 'front', {});
    actual_iter = max_iter;

    %% ===== 主循环 =====
    for iter = 1:max_iter
        t = 1 - iter / max_iter;
        t2 = 1 + iter / max_iter;

        % ---------- 区域锚点 ----------
        anchors = getRegionAnchors(regions, pareto_archive, knee_weights);

        % ---------- ARB: UCB 预算分配 ----------
        n_alloc = allocateBudgetARB(regions, B_cand, Sw.arb);

        % ---------- 采样 (ALS / 标量) + GOA 逃逸 ----------
        offspring = zeros(B_cand, n_vars);
        offspring_tag = zeros(B_cand, 1);
        idx0 = 0;
        for k = 1:numel(regions)
            for j = 1:n_alloc(k)
                idx0 = idx0 + 1;
                pos = sampleFromRegion(regions(k), N_UAV, Sw.als);
                pos = max(repmat(Lb, N_UAV, 1), min(repmat(Ub, N_UAV, 1), pos));
                pos = enforceConstraints(pos, params.D_UU, params.D_RU, RRH);
                pos = max(repmat(Lb, N_UAV, 1), min(repmat(Ub, N_UAV, 1), pos));
                if Sw.goa && rand < goa_prob
                    pos = goaUVTurnOperator(pos, anchors{k}, mean(population, 1), ...
                        t, t2, n_vars, Lb, Ub, N_UAV, Sw.levy);
                    pos = max(repmat(Lb, N_UAV, 1), min(repmat(Ub, N_UAV, 1), pos));
                    pos = enforceConstraints(pos, params.D_UU, params.D_RU, RRH);
                    pos = max(repmat(Lb, N_UAV, 1), min(repmat(Ub, N_UAV, 1), pos));
                end
                offspring(idx0, :) = reshape(pos, 1, n_vars);
                offspring_tag(idx0) = k;
            end
        end
        eval_stats.n_candidates = eval_stats.n_candidates + idx0;

        % ---------- DBET 一级: 分层子集快速估计 ----------
        if Sw.dbet
            objs_est = zeros(idx0, 3);
            for i = 1:idx0
                uav_pos = reshape(offspring(i, :), N_UAV, 2);
                [u, l, e, ~] = calcMEC_Objectives(uav_pos, User, priorities, params, screen_scale);
                objs_est(i, :) = [u, l, e];
            end
            eval_stats.n_screened = eval_stats.n_screened + idx0;

            [est_front, ~] = nonDominatedSort(objs_est);
            est_f1 = find(est_front == 1);
            n_exact = max(5, round(exact_frac * idx0));
            if numel(est_f1) >= n_exact
                cd_est = crowdingDistance(objs_est, est_front, 1);
                [~, ord] = sort(cd_est(est_f1), 'descend');
                exact_idx = est_f1(ord(1:n_exact));
            else
                exact_idx = est_f1;
                rest = setdiff((1:idx0)', est_f1);
                cd_all = crowdingAll(objs_est);
                [~, ord] = sort(cd_all(rest), 'descend');
                exact_idx = [exact_idx; rest(ord(1:min(n_exact - numel(exact_idx), numel(rest))))];
            end
        else
            exact_idx = (1:idx0)';
        end

        % ---------- DBET 二级: 全量精确评估 ----------
        n_exact_actual = numel(exact_idx);
        objs_off = zeros(n_exact_actual, 3);
        off_pos = zeros(n_exact_actual, n_vars);
        off_tag = zeros(n_exact_actual, 1);
        for i2 = 1:n_exact_actual
            ii = exact_idx(i2);
            uav_pos = reshape(offspring(ii, :), N_UAV, 2);
            [u, l, e, ~] = calcMEC_Objectives(uav_pos, User, priorities, params);
            objs_off(i2, :) = [u, l, e];
            off_pos(i2, :) = offspring(ii, :);
            off_tag(i2) = offspring_tag(ii);
        end
        eval_stats.n_exact = eval_stats.n_exact + n_exact_actual;

        % ---------- 档案更新 (仅精确子代的 Front-1) ----------
        [front_off, ~] = nonDominatedSort(objs_off);
        f1_idx = find(front_off == 1);
        region_yield = zeros(numel(regions), 1);
        for i2 = f1_idx(:)'
            uav_pos = reshape(off_pos(i2, :), N_UAV, 2);
            pareto_archive = updateParetoArchive3D(pareto_archive, uav_pos, ...
                objs_off(i2, 1), objs_off(i2, 2), objs_off(i2, 3), archive_limit);
            region_yield(off_tag(i2)) = region_yield(off_tag(i2)) + 1;
        end
        eval_stats.n_archive_enter = eval_stats.n_archive_enter + numel(f1_idx);

        % ---------- 区域产出统计 (ARB 奖励) ----------
        for k = 1:numel(regions)
            regions(k).yield_ema = 0.7 * regions(k).yield_ema + 0.3 * region_yield(k);
            regions(k).alloc_total = regions(k).alloc_total + n_alloc(k);
            if region_yield(k) > 0
                region_last_yield(k) = 0;
            else
                region_last_yield(k) = min(region_last_yield(k) + 1, 10 * max_iter);
            end
        end

        % ---------- NSGA-II 环境选择 ----------
        combined_pop = [population; off_pos];
        combined_objs = [objs_pop; objs_off];
        [population, objs_pop] = nsga2Select(combined_pop, combined_objs, pop_size);

        % ---------- ADAU ----------
        if Sw.adau && mod(iter, adau_interval) == 0 && length(pareto_archive) >= 4
            regions = updateRegionsADAU(regions, pareto_archive, knee_weights, ...
                learning_rate, sigma_min, top_M, Sw.als, als_lambda);
        end

        % ---------- ARB: 分裂/合并; 膝点方向按需加入 ----------
        if Sw.arb && mod(iter, adapt_interval) == 0
            [regions, region_last_yield] = adaptRegions(regions, pareto_archive, ...
                knee_weights, region_max, region_last_yield, iter, sigma_init);
        end
        if Sw.mapm && length(pareto_archive) >= 5 && ~any(strcmp({regions.role}, 'knee'))
            knee_idx_a = identifyKneePoint(pareto_archive, knee_weights);
            newr = regions(1);
            newr.role = 'knee';
            newr.mu = pareto_archive(knee_idx_a).UAV_pos;
            newr.Sigma = sigma_min * ones(N_UAV, 2);
            newr.Cov = [];
            newr.yield_ema = 0;
            newr.alloc_total = 1;
            regions = [regions, newr]; %#ok<AGROW>
            region_last_yield = [region_last_yield; 0]; %#ok<AGROW>
        end

        % ---------- 收敛记录 ----------
        [arch_utils, arch_energies] = getParetoStats(pareto_archive);
        if ~isempty(arch_utils)
            [curr_best_u, curr_best_idx] = max(arch_utils);
            cg_curve(iter) = curr_best_u;
            curr_curve(iter) = curr_best_u;
            energy_consumption(iter) = arch_energies(curr_best_idx);
        else
            cg_curve(iter) = 0; curr_curve(iter) = 0; energy_consumption(iter) = 0;
        end
        E_remaining_history(:, iter) = params.E_max - energy_consumption(iter) / N_UAV;

        % ---------- 前沿快照 ----------
        if mod(iter, snapshot_interval) == 0 || iter == max_iter
            front_history(end+1) = struct('gen', iter, 'front', archiveToFront(pareto_archive)); %#ok<AGROW>
        end

        if mod(iter, 50) == 0
            fprintf('CMOA iter %d/%d, regions: %d, Archive: %d, exact/cand: %d/%d, BestU: %.2f\n', ...
                iter, max_iter, numel(regions), length(pareto_archive), ...
                eval_stats.n_exact, eval_stats.n_candidates, cg_curve(iter));
        end
    end

    %% ===== 最终输出 =====
    final_E_remaining = params.E_max - energy_consumption(actual_iter) / N_UAV;
    if ~isempty(pareto_archive)
        arch_utils = [pareto_archive.Utility];
        [~, max_u_idx] = max(arch_utils);
        bestUAV = pareto_archive(max_u_idx).UAV_pos;
        best_fit = pareto_archive(max_u_idx).Utility;
        final_E_remaining = params.E_max - pareto_archive(max_u_idx).Energy / N_UAV;
        best_sol = pareto_archive(max_u_idx);
    else
        [best_fit, best_idx] = max(objs_pop(:, 1));
        bestUAV = reshape(population(best_idx, :), N_UAV, 2);
        best_sol = struct('UAV_pos', bestUAV, 'Utility', best_fit, ...
            'Latency', objs_pop(best_idx, 2), 'Energy', objs_pop(best_idx, 3));
    end
end


%% ============== PICS: 优先级加权聚类播种 ==============
function population = initPopulationPICS(User, priorities, N_User, pop_size, n_vars, N_UAV, ...
    Lb, Ub, sigma_init, enable_pics, params, RRH)

    population = zeros(pop_size, n_vars);

    if enable_pics
        % p̃ 加权 k-means (自实现 Lloyd, 不依赖统计工具箱)
        n_cl = max(2, min(6, ceil(N_UAV / 3)));
        w = priorities(:) / sum(priorities);
        [~, ord] = sort(priorities(:), 'descend');
        n_cl = min(n_cl, N_User);
        centroids = User(ord(1:n_cl), :);
        for it = 1:20
            d2m = zeros(N_User, n_cl);
            for c = 1:n_cl
                d2m(:, c) = sum((User - centroids(c, :)) .^ 2, 2);
            end
            [~, lab] = min(d2m, [], 2);
            for c = 1:n_cl
                if any(lab == c)
                    centroids(c, :) = sum(User(lab == c, :) .* w(lab == c), 1) / sum(w(lab == c));
                end
            end
        end

        % 个体按簇轮转播种 + 抖动; 25% 均匀随机保持多样性
        for i = 1:pop_size
            if rand < 0.25
                pxy = Lb + (Ub - Lb) .* rand(1, 2);
            else
                c = mod(i - 1, n_cl) + 1;
                pxy = centroids(c, :) + 0.12 * sigma_init * randn(1, 2);
            end
            for j = 1:N_UAV
                population(i, (j-1)*2+1) = max(Lb(1), min(Ub(1), pxy(1) + 0.10 * sigma_init * randn()));
                population(i, (j-1)*2+2) = max(Lb(2), min(Ub(2), pxy(2) + 0.10 * sigma_init * randn()));
            end
        end
    else
        % 消融中性替换: 均匀随机初始化 (标准做法), 而非围绕中心的窄盒采样
        for i = 1:pop_size
            for j = 1:N_UAV
                population(i, (j-1)*2+1) = Lb(1) + (Ub(1) - Lb(1)) * rand();
                population(i, (j-1)*2+2) = Lb(2) + (Ub(2) - Lb(2)) * rand();
            end
        end
    end

    for i = 1:pop_size
        uav_pos = reshape(population(i, :), N_UAV, 2);
        uav_pos = enforceConstraints(uav_pos, params.D_UU, params.D_RU, RRH);
        % 约束投影后重新夹回部署边界 (避免推离越界)
        uav_pos(:, 1) = max(Lb(1), min(Ub(1), uav_pos(:, 1)));
        uav_pos(:, 2) = max(Lb(2), min(Ub(2), uav_pos(:, 2)));
        population(i, :) = reshape(uav_pos, 1, n_vars);
    end
end


%% ============== 区域组合初始化 ==============
function regions = initRegions(pareto_archive, N_UAV, sigma_init, enable_mapm, enable_sh)
    roles = {'U', 'L', 'E'};
    regions = struct('role', {}, 'mu', {}, 'Sigma', {}, 'Cov', {}, 'yield_ema', {}, 'alloc_total', {});
    if ~enable_mapm
        % no_mapm 消融变体: 单区域退化 (锚定档案 max-U 解, 与 v1 消融同款)
        mu0 = repmat([500, 500], N_UAV, 1) + 30 * randn(N_UAV, 2);
        if ~isempty(pareto_archive)
            [~, iu] = max([pareto_archive.Utility]);
            mu0 = pareto_archive(iu).UAV_pos;
        end
        regions(1).role = 'U';
        regions(1).mu = mu0;
        regions(1).Sigma = sigma_init * ones(N_UAV, 2);
        regions(1).Cov = [];
        regions(1).yield_ema = 0;
        regions(1).alloc_total = 1;
        return;
    end
    if length(pareto_archive) >= 3
        arch_utils = [pareto_archive.Utility];
        arch_lats = [pareto_archive.Latency];
        arch_nrgs = [pareto_archive.Energy];
        [~, iu] = max(arch_utils); [~, il] = min(arch_lats); [~, ie] = min(arch_nrgs);
        picks = [iu, il, ie];
        for k = 1:3
            regions(k).role = roles{k};
            regions(k).mu = pareto_archive(picks(k)).UAV_pos;
            regions(k).Sigma = sigma_init * ones(N_UAV, 2);
            regions(k).Cov = [];
            regions(k).yield_ema = 0;
            regions(k).alloc_total = 1;
        end
    else
        for k = 1:3
            regions(k).role = roles{k};
            regions(k).mu = repmat([500, 500], N_UAV, 1) + 30 * randn(N_UAV, 2);
            regions(k).Sigma = sigma_init * ones(N_UAV, 2);
            regions(k).Cov = [];
            regions(k).yield_ema = 0;
            regions(k).alloc_total = 1;
        end
    end
    % SHR: 肩部区域 (高效用端的最小能耗解) —— 论文报告点与 HV 增益最集中的区域
    if enable_sh && ~isempty(pareto_archive)
        k = numel(regions) + 1;
        regions(k).role = 'SH';
        regions(k).mu = shoulderAnchor(pareto_archive);
        regions(k).Sigma = 0.6 * sigma_init * ones(N_UAV, 2);
        regions(k).Cov = [];
        regions(k).yield_ema = 0;
        regions(k).alloc_total = 1;
    end
end


%% ============== 肩部锚点 (SHR) ==============
function p = shoulderAnchor(pareto_archive)
% 在效用 >= 97% U_max 的档案点中取能耗最小者 -> 前沿肩部/报告点附近
    U = [pareto_archive.Utility];
    E = [pareto_archive.Energy];
    U_max = max(U);
    cand = find(U >= 0.97 * U_max);
    [~, rel] = min(E(cand));
    p = pareto_archive(cand(rel)).UAV_pos;
end


%% ============== 区域锚点提取 ==============
function anchors = getRegionAnchors(regions, pareto_archive, knee_weights)
    K = numel(regions);
    anchors = cell(K, 1);
    knee_idx = -1;
    if length(pareto_archive) >= 5
        knee_idx = identifyKneePoint(pareto_archive, knee_weights);
    end
    for k = 1:K
        switch regions(k).role
            case 'U'
                [~, iu] = max([pareto_archive.Utility]); anchors{k} = pareto_archive(iu).UAV_pos;
            case 'L'
                [~, il] = min([pareto_archive.Latency]); anchors{k} = pareto_archive(il).UAV_pos;
            case 'E'
                [~, ie] = min([pareto_archive.Energy]); anchors{k} = pareto_archive(ie).UAV_pos;
            case 'SH'
                anchors{k} = shoulderAnchor(pareto_archive);
            case 'knee'
                if knee_idx > 0
                    anchors{k} = pareto_archive(knee_idx).UAV_pos;
                else
                    anchors{k} = regions(k).mu;
                end
            otherwise
                n = length(pareto_archive);
                best_d = inf; best_p = regions(k).mu;
                for a = 1:n
                    dca = norm(pareto_archive(a).UAV_pos(:) - regions(k).mu(:));
                    if dca < best_d
                        best_d = dca; best_p = pareto_archive(a).UAV_pos;
                    end
                end
                anchors{k} = best_p;
        end
    end
end


%% ============== ARB: UCB 预算分配 ==============
function n_alloc = allocateBudgetARB(regions, B_cand, enable_arb)
    K = numel(regions);
    n_alloc = zeros(1, K);
    if ~enable_arb || K == 1
        % 等额分配, 但 SHR 肩部为精修区域 -> 只占常规区域 60% 的份额
        w = ones(1, K);
        for k = 1:K
            if strcmp(regions(k).role, 'SH'); w(k) = 0.6; end
        end
        n_alloc = floor(B_cand * w / sum(w));
        n_alloc(1) = n_alloc(1) + (B_cand - sum(n_alloc));
        return;
    end
    scores = zeros(1, K);
    total_alloc = sum([regions.alloc_total]) + K;
    for k = 1:K
        exploit = regions(k).yield_ema;
        explore = 0.5 * sqrt(2 * log(total_alloc) / (regions(k).alloc_total + 1));
        scores(k) = exploit + explore + 1e-6;
    end
    raw = B_cand * scores / sum(scores);
    n_alloc = max(4, round(raw));
    diff_b = B_cand - sum(n_alloc);
    guard = 0;
    while diff_b ~= 0 && guard < 100
        guard = guard + 1;
        if diff_b > 0
            [~, kmax] = max(raw - n_alloc);
            n_alloc(kmax) = n_alloc(kmax) + 1; diff_b = diff_b - 1;
        else
            cand_adjust = find(n_alloc > 4);
            if isempty(cand_adjust); break; end
            [~, kmin] = min(raw(cand_adjust) - n_alloc(cand_adjust));
            n_alloc(cand_adjust(kmin)) = n_alloc(cand_adjust(kmin)) - 1; diff_b = diff_b + 1;
        end
    end
end


%% ============== ALS: 区域采样 ==============
function pos = sampleFromRegion(region, N_UAV, enable_als)
    use_cov = enable_als && ~isempty(region.Cov);
    if use_cov
        [ok, Lmat] = cholSafe(region.Cov);
        if ok
            eps_mat = randn(N_UAV, 2);
            pos = region.mu + reshape(Lmat * eps_mat(:), N_UAV, 2);
            return;
        end
    end
    pos = region.mu + region.Sigma .* randn(N_UAV, 2);
end

function [ok, L] = cholSafe(C)
    ok = false; L = [];
    [R, p] = chol((C + C') / 2 + 1e-9 * eye(size(C, 1)), 'lower');
    if p == 0
        ok = true; L = R;
        return;
    end
    % 特征值下限修正
    [V, D] = eig((C + C') / 2);
    dvals = max(diag(D), 1e-6);
    ok = true;
    L = V * diag(sqrt(dvals));
end


%% ============== GOA U/V/Turn+Levy 逃逸算子 ==============
function new_pos = goaUVTurnOperator(pos, global_best, pop_mean_mat, t, t2, dim, Lb, Ub, N_UAV, enable_levy)
    if rand > 0.5
        a = 2 * cos(2 * pi * rand) * t;
        b = 2 * abs(2 * pi * rand) * t;
        A = (2 * rand - 1) * a;
        B = (2 * rand - 1) * b;

        if rand >= 0.5
            u1 = -a + 2 * a .* rand(1, dim);
            u2 = A * (pos(:)' - global_best(:)');
            new_pos = pos(:)' + u1 + u2;
        else
            v1 = -b + 2 * b .* rand(1, dim);
            v2 = B * (pos(:)' - pop_mean_mat(1:dim));
            new_pos = pos(:)' + v1 + v2;
        end
    else
        vel = 1.5;
        M = 2.5;
        L = 0.2 + (2 - 0.2) * rand();
        r = M * vel^2 / L;
        Captureability = 1 / (r * t2);

        if Captureability > 0.15
            delta = Captureability .* abs(pos(:)' - global_best(:)');
            new_pos = t * delta .* (pos(:)' - global_best(:)') + pos(:)';
        elseif enable_levy
            P = levyStep(dim);
            new_pos = global_best(:)' - (global_best(:)' - pos(:)') .* P * t;
        else
            new_pos = pos(:)' + randn(1, dim) * 0.5 * t * 100;
        end
    end
    new_pos = reshape(new_pos, N_UAV, 2);
end


%% ============== Levy 步长 ==============
function step = levyStep(d)
    beta = 1.5;
    sigma = (gamma(1 + beta) * sin(pi * beta / 2) / ...
        (gamma((1 + beta) / 2) * beta * 2 ^ ((beta - 1) / 2))) ^ (1 / beta);
    u = randn(1, d) * sigma;
    v = randn(1, d);
    step = u ./ (abs(v) .^ (1 / beta) + 1e-12);
end


%% ============== 非支配排序 ==============
function [front_no, max_front] = nonDominatedSort(objs)
    N = size(objs, 1);
    F = [-objs(:, 1), objs(:, 2), objs(:, 3)];
    front_no = zeros(N, 1);
    domination_count = zeros(N, 1);
    dominated_set = cell(N, 1);
    for i = 1:N
        for j = i+1:N
            if all(F(i, :) <= F(j, :)) && any(F(i, :) < F(j, :))
                dominated_set{i} = [dominated_set{i}, j];
                domination_count(j) = domination_count(j) + 1;
            elseif all(F(j, :) <= F(i, :)) && any(F(j, :) < F(i, :))
                dominated_set{j} = [dominated_set{j}, i];
                domination_count(i) = domination_count(i) + 1;
            end
        end
    end
    current_front = find(domination_count == 0);
    front_no(current_front) = 1;
    max_front = 1;
    while ~isempty(current_front)
        next_front = [];
        for i = current_front(:)'
            for j = dominated_set{i}
                domination_count(j) = domination_count(j) - 1;
                if domination_count(j) == 0 && front_no(j) == 0
                    next_front = [next_front, j];
                    front_no(j) = max_front + 1;
                end
            end
        end
        if ~isempty(next_front)
            max_front = max_front + 1;
            current_front = next_front(:);
        else
            break;
        end
    end
end


%% ============== 拥挤度 ==============
function cd = crowdingDistance(objs, front_no, front_id)
    idx = find(front_no == front_id);
    n = length(idx);
    cd = zeros(size(objs, 1), 1);
    if n <= 2
        cd(idx) = inf;
        return;
    end
    F = [-objs(idx, 1), objs(idx, 2), objs(idx, 3)];
    for m = 1:3
        [sorted_f, ord] = sort(F(:, m));
        cd(idx(ord(1))) = inf;
        cd(idx(ord(end))) = inf;
        span = max(sorted_f(end) - sorted_f(1), 1e-12);
        for j = 2:n-1
            cd(idx(ord(j))) = cd(idx(ord(j))) + (sorted_f(j+1) - sorted_f(j-1)) / span;
        end
    end
end

function cd = crowdingAll(objs)
    N = size(objs, 1);
    cd = zeros(N, 1);
    if N <= 2
        cd(:) = inf;
        return;
    end
    F = [-objs(:, 1), objs(:, 2), objs(:, 3)];
    for m = 1:3
        [sorted_f, ord] = sort(F(:, m));
        cd(ord(1)) = inf;
        cd(ord(end)) = inf;
        span = max(sorted_f(end) - sorted_f(1), 1e-12);
        for j = 2:N-1
            cd(ord(j)) = cd(ord(j)) + (sorted_f(j+1) - sorted_f(j-1)) / span;
        end
    end
end


%% ============== NSGA-II 选择 ==============
function [selected_pop, selected_objs] = nsga2Select(combined_pop, combined_objs, N)
    pop_size = size(combined_pop, 1);
    [front_no, max_front] = nonDominatedSort(combined_objs);
    cd = zeros(pop_size, 1);
    for f = 1:max_front
        cd = cd + crowdingDistance(combined_objs, front_no, f);
    end
    selected = false(pop_size, 1);
    for f = 1:max_front
        front_idx = find(front_no == f);
        if sum(selected) + length(front_idx) <= N
            selected(front_idx) = true;
        else
            remaining = N - sum(selected);
            front_cd = cd(front_idx);
            [~, rank] = sort(front_cd, 'descend');
            selected(front_idx(rank(1:remaining))) = true;
            break;
        end
    end
    selected_pop = combined_pop(selected, :);
    selected_objs = combined_objs(selected, :);
end


%% ============== ADAU: 交叉熵区域更新 (mu + 协方差) ==============
function regions = updateRegionsADAU(regions, pareto_archive, knee_weights, lr, sigma_min, top_M, enable_als, als_lambda)
    if nargin < 8 || isempty(als_lambda); als_lambda = 0.3; end
    K = numel(regions);
    anchors = getRegionAnchors(regions, pareto_archive, knee_weights);
    n_arch = length(pareto_archive);
    M_use = min(top_M, n_arch);
    N_UAV = size(regions(1).mu, 1);

    for k = 1:K
        target_pos = anchors{k};
        dists = zeros(n_arch, 1);
        for i = 1:n_arch
            dists(i) = norm(pareto_archive(i).UAV_pos(:) - target_pos(:));
        end
        [~, sort_idx] = sort(dists);
        top_idx = sort_idx(1:M_use);

        neigh = zeros(M_use, N_UAV * 2);
        for i = 1:M_use
            neigh(i, :) = pareto_archive(top_idx(i)).UAV_pos(:)';
        end

        new_mu = mean(neigh, 1);
        var_d = var(neigh, 0, 1);
        old_mu = regions(k).mu(:)';
        old_sd = regions(k).Sigma(:)';

        regions(k).mu = reshape((1 - lr) * old_mu + lr * new_mu, N_UAV, 2);

        if enable_als && M_use >= 5
            cov_full = cov(neigh) + 1e-6 * eye(size(neigh, 2));
            diag_full = diag(var_d);
            new_cov = (1 - als_lambda) * diag_full + als_lambda * cov_full;
            old_cov = regions(k).Cov;
            if isempty(old_cov) || ~isequal(size(old_cov), size(new_cov))
                regions(k).Cov = new_cov;
            else
                regions(k).Cov = (1 - lr) * old_cov + lr * new_cov;
            end
            sd_new = sqrt(max(var_d, sigma_min^2));
            regions(k).Sigma = reshape((1 - lr) * old_sd + lr * sd_new, N_UAV, 2);
        else
            sd_new = sqrt(max(var_d, sigma_min^2));
            regions(k).Sigma = reshape((1 - lr) * old_sd + lr * sd_new, N_UAV, 2);
        end

        if strcmp(regions(k).role, 'knee')
            min_gap = inf;
            for j = 1:K
                if j ~= k
                    dca = norm(regions(k).mu(:) - regions(j).mu(:));
                    if dca < min_gap; min_gap = dca; end
                end
            end
            if min_gap < inf
                floor_sigma = max(sigma_min, 0.15 * min_gap);
                regions(k).Sigma = max(regions(k).Sigma, floor_sigma);
            end
        else
            regions(k).Sigma = max(regions(k).Sigma, sigma_min);
        end
    end
end


%% ============== ARB: 区域分裂 / 合并 ==============
function [regions, region_last_yield] = adaptRegions(regions, pareto_archive, knee_weights, ...
    region_max, region_last_yield, iter, sigma_init)

    K = numel(regions);
    N_UAV = size(regions(1).mu, 1);
    anchors = getRegionAnchors(regions, pareto_archive, knee_weights);
    n_arch = length(pareto_archive);

    % ----- 分裂: 高产出区域且精英邻域呈双簇 -----
    if K < region_max && n_arch >= 12
        for k = 1:K
            if regions(k).yield_ema >= 1.5
                target_pos = anchors{k};
                dists = zeros(n_arch, 1);
                for i = 1:n_arch
                    dists(i) = norm(pareto_archive(i).UAV_pos(:) - target_pos(:));
                end
                [~, sort_idx] = sort(dists);
                M2 = min(12, n_arch);
                neigh = zeros(M2, N_UAV * 2);
                for i = 1:M2
                    neigh(i, :) = pareto_archive(sort_idx(i)).UAV_pos(:)';
                end
                c1 = neigh(1, :); c2 = neigh(end, :);
                lab = true(M2, 1);
                for it = 1:8
                    d1 = vecnorm(neigh - c1, 2, 2);
                    d2m = vecnorm(neigh - c2, 2, 2);
                    lab = d1 <= d2m;
                    if all(lab) || ~any(lab); break; end
                    c1 = mean(neigh(lab, :), 1);
                    c2 = mean(neigh(~lab, :), 1);
                end
                sep = norm(c1 - c2);
                if sep > 120 && any(~lab)
                    regions(k).mu = reshape(c1, N_UAV, 2);
                    newr = regions(k);
                    newr.role = 'extra';
                    newr.mu = reshape(c2, N_UAV, 2);
                    newr.Sigma = max(sigma_init * 0.4 * ones(N_UAV, 2), 15);
                    newr.Cov = [];
                    newr.yield_ema = 0;
                    newr.alloc_total = 1;
                    regions = [regions, newr]; %#ok<AGROW>
                    region_last_yield = [region_last_yield; 0]; %#ok<AGROW>
                    break;
                end
            end
        end
    end

    % ----- 合并: 长期无产出的 extra 区域 -----
    K = numel(regions);
    if K > 3
        for k = K:-1:1
            if ~strcmp(regions(k).role, 'extra'); continue; end
            if region_last_yield(k) >= 50
                regions(k) = [];
                region_last_yield(k) = [];
                break;
            end
        end
    end
end


%% ============== 膝点识别 (与决策框架 Eq.29 一致) ==============
function knee_idx = identifyKneePoint(pareto_archive, w)
    if nargin < 2 || isempty(w)
        w = [0.30, 0.35, 0.35];
    end
    if length(pareto_archive) <= 1
        knee_idx = 1;
        return;
    end
    U = [pareto_archive.Utility]';
    L = [pareto_archive.Latency]';
    E = [pareto_archive.Energy]';
    objs = [-U, L, E];
    mins = min(objs, [], 1);
    maxs = max(objs, [], 1);
    norm_objs = (objs - mins) ./ (maxs - mins + 1e-9);
    ideal_norm = zeros(1, 3);
    rho = 0.001;
    cheb_dist = zeros(size(norm_objs, 1), 1);
    for i = 1:size(norm_objs, 1)
        gap = w .* abs(norm_objs(i, :) - ideal_norm);
        cheb_dist(i) = max(gap) + rho * sum(gap);
    end
    [~, knee_idx] = min(cheb_dist);
end


%% ============== 工具函数 ==============
function [utils, energies] = getParetoStats(pareto_archive)
    if isempty(pareto_archive)
        utils = []; energies = [];
        return;
    end
    utils = [pareto_archive.Utility];
    energies = [pareto_archive.Energy];
end

function fr = archiveToFront(pareto_archive)
    n = length(pareto_archive);
    fr = zeros(n, 3);
    for k = 1:n
        fr(k, :) = [pareto_archive(k).Utility, pareto_archive(k).Latency, pareto_archive(k).Energy];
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
        % 投影后夹回部署区域, 防止推离越界 (地图统一为 [0,1000]^2)
        uav_pos = max(0, min(1000, uav_pos));
        if ~changed
            break;
        end
    end
end
