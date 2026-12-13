function res = run_single(alg_name, map_name, run_id, project_dir, param_overrides)
% run_single - 单次运行 -> 单个 mat 文件 (结果单独放置, 基线可复用)
%
% 输出: experiments/results/runs/<alg>/<map>/run_XX.mat
%
% 每个文件包含: 精确档案前沿 / MaxU 与膝点解 (含部署位置) / 覆盖率 / 成功率 /
%               收敛曲线 / 逐代前沿快照 (HV 收敛) / 运行时间 / 评估计数

    script_dir = fileparts(mfilename('fullpath'));
    if nargin < 4 || isempty(project_dir)
        project_dir = fileparts(script_dir);
    end
    addpath(genpath(project_dir));

    % ===== 场景上下文 (单一事实来源: 岛屿衰减 + 模型 v4 参数) =====
    [User, priorities, N_User, N_UAV, RRH, RRH_type, N_RRH, UAV_type, Ub, Lb, params, map_data] = ...
        experiment_context(project_dir, map_name);

    % ===== 算法级参数覆盖 (机制开关等) =====
    if nargin >= 5 && ~isempty(param_overrides)
        fn = fieldnames(param_overrides);
        for k = 1:numel(fn)
            params.(fn{k}) = param_overrides.(fn{k});
        end
    end

    % ===== 随机种子: 所有算法共用同一组种子 (run_1..run_5 完全对齐, 可复现) =====
    stream = RandStream('mt19937ar', 'Seed', 2026 + run_id * 200);
    RandStream.setGlobalStream(stream);

    % ===== 运行 =====
    global FPE_EVAL_COUNT
    FPE_EVAL_COUNT = 0;
    t_start = tic;
    pareto_archive = [];
    front_history = struct('gen', {}, 'front', {});
    eval_stats = [];
    cg_curve = [];
    bestUAV = zeros(N_UAV, 2);

    switch alg_name
        case 'cSA'
            [~, bestUAV, cg_curve, ~, pareto_archive, front_history] = ...
                cSA_UAV(N_User, User, N_RRH, RRH, RRH_type, N_UAV, UAV_type, Ub, Lb, params, priorities);
        case 'GOA'
            [~, bestUAV, cg_curve, ~, pareto_archive, front_history] = ...
                GOA_UAV(N_User, User, N_RRH, RRH, RRH_type, N_UAV, UAV_type, Ub, Lb, params, priorities);
        case 'NSGA2'
            [~, bestUAV, cg_curve, ~, pareto_archive, front_history] = ...
                NSGA2_UAV(N_User, User, N_RRH, RRH, RRH_type, N_UAV, UAV_type, Ub, Lb, params, priorities);
        case 'MOEAD'
            [~, bestUAV, cg_curve, ~, pareto_archive, front_history] = ...
                MOEA_D_UAV(N_User, User, N_RRH, RRH, RRH_type, N_UAV, UAV_type, Ub, Lb, params, priorities);
        case 'NSGA3'
            [~, bestUAV, cg_curve, ~, pareto_archive, front_history] = ...
                NSGA3_UAV(N_User, User, N_RRH, RRH, RRH_type, N_UAV, UAV_type, Ub, Lb, params, priorities);
        case 'KnEA'
            [~, bestUAV, cg_curve, ~, pareto_archive, front_history] = ...
                KnEA_UAV(N_User, User, N_RRH, RRH, RRH_type, N_UAV, UAV_type, Ub, Lb, params, priorities);
        case {'FPE', 'FPE_noSeed', 'FPE_noFlow', 'FPE_noGOA'}
            % 场投影演化 (Field-Projection Evolution)
            % FPE_noSeed / noFlow / noGOA: 关闭场播种 / 覆盖边界投影 / GOA 跃迁
            switch alg_name
                case 'FPE_noSeed'; params.fpe_f_seed = 0;
                case 'FPE_noFlow'; params.fpe_f_flow = 0;
                case 'FPE_noGOA';  params.fpe_f_goa  = 0;
            end
            [~, bestUAV, cg_curve, ~, pareto_archive, front_history] = ...
                FPE_UAV(N_User, User, N_RRH, RRH, RRH_type, N_UAV, UAV_type, Ub, Lb, params, priorities);
        otherwise
            % 敏感性分析标签: FPE_SENS_<相位>_<配置> (前缀匹配), 参数经 param_overrides 注入
            if strncmp(alg_name, 'FPE_SENS', 8)
                [~, bestUAV, cg_curve, ~, pareto_archive, front_history] = ...
                    FPE_UAV(N_User, User, N_RRH, RRH, RRH_type, N_UAV, UAV_type, Ub, Lb, params, priorities);
            else
                error('未知算法: %s', alg_name);
            end
    end
    runtime = toc(t_start);

    % ===== 实际目标函数评估次数 (搜索阶段, 不含事后指标复核) =====
    global FPE_EVAL_COUNT
    n_fe_actual = FPE_EVAL_COUNT;

    % ===== 操作点提取 (MaxU / 膝点, 精确档案值) =====
    best_utility_solution = selectMaxUtilitySolution(pareto_archive, bestUAV, User, priorities, params);
    best_knee_solution = selectKneeSolution(pareto_archive, bestUAV, User, priorities, params);

    % ===== 用户级指标 (成功率 / Priority-4 完成率 / 分层占比 / 约束) =====
    metrics_maxU = computeRunMetrics(best_utility_solution.info, params, N_RRH, N_UAV);
    metrics_knee = computeRunMetrics(best_knee_solution.info, params, N_RRH, N_UAV);
    best_utility_solution = rmfield(best_utility_solution, 'info');
    best_knee_solution = rmfield(best_knee_solution, 'info');

    % ===== 最终解可行性核验 (边界/间距/容量/电池/时延) =====
    viol_maxU = validateSolution(best_utility_solution.UAV_pos, User, priorities, params);
    viol_knee = validateSolution(best_knee_solution.UAV_pos, User, priorities, params);
    if viol_maxU.total > 0 || viol_knee.total > 0
        fprintf('[WARN] %s %s run_%02d 约束违反: MaxU=%d, Knee=%d\n', ...
            alg_name, map_name, run_id, viol_maxU.total, viol_knee.total);
    end

    cov_high = calcCoverageWithRRH(best_utility_solution.UAV_pos, User(priorities >= 3, :), ...
        params.cover_radius, RRH, params.RRH_radius) * 100;
    cov_total = calcCoverageWithRRH(best_utility_solution.UAV_pos, User, ...
        params.cover_radius, RRH, params.RRH_radius) * 100;

    cg_curve = sanitizeConvergenceCurve(cg_curve);

    res = struct();
    res.alg = alg_name;
    res.map_name = map_name;
    res.run_id = run_id;
    res.model_version = params.model_version;

    % ===== 评估预算 (全算法统一: 初始种群 + FES_max 代 x 种群规模) =====
    pop_size = getdef(params, 'K', 40) * 3;
    max_gen = getdef(params, 'FES_max', 300);
    n_budget = pop_size * (max_gen + 1);

    % ===== 配置指纹 (每个 mat 自带当时的机制开关与关键参数, 永久防混杂) =====
    res.config = struct( ...
        'mapm',         getdef(params, 'enable_mapm', true), ...
        'als',          getdef(params, 'enable_als', true), ...
        'pics',         getdef(params, 'enable_pics', true), ...
        'goa',          getdef(params, 'enable_goa', true), ...
        'adau',         getdef(params, 'enable_adau', true), ...
        'levy',         getdef(params, 'enable_levy', true), ...
        'arb',          getdef(params, 'enable_arb', false), ...
        'dbet',         getdef(params, 'enable_dbet', false), ...
        'sh',           getdef(params, 'enable_sh', true), ...
        'sigma_init',   getdef(params, 'sigma_init', 150), ...
        'sigma_min',    getdef(params, 'sigma_min', 15), ...
        'learning_rate', getdef(params, 'learning_rate', 0.3), ...
        'top_M',        getdef(params, 'top_M', 12), ...
        'als_lambda',   getdef(params, 'als_lambda', 0.3), ...
        'goa_prob',     getdef(params, 'goa_prob', 0.25), ...
        'adau_interval', getdef(params, 'adau_interval', 10), ...
        'archive_limit', getdef(params, 'archive_limit', 500), ...
        'K',            getdef(params, 'K', 40), ...
        'FES_max',      getdef(params, 'FES_max', 300), ...
        'max_gen',      max_gen, ...
        'pop_size',     pop_size, ...
        'n_candidates', n_budget, ...
        'load_tag',     getdef(params, 'load_tag', 'base'), ...
        'fpe_f_seed',   getdef(params, 'fpe_f_seed', 0.20), ...
        'fpe_f_flow',   getdef(params, 'fpe_f_flow', 0.45), ...
        'fpe_f_goa',    getdef(params, 'fpe_f_goa', 0.20), ...
        'fpe_p_mut',    getdef(params, 'fpe_p_mut', 0.50), ...
        'fpe_cand_cap', getdef(params, 'fpe_cand_cap', 450));
    res.archive_front = archiveToFront(pareto_archive);
    res.pareto_size = size(res.archive_front, 1);
    res.maxU = best_utility_solution;
    res.knee = best_knee_solution;
    res.cov_high = cov_high;
    res.cov_total = cov_total;
    res.cg_curve = cg_curve;
    res.front_history = front_history;
    res.runtime = runtime;
    if isempty(eval_stats)
        eval_stats = struct('n_candidates', n_budget, 'n_screened', 0, ...
            'n_exact', n_budget, 'n_archive_enter', numel(pareto_archive));
    end
    eval_stats.n_objective_calls_actual = n_fe_actual;
    eval_stats.n_candidates_planned = n_budget;
    res.eval_stats = eval_stats;
    res.n_objective_calls = n_fe_actual;
    res.user_metrics = metrics_maxU;
    res.user_metrics_knee = metrics_knee;
    res.violations_maxU = viol_maxU;
    res.violations_knee = viol_knee;
    res.N_User = N_User; res.N_UAV = N_UAV; res.N_RRH = N_RRH;
    res.User = User; res.priorities = priorities;
    res.priorities_raw = params.raw_priorities(:);

    % ===== 保存 (一次运行一个 mat; 对比实验入 runs/, 消融变体入 ablation/) =====
    category = alg_category(alg_name);
    out_dir = fullfile(results_root(), category, alg_name, map_name);
    if ~exist(out_dir, 'dir'); mkdir(out_dir); end
    out_file = fullfile(out_dir, sprintf('run_%02d.mat', run_id));
    save(out_file, 'res', '-v7.3');
end


%% ===== 辅助函数 =====
function solution = selectMaxUtilitySolution(pareto_archive, fallback_uav, User, priorities, params)
    if isempty(pareto_archive)
        [util, lat, nrg, sr, info] = calcMEC_Objectives(fallback_uav, User, priorities, params);
        solution = struct('UAV_pos', fallback_uav, 'Utility', util, 'Latency', lat, ...
            'Energy', nrg, 'SuccessRate', sr, 'info', info);
        return;
    end
    arch_util = [pareto_archive.Utility];
    [~, max_idx] = max(arch_util);
    selected_uav = pareto_archive(max_idx).UAV_pos;
    [~, ~, ~, sr, info] = calcMEC_Objectives(selected_uav, User, priorities, params);
    solution = struct('UAV_pos', selected_uav, ...
        'Utility', pareto_archive(max_idx).Utility, ...
        'Latency', pareto_archive(max_idx).Latency, ...
        'Energy', pareto_archive(max_idx).Energy, ...
        'SuccessRate', sr, 'info', info);
end

function solution = selectKneeSolution(pareto_archive, fallback_uav, User, priorities, params)
    if isempty(pareto_archive)
        [util, lat, nrg, sr, info] = calcMEC_Objectives(fallback_uav, User, priorities, params);
        solution = struct('UAV_pos', fallback_uav, 'Utility', util, 'Latency', lat, ...
            'Energy', nrg, 'SuccessRate', sr, 'info', info);
        return;
    end
    U = [pareto_archive.Utility]';
    L = [pareto_archive.Latency]';
    E = [pareto_archive.Energy]';
    objs = [-U, L, E];
    mins = min(objs, [], 1);
    maxs = max(objs, [], 1);
    norm_objs = (objs - mins) ./ (maxs - mins + 1e-9);
    w = [0.30, 0.35, 0.35];
    rho = 0.001;
    cheb_dist = zeros(size(norm_objs, 1), 1);
    for i = 1:size(norm_objs, 1)
        gap = w .* abs(norm_objs(i, :));
        cheb_dist(i) = max(gap) + rho * sum(gap);
    end
    [~, knee_idx] = min(cheb_dist);
    selected_uav = pareto_archive(knee_idx).UAV_pos;
    [~, ~, ~, sr, info] = calcMEC_Objectives(selected_uav, User, priorities, params);
    solution = struct('UAV_pos', selected_uav, ...
        'Utility', pareto_archive(knee_idx).Utility, ...
        'Latency', pareto_archive(knee_idx).Latency, ...
        'Energy', pareto_archive(knee_idx).Energy, ...
        'SuccessRate', sr, 'info', info);
end

function m = computeRunMetrics(info, params, N_RRH, N_UAV)
% computeRunMetrics - 从精确评估的 info 提取论文所需用户级指标
    if isempty(info) || ~isfield(info, 'Connect')
        m = struct(); return;
    end
    N_User = numel(info.Connect);
    raw = params.raw_priorities(:);
    served = info.success_flags(:) == 1;
    conn = info.Connect(:) > 0;
    off = info.off_decision(:);
    ns = max(1, sum(served));

    m.conn_rate = mean(conn);
    m.served_users = sum(served);
    m.unsatisfied_users = N_User - sum(served);

    % Priority-4 完成率 (基于地图原始优先级, 非岛屿衰减后的有效优先级)
    idx4 = raw >= 4;
    m.p4_total = sum(idx4);
    m.p4_completed = sum(served & idx4);
    m.p4_rate = m.p4_completed / max(1, m.p4_total);

    % 分层任务占比 (仅统计成功任务)
    m.share_rrh_local = sum(served & off > 0 & off <= N_RRH) / ns;
    m.share_uav_local = sum(served & off > N_RRH & off <= N_RRH + N_UAV) / ns;
    m.share_bbu       = sum(served & off == N_RRH + N_UAV + 1) / ns;
    m.share_relay_rrh = sum(served & off == N_RRH + N_UAV + 1 & conn & info.Connect(:) <= N_RRH) / ns;
    m.share_relay_uav = sum(served & off == N_RRH + N_UAV + 1 & conn & info.Connect(:) > N_RRH) / ns;

    % 电池约束
    m.energy_violation_rate = mean(info.uav_energy(:) > params.E_max);
    m.n_depleted = sum(info.uav_energy(:) >= params.E_max);
    m.uav_energy_frac = mean(min(1, info.uav_energy(:) / params.E_max));

    % 时延/能耗构成 (v4: 四项能耗分解, 供审稿人核对)
    lat = info.latency_vec(:);
    m.total_latency = sum(lat(served));
    if any(served); m.mean_latency_ms = 1e3 * mean(lat(served)); else; m.mean_latency_ms = 0; end
    if isfield(info, 'flight_energy')
        m.energy_flight = sum(info.flight_energy);
        m.energy_hover  = sum(info.hover_energy);
        m.energy_compute = info.compute_energy;
        m.energy_relay   = info.relay_energy;
        m.energy_total   = sum(info.uav_energy);
        m.hover_share = m.energy_hover / max(1e-9, m.energy_total);
        m.active_uav  = sum(info.hover_time > 0);
        m.usable_uav  = sum(info.usable);
    end
end

function fr = archiveToFront(pareto_archive)
    n = length(pareto_archive);
    fr = zeros(n, 3);
    for k = 1:n
        fr(k, :) = [pareto_archive(k).Utility, pareto_archive(k).Latency, pareto_archive(k).Energy];
    end
end

function cov_ratio = calcCoverageWithRRH(UAV_pos, User_pos, UAV_radius, RRH, RRH_radius)
    covered = 0;
    for i = 1:size(User_pos, 1)
        user = User_pos(i, :);
        dist_UAV = min(sqrt(sum((UAV_pos - repmat(user, size(UAV_pos, 1), 1)).^2, 2)));
        dist_RRH = min(sqrt(sum((RRH - repmat(user, size(RRH, 1), 1)).^2, 2)));
        if dist_UAV <= UAV_radius || dist_RRH <= RRH_radius
            covered = covered + 1;
        end
    end
    cov_ratio = covered / size(User_pos, 1);
end

function curve = sanitizeConvergenceCurve(curve)
    curve = double(curve(:)');
    if isempty(curve); return; end
    curve(~isfinite(curve)) = NaN;
    first_valid = find(~isnan(curve), 1, 'first');
    if isempty(first_valid)
        curve = zeros(size(curve)); return;
    end
    curve(1:first_valid-1) = curve(first_valid);
    for idx = first_valid + 1:length(curve)
        if isnan(curve(idx)); curve(idx) = curve(idx - 1); end
    end
    curve = cummax(curve);
end

function v = getdef(S, name, default)
    if isfield(S, name)
        v = S.(name);
    else
        v = default;
    end
end
