function [User, priorities, N_User, N_UAV, RRH, RRH_type, N_RRH, UAV_type, Ub, Lb, params, map_data] = ...
        experiment_context(project_dir, map_name)
% experiment_context - 实验上下文统一构建器 (单一事实来源)
%
% 所有算法 (基线 + 提出算法) 共用同一份场景上下文, 保证公平:
%   1. 固定地图 (用户/任务参数) 从 maps/ 加载
%   2. 岛屿衰减 Eq.(15) 在此统一应用 -> priorities 变为有效优先级 p̃_i
%   3. 模型 v4 参数: 场景相关量 (节点规模/带宽/算力/电池) 从小/中/大配置读取,
%      物理常数 (H/alpha0/sigma2/ki/天线增益) 跨场景统一
%   4. 不再注入 best_algo_hyperparams.mat (旧版致命缺陷, 已移除)
%
% 模型 v4 (相对 v3 的变更):
%   - 转移能耗按往返计: 2*k_move*d (J), 悬停能耗按整时隙 P_hov*T_slot (J)
%   - 计算/中继能耗对"所有被分配的任务"累计 (不再只统计成功任务)
%   - 单机电池预算 E_max 为硬约束 (逐 UAV 核验, 见 validateSolution)

    maps_dir = fullfile(project_dir, 'maps');
    map_file = fullfile(maps_dir, [map_name, '.mat']);
    if ~exist(map_file, 'file')
        error('地图文件不存在: %s', map_file);
    end

    map_data = load(map_file);
    User = map_data.User;
    N_User = map_data.N_User;
    raw_priorities = double(map_data.priorities(:));

    if size(User, 1) == 200
        N_UAV = 8; config_suffix = 'Small';
    elseif size(User, 1) == 500
        N_UAV = 15; config_suffix = 'Medium';
    else
        N_UAV = 25; config_suffix = 'Large';
    end

    config_file = fullfile(maps_dir, ['Map_', config_suffix, '_Config.mat']);
    if ~exist(config_file, 'file')
        error('场景配置文件缺失: %s', config_file);
    end
    config_data = load(config_file);

    RRH = config_data.RRH;
    RRH_type = config_data.RRH_type;
    N_RRH = config_data.N_RRH;
    UAV_type = config_data.UAV_type;
    params.D = config_data.D;
    params.C = config_data.C;
    params.DT = config_data.DT;

    Lb = [0, 0]; Ub = [1000, 1000];

    % ===== 模型 v4: 场景相关参数 (小/中/大各自配置, 单一来源) =====
    params.RRH = RRH;
    params.RRH_type = RRH_type;
    params.UAV_type = UAV_type;
    params.scenario = config_suffix;

    params.N_CR  = config_data.N_CR;         % 单节点并发连接槽位
    params.N_CU  = config_data.N_CU;
    params.N_CEU = config_data.N_CEU;
    params.N_ERT = config_data.N_ERT;        % eRRH 本地执行槽位
    params.N_EUT = config_data.N_EUT;        % eUAV 本地执行槽位
    params.B_node = config_data.B_node;      % 单节点总带宽 (Hz)
    params.F_BBU  = config_data.F_BBU;       % BBU 池总算力 (Hz)
    params.f_BBU  = config_data.F_BBU;
    params.E_max  = config_data.E_max;       % 单机单时隙能量预算 (J)
    params.T_slot = config_data.T_slot;      % 时隙时长 (s)
    params.Pho    = config_data.P_hov;       % 悬停功率 (W)
    params.k_move = config_data.k_move;      % 转移能耗系数 (J/m)
    params.cover_radius = config_data.cover_radius;
    params.RRH_radius   = config_data.RRH_radius;
    params.f_eRRH = config_data.f_eRRH;      % eRRH 边缘服务器时钟
    params.f_eUAV = config_data.f_eUAV;      % eUAV 机载服务器时钟

    % ===== 模型 v4: 跨场景统一物理常数 =====
    params.D_UU = 10;                 % 最小 UAV-UAV 间距 (m)
    params.D_RU = 10;                 % 最小 UAV-RRH 间距 (m)
    params.omega0 = 0.9e6;            % 每用户带宽 = 5 PRB x 180 kHz
    params.bandwidth = 0.9e6;
    params.H = 50;                    % UAV 悬停高度 (m)
    params.Ptx = 0.2;                 % 用户上行功率 (W, 23 dBm)
    params.PtxR = 10;                 % RRH 中继功率 (W)
    params.PtxU = 10;                 % 标准 UAV 中继功率 (W)
    params.PtxEU = 5;                 % eUAV 中继功率 (W)
    params.alpha0 = 1.42e-4;          % 自由空间参考增益
    params.sigma2 = 3.98e-12;         % 噪声 + reuse-1 干扰余量 (-84 dBm)
    params.G_user = 1.0;              % 用户天线增益 (0 dBi)
    params.G_rrh  = 2.0;              % RRH 天线增益 (3 dBi)
    params.G_uav  = 2.0;              % 标准 UAV 天线增益 (3 dBi)
    params.G_euav = 3.9811;           % eUAV 定向阵列增益 (6 dBi)
    params.ki = 1e-27;                % 芯片能耗系数 (J/cycle)
    params.depot = [500, 500];        % 区域充电站 (往返转移能耗起终点)
    params.raw_priorities = raw_priorities;   % 原始优先级 (Priority-4 指标用)

    % 简化评估兜底路径字段 (实验管道不使用)
    params.B_total = config_data.B_node;
    params.F_total = 10e9;
    params.noise = params.sigma2;
    params.kappa = params.ki;

    % 能耗归一化上界: 全部 UAV 往返最远角 (707 m) + 整时隙悬停, 留 10% 余量
    params.energy_norm_max = 1.10 * numel(UAV_type) * ...
        (2 * params.k_move * 707.1 + params.Pho * params.T_slot);

    % ===== 岛屿衰减 Eq.(15): 原始优先级 -> 有效优先级 p̃_i =====
    center_point = [500, 500];
    cover_radius = params.cover_radius;
    tau_th = 3;          % 邻居密度阈值
    gamma_min = 0.8;     % 最小映射系数
    R_ref = 500;         % 孤岛衰减尺度 (m)
    R_scale = 800;       % 稀疏衰减尺度 (m)

    effective = zeros(N_User, 1);
    for i = 1:N_User
        dists_to_others = sqrt(sum((User - User(i, :)) .^ 2, 2));
        neighbor_count = sum(dists_to_others <= cover_radius) - 1;
        dist_to_center = norm(User(i, :) - center_point);

        if neighbor_count == 0
            discount = exp(-dist_to_center / R_ref);
        elseif neighbor_count < tau_th
            discount = gamma_min + (1 - gamma_min) * exp(-dist_to_center / R_scale);
        else
            discount = 1.0;
        end
        effective(i) = raw_priorities(i) * discount;
    end
    priorities = effective;

    % ===== 算法公共参数 (K=40 -> 种群 120, 全体算法一致) =====
    params.FES_max = 300;
    params.K = 40;
    params.enable_early_stop = false;
    params.enable_smart_stop = false;

    params.G_weights = [0.40, 0.30, 0.30];
    params.subpop_params = struct();
    params.subpop_params.mu0 = [500, 500];
    params.subpop_params.sigma0 = [150, 150; 120, 120; 80, 80];
    params.subpop_params.sigma_min = [5, 8, 3];
    params.subpop_params.w_inertia = [0.7, 0.6, 0.8];
    params.subpop_params.c = [0.15, 0.10, 0.08];
    params.subpop_params.q = [0.6, 0.5, 0.4];
    params.subpop_params.beta = [0.8, 0.7, 0.6];

    if ~isfield(params, 'D') || isempty(params.D) || length(params.D) ~= N_User
        params.D = ones(N_User, 1) * 2e6;
    end
    if ~isfield(params, 'C') || isempty(params.C) || length(params.C) ~= N_User
        params.C = ones(N_User, 1) * 0.5e9;
    end

    % 地图级任务参数覆盖 (泛化实验: 轻载/重载变体携带自己的 D/C/DT)
    if isfield(map_data, 'D') && numel(map_data.D) == N_User
        params.D = map_data.D;
    end
    if isfield(map_data, 'C') && numel(map_data.C) == N_User
        params.C = map_data.C;
    end
    if isfield(map_data, 'DT') && numel(map_data.DT) == N_User
        params.DT = map_data.DT;
    end
    if isfield(map_data, 'load_tag')
        params.load_tag = map_data.load_tag;   % 'base' / 'light' / 'heavy'
    end

    % 时延归一化上界: 单用户最强截止期 (总量上界 = N_User * max_latency)
    params.max_latency = max(params.DT);

    % ===== 场景快照 (存入结果文件, 保证可追溯) =====
    params.model_version = 'v4_slot_energy_roundtrip';
end
