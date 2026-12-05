function [utility, latency, energy, success_rate, info] = calcMEC_Objectives(UAV_pos, User, priorities, params, screen_scale)
% calcMEC_Objectives - 系统模型 v4 (真实化能耗 + 电池约束)
%
% 相对 v2/v3 的修复 (对应审稿 R1-C3 / R2#2#4#5 / 能耗审计):
%   1. 转移能耗按"往返"计: E_fly_j = 2 * k_move * ||p_j - depot||
%      (UAV 从区域充电站出发执行本时隙任务并返航; k_move = 20 J/m)
%   2. 悬停能耗按"整时隙"计: 任一被接入用户的 UAV 在本时隙全程驻留
%      E_hov_j = P_hov * T_slot (250 W x 15/20/30 s), 不再是零或单任务时长
%   3. 计算/中继能耗对"所有被分配的任务"累计 (含超时失败任务), 不再只统计成功任务
%   4. 单机电池硬约束: E_fly + E_hov + 5% 余量 <= E_max 的 UAV 才允许接入用户;
%      由此自然形成"最大部署半径" (586/618/653 m), 四角不可达
%   5. 时延口径不变: 逐用户 上行 + (本地执行 | 两跳中继 + BBU 均分算力)
%
% 目标: utility = Σ p̃_i [成功];  latency = Σ T_i [成功];
%       energy = Σ_j (fly + hover + compute + relay_tx)  [全部被分配任务]
%
% DBET 两级评估支持 (第 5 参数):
%   screen_scale: N_User x 1 缩放向量 (缺省 = 全量精确评估, 全 1)
%   仅用于候选解筛选排序; 所有写入档案/种群/论文的数值均为全量精确评估

    N_User = size(User, 1);
    N_UAV = size(UAV_pos, 1);

    % 目标函数评估计数 (用于核验各算法 FEs 是否严格对齐)
    global CMOA_EVAL_COUNT
    if isempty(CMOA_EVAL_COUNT); CMOA_EVAL_COUNT = 0; end
    CMOA_EVAL_COUNT = CMOA_EVAL_COUNT + 1;

    if nargin < 5
        screen_scale = [];
    end
    if isempty(screen_scale)
        screen_scale = ones(N_User, 1);
    end

    has_exact_inputs = isfield(params, 'D') && isfield(params, 'C') && isfield(params, 'DT') ...
        && isfield(params, 'RRH') && ~isempty(params.RRH);

    if has_exact_inputs
        [utility, latency, energy, success_rate, info] = evaluateExactMEC(UAV_pos, User, priorities, params, screen_scale);
    else
        [utility, latency, energy, success_rate] = evaluateSimplifiedMEC(UAV_pos, User, priorities, params);
        info = struct();
    end
end


function [utility, latency, energy, success_rate, info] = evaluateExactMEC(UAV_pos, User, priorities, params, w_scale)
    N_User = size(User, 1);
    N_UAV = size(UAV_pos, 1);
    RRH = params.RRH;
    N_RRH = size(RRH, 1);

    RRH_type = getType(params, 'RRH_type', N_RRH);
    UAV_type = getType(params, 'UAV_type', N_UAV);

    % ===== 模型 v4 常量 (params 为单一来源, 缺省值与 experiment_context 一致) =====
    H        = getp(params, 'H', 50);
    omega0   = getp(params, 'omega0', 0.9e6);
    alpha0   = getp(params, 'alpha0', 1.42e-4);
    sigma2   = getp(params, 'sigma2', 3.98e-12);
    f_eRRH   = getp(params, 'f_eRRH', 2e9);
    f_eUAV   = getp(params, 'f_eUAV', 2e9);
    F_BBU    = getp(params, 'F_BBU', 80e9);
    Ptx      = getp(params, 'Ptx', 0.2);
    PtxR     = getp(params, 'PtxR', 10);
    PtxU     = getp(params, 'PtxU', 10);
    PtxEU    = getp(params, 'PtxEU', 5);
    G_user   = getp(params, 'G_user', 1.0);
    G_rrh    = getp(params, 'G_rrh', 2.0);
    G_uav    = getp(params, 'G_uav', 2.0);
    G_euav   = getp(params, 'G_euav', 3.9811);
    Pho      = getp(params, 'Pho', 250);
    T_slot   = getp(params, 'T_slot', 20);
    ki       = getp(params, 'ki', 1e-27);
    k_move   = getp(params, 'k_move', 20);
    depot    = getp(params, 'depot', [500, 500]);
    E_ratio  = getp(params, 'battery_margin_ratio', 0.05);

    E_max = params.E_max;
    if isscalar(E_max)
        E_max = E_max * ones(N_UAV, 1);
    else
        E_max = E_max(:);
    end

    % ===== 飞行 (往返) 能耗 =====
    fly_distances = sqrt(sum((UAV_pos - repmat(depot, N_UAV, 1)) .^ 2, 2));
    flight_energy = 2 * k_move * fly_distances;

    % ===== 可接入掩码: 往返飞行 + 整时隙悬停 + 5% 余量 必须装得进电池 =====
    hover_energy_full = Pho * T_slot;
    usable = (flight_energy + hover_energy_full + E_ratio * E_max) <= E_max;
    usable_mask = true(1, N_UAV);
    usable_mask(~usable) = false;

    % 供下层接入/卸载使用的剩余能量 (可用机 = E_max - 飞行 - 悬停)
    E_remaining = zeros(1, N_UAV);
    E_remaining(usable) = E_max(usable)' - flight_energy(usable)' - hover_energy_full;

    % ===== Pass A: 接入 + 卸载决策 =====
    params_loc = params;
    if any(w_scale == 0)
        params_loc.screen_idx = find(w_scale > 0);
    end
    params_loc.usable_mask = usable_mask;
    params_loc.hover_energy_full = hover_energy_full;

    Connect = UserConnect_EnergyAware(User, N_User, RRH, N_RRH, RRH_type, UAV_pos, N_UAV, UAV_type, ...
        priorities, E_remaining, E_max, params_loc);
    off_decision = UserOffloading_EnergyAware(User, N_User, N_RRH, RRH, RRH_type, UAV_pos, N_UAV, UAV_type, ...
        params.D, params.C, priorities, Connect, E_remaining, E_max, params_loc);

    % ===== BBU 池负载: 中继任务数 -> 均分时钟 =====
    n_relay = sum(Connect ~= 0 & off_decision == N_RRH + N_UAV + 1);
    if n_relay < 1; n_relay = 1; end
    f_BBU_eff = F_BBU / n_relay;

    % ===== Pass B: 逐用户时延/成功判定 + 能耗累计 =====
    success_flags = zeros(1, N_User);
    latency_vec = zeros(1, N_User);

    compute_energy_uav = zeros(N_UAV, 1);
    relay_energy_uav   = zeros(N_UAV, 1);
    uav_task_count     = zeros(N_UAV, 1);

    for i = 1:N_User
        if w_scale(i) == 0; continue; end          % DBET 筛选层未采到
        index = off_decision(i);
        if Connect(i) == 0 || index == 0; continue; end

        D_user = getPerUserValue(params.D, i);
        C_user = getPerUserValue(params.C, i);
        DT_user = getPerUserValue(params.DT, i);

        if index <= N_RRH
            % ---- 路径 1: eRRH 本地计算 (上行 + 本地执行), 不消耗 UAV 能量 ----
            d2 = sum((RRH(index, :) - User(i, :)) .^ 2);
            r = rate(omega0, Ptx * G_user, alpha0, d2, sigma2);
            total_latency = D_user / r + C_user / f_eRRH;
            if total_latency <= DT_user
                success_flags(i) = 1;
                latency_vec(i) = total_latency;
            end

        elseif index <= N_RRH + N_UAV
            % ---- 路径 2: eUAV 本地计算 (上行 + 机载执行) ----
            j = index - N_RRH;
            d2 = sum((UAV_pos(j, :) - User(i, :)) .^ 2) + H^2;
            r = rate(omega0, Ptx * G_user, alpha0, d2, sigma2);
            total_latency = D_user / r + C_user / f_eUAV;
            if total_latency <= DT_user
                success_flags(i) = 1;
                latency_vec(i) = total_latency;
            end
            % 能耗: 计算能耗对被分配任务全计 (不看是否超时)
            e_cmp = ki * f_eUAV ^ 2 * C_user;
            compute_energy_uav(j) = compute_energy_uav(j) + e_cmp;
            uav_task_count(j) = uav_task_count(j) + 1;

        else
            % ---- 路径 3/4: 两跳中继到 BBU (BBU 均分算力) ----
            cindex = Connect(i);
            if cindex <= N_RRH
                d2_1 = sum((RRH(cindex, :) - User(i, :)) .^ 2);
                r1 = rate(omega0, Ptx * G_user, alpha0, d2_1, sigma2);
                d2_2 = sum(RRH(cindex, :) .^ 2);
                r2 = rate(omega0, PtxR * G_rrh, alpha0, d2_2, sigma2);
                total_latency = D_user / r1 + D_user / r2 + C_user / f_BBU_eff;
                if total_latency <= DT_user
                    success_flags(i) = 1;
                    latency_vec(i) = total_latency;
                end
            else
                j = cindex - N_RRH;
                if UAV_type(j) == 1
                    relay_power = PtxEU; relay_gain = G_euav;
                else
                    relay_power = PtxU; relay_gain = G_uav;
                end
                d2_1 = sum((UAV_pos(j, :) - User(i, :)) .^ 2) + H^2;
                r1 = rate(omega0, Ptx * G_user, alpha0, d2_1, sigma2);
                d2_2 = sum(UAV_pos(j, :) .^ 2) + H^2;
                r2 = rate(omega0, relay_power * relay_gain, alpha0, d2_2, sigma2);
                t_tx2 = D_user / r2;
                total_latency = D_user / r1 + t_tx2 + C_user / f_BBU_eff;

                if total_latency <= DT_user
                    success_flags(i) = 1;
                    latency_vec(i) = total_latency;
                end
                % 能耗: 中继发射能耗对被分配任务全计
                relay_energy_uav(j) = relay_energy_uav(j) + relay_power * t_tx2;
                uav_task_count(j) = uav_task_count(j) + 1;
            end
        end
    end

    % ===== 悬停: 有接入用户的 UAV 整时隙驻留 =====
    uav_connected = false(N_UAV, 1);
    for j = 1:N_UAV
        uav_connected(j) = any(Connect == N_RRH + j);
    end
    hover_time = T_slot * double(uav_connected);

    uav_energy = flight_energy + Pho * hover_time + compute_energy_uav + relay_energy_uav;

    % ===== 目标聚合 (筛选层: 各用户贡献乘 w_scale, 分层无偏估计) =====
    served = (success_flags(:) == 1);
    ws = w_scale(:);
    pr = priorities(:);
    lv = latency_vec(:);
    utility = sum(ws(served) .* pr(served));
    latency = sum(ws(served) .* lv(served));
    energy = sum(uav_energy);
    success_rate = sum(served & (ws > 0)) / max(1, sum(ws > 0));

    % ===== 诊断信息 =====
    info = struct();
    info.success_flags = success_flags(:);
    info.served       = served;
    info.Connect      = Connect(:);
    info.off_decision = off_decision(:);
    info.latency_vec  = latency_vec(:);
    info.hover_time   = hover_time;
    info.flight_energy = flight_energy;
    info.hover_energy  = Pho * hover_time;
    info.compute_energy = sum(compute_energy_uav);
    info.relay_energy  = sum(relay_energy_uav);
    info.relay_energy_uav   = relay_energy_uav;
    info.compute_energy_uav = compute_energy_uav;
    info.uav_energy = uav_energy;
    info.uav_task_count = uav_task_count;
    info.uav_connected = uav_connected;
    info.usable = usable;
    info.E_max = E_max;
    info.n_relay   = n_relay;
    info.f_BBU_eff = f_BBU_eff;
    info.energy_violation = sum(uav_energy > E_max + 1e-6);
end


function [utility, latency, energy, success_rate] = evaluateSimplifiedMEC(UAV_pos, User, priorities, params)
% 简化评估链 (仅当任务元数据缺失时的兜底路径, 实验管道不使用)
    N_User = size(User, 1);
    N_UAV = size(UAV_pos, 1);

    utility = 0;
    latency = 0;
    comp_energy = 0;
    success_count = 0;

    B_available = ones(N_UAV, 1) * params.B_total;
    F_available = ones(N_UAV, 1) * params.F_total;

    [sorted_prio, sorted_idx] = sort(priorities, 'descend');

    for i = 1:N_User
        u_idx = sorted_idx(i);
        prio = sorted_prio(i);

        task_D_user = params.D(u_idx);
        task_C_user = params.C(u_idx);

        dists = sqrt(sum((UAV_pos - User(u_idx, :)) .^ 2, 2));
        [min_dist, best_uav] = min(dists);
        min_dist = max(min_dist, 10.0);

        if min_dist <= params.cover_radius
            snr = params.P_tx / (min_dist^2 * params.noise);
            spectral_efficiency = log2(1 + snr);

            max_t_trans = params.max_latency * 0.5;
            max_t_comp = params.max_latency * 0.5;

            req_B = task_D_user / (max_t_trans * spectral_efficiency);
            req_F = task_C_user / max_t_comp;

            if B_available(best_uav) >= req_B && F_available(best_uav) >= req_F
                B_available(best_uav) = B_available(best_uav) - req_B;
                F_available(best_uav) = F_available(best_uav) - req_F;

                utility = utility + prio;
                success_count = success_count + 1;

                t_trans = task_D_user / (req_B * spectral_efficiency);
                t_comp = task_C_user / req_F;
                latency = latency + (t_trans + t_comp);

                comp_energy = comp_energy + params.kappa * req_F^2 * task_C_user;
            end
        end
    end

    depot = getp(params, 'depot', [500, 500]);
    fly_dist = sqrt(sum((UAV_pos - repmat(depot, N_UAV, 1)) .^ 2, 2));
    flight_energy = 2 * params.k_move * sum(fly_dist);

    energy = flight_energy + comp_energy;
    success_rate = success_count / N_User;
end


%% ===== 辅助函数 =====
function r = rate(bw, pt_gain, alpha0, d2, sigma2)
% 香农速率 (b/s): 上行功率 x 天线增益 x 自由空间路损
    r = bw * log2(1 + (pt_gain * alpha0) / (sigma2 * d2));
end

function t = getType(params, name, n)
    if isfield(params, name) && numel(params.(name)) == n
        t = params.(name)(:)';
    else
        t = zeros(1, n);
    end
end

function v = getp(params, name, default)
    if isfield(params, name) && ~isempty(params.(name))
        v = params.(name);
    else
        v = default;
    end
end

function value = getPerUserValue(field_value, idx)
    if isscalar(field_value)
        value = field_value;
    else
        value = field_value(idx);
    end
end
