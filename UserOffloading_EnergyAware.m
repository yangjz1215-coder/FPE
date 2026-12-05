% UserOffloading_EnergyAware.m - 基于任务优先级的卸载决策
% 注意: Connect 中 1..N_RRH 为 RRH 索引, N_RRH+1..N_RRH+N_UAV 为 UAV 索引;
%       N_RRH+N_UAV+1 表示经 BBU 处理 (两跳中继).
%
% 模型 v4 对齐 (与 calcMEC_Objectives 的 Pass B 一一对应):
%   1. 全部物理常量从 params 读取
%   2. 用户上行速率: Ptx x G_user; 中继回传: 标准 UAV 10W x 3dBi / eUAV 5W x 6dBi
%   3. 悬停能耗已由 calcMEC 按整时隙统一计入, 本文件不再用 max(UAV_Time) 近似,
%      预算为 E_remaining = E_max - 往返飞行 - 整时隙悬停
%   4. 每任务的机载计算 / 中继发射能耗必须装进剩余预算, 否则退化为 BBU 路径
function off_decision = UserOffloading_EnergyAware(User, N_User, N_RRH, RRH, RRH_type, UAV, N_UAV, UAV_type, ...
    D, C, priorities, Connect, E_remaining, E_max, params)

    H = 50; omega0 = 0.9e6; alpha0 = 1.42e-4; sigma2 = 3.98e-12;
    Ptx = 0.2; PtxU = 10; PtxEU = 5;
    G_user = 1.0; G_uav = 2.0; G_euav = 3.9811;
    ki = 1e-27; f_eUAV = 2e9;
    N_ERT = 10; N_EUT = 5;

    if nargin >= 15 && ~isempty(params)
        if isfield(params, 'H');       H = params.H;       end
        if isfield(params, 'omega0');  omega0 = params.omega0; end
        if isfield(params, 'alpha0');  alpha0 = params.alpha0; end
        if isfield(params, 'sigma2');  sigma2 = params.sigma2; end
        if isfield(params, 'Ptx');     Ptx = params.Ptx;     end
        if isfield(params, 'PtxU');    PtxU = params.PtxU;   end
        if isfield(params, 'PtxEU');   PtxEU = params.PtxEU; end
        if isfield(params, 'G_user');  G_user = params.G_user; end
        if isfield(params, 'G_uav');   G_uav = params.G_uav;   end
        if isfield(params, 'G_euav');  G_euav = params.G_euav; end
        if isfield(params, 'ki');      ki = params.ki;       end
        if isfield(params, 'f_eUAV');  f_eUAV = params.f_eUAV; end
        if isfield(params, 'N_ERT');   N_ERT = params.N_ERT; end
        if isfield(params, 'N_EUT');   N_EUT = params.N_EUT; end
    end

    Dis_UAVBBU = sqrt(sum(UAV.^2,2) + H^2);

    % UAV -> BBU 回传速率 (EIRP 等效)
    Rate_UAVBBU = zeros(N_UAV, 1);
    for i = 1:N_UAV
        if UAV_type(i) == 1
            Rate_UAVBBU(i) = omega0*log2(1 + alpha0*PtxEU*G_euav/(sigma2*(Dis_UAVBBU(i)^2)));
        else
            Rate_UAVBBU(i) = omega0*log2(1 + alpha0*PtxU*G_uav/(sigma2*(Dis_UAVBBU(i)^2)));
        end
    end

    off_decision = zeros(1, N_User);
    UAV_energy = E_remaining(:)';         % 已扣除往返飞行 + 整时隙悬停

    % DBET 筛选支持: 仅处理采样子集
    if isfield(params, 'screen_idx') && ~isempty(params.screen_idx)
        user_list = params.screen_idx(:)';
    else
        user_list = 1:N_User;
    end
    [~, index] = sort(priorities(user_list), 'descend');
    index = user_list(index);

    for i = 1:numel(index)
        user = index(i);
        if Connect(user) == 0
            continue;
        end

        device_idx = Connect(user);

        if device_idx <= N_RRH
            rrh_idx = device_idx;
            if RRH_type(rrh_idx) == 1 && sum(off_decision == rrh_idx) < N_ERT
                off_decision(user) = rrh_idx;              % eRRH 本地计算
            else
                off_decision(user) = N_RRH + N_UAV + 1;    % RRH 中继到 BBU
            end
            continue;
        end

        uav_idx = device_idx - N_RRH;

        C_user = getTaskValue(C, user);
        D_user = getTaskValue(D, user);

        if UAV_type(uav_idx) == 1
            % eUAV: 本地执行优先
            e_cmp = ki*(f_eUAV^2)*C_user;
            if sum(off_decision == device_idx) < N_EUT && e_cmp <= UAV_energy(uav_idx)
                off_decision(user) = device_idx;
                UAV_energy(uav_idx) = max(0, UAV_energy(uav_idx) - e_cmp);
            else
                e_relay = PtxEU * (D_user / Rate_UAVBBU(uav_idx));
                if e_relay <= UAV_energy(uav_idx)
                    off_decision(user) = N_RRH + N_UAV + 1;
                    UAV_energy(uav_idx) = max(0, UAV_energy(uav_idx) - e_relay);
                end
            end
        else
            % 标准 UAV: 只能中继
            e_relay = PtxU * (D_user / Rate_UAVBBU(uav_idx));
            if e_relay <= UAV_energy(uav_idx)
                off_decision(user) = N_RRH + N_UAV + 1;
                UAV_energy(uav_idx) = max(0, UAV_energy(uav_idx) - e_relay);
            end
        end
        % 预算不足时保持 off_decision = 0 (该用户已接入但无法服务),
        % 由 calcMEC 计入未服务, 并在 validateSolution 中统计 missing_offload.
    end
end

function v = getTaskValue(field_value, idx)
    if isscalar(field_value)
        v = field_value;
    else
        v = field_value(idx);
    end
end
