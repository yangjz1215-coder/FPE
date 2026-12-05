function v = validateSolution(UAV_pos, User, priorities, params)
% validateSolution - 最终解可行性核验 (写论文前的一致性检查)
%
% 返回各项约束的违反数量; 全部为 0 才可声称"输出解可行".
% 与 calcMEC_Objectives 使用同一套连接/卸载/能量模型, 不改变任何目标值.

    [~, ~, ~, ~, info] = calcMEC_Objectives(UAV_pos, User, priorities, params);
    N_UAV = size(UAV_pos, 1);
    N_RRH = size(params.RRH, 1);
    N_User = size(User, 1);
    E_max = params.E_max;

    v = struct();
    % 1) 部署边界
    v.out_of_bounds = sum(any(UAV_pos < 0, 2) | any(UAV_pos > 1000, 2));

    % 2) UAV 间最小间距 (容差 1e-6 m, 避免投影后恰好等于阈值的浮点误判)
    tol = 1e-6;
    v.uav_separation = 0;
    for i = 1:N_UAV
        for j = i+1:N_UAV
            if norm(UAV_pos(i,:) - UAV_pos(j,:)) < params.D_UU - tol
                v.uav_separation = v.uav_separation + 1;
            end
        end
    end

    % 3) UAV 与 RRH 最小间距
    v.uav_rrh_separation = 0;
    for i = 1:N_UAV
        for j = 1:N_RRH
            if norm(UAV_pos(i,:) - params.RRH(j,:)) < params.D_RU - tol
                v.uav_rrh_separation = v.uav_rrh_separation + 1;
            end
        end
    end

    % 4) 连接容量
    C = info.Connect(:);
    v.connect_capacity = 0;
    RRH_type = getdef(params, 'RRH_type', zeros(1, N_RRH));
    UAV_type = getdef(params, 'UAV_type', zeros(1, N_UAV));
    for j = 1:N_RRH
        lim = params.N_CR;
        if RRH_type(j) == 1; lim = min(params.N_CR, params.N_ERT); end
        if sum(C == j) > lim; v.connect_capacity = v.connect_capacity + 1; end
    end
    for j = 1:N_UAV
        lim = params.N_CU;
        if UAV_type(j) == 1; lim = min(params.N_CU, params.N_CEU); end
        if sum(C == N_RRH + j) > lim; v.connect_capacity = v.connect_capacity + 1; end
    end

    % 5) 卸载容量 (本地执行数)
    off = info.off_decision(:);
    v.offload_capacity = 0;
    for j = 1:N_RRH
        if sum(off == j) > params.N_ERT; v.offload_capacity = v.offload_capacity + 1; end
    end
    for j = 1:N_UAV
        if sum(off == N_RRH + j) > params.N_EUT; v.offload_capacity = v.offload_capacity + 1; end
    end

    % 6) 已连接必须有卸载决策
    v.missing_offload = sum(C > 0 & off == 0);

    % 7) 电池约束 (逐 UAV)
    v.energy_violation = sum(info.uav_energy(:) > E_max + 1e-6);

    % 8) 时延可行性 (成功标记即已满足 DT, 此处核对无"超时但被标记成功")
    v.latency_violation = sum(info.served(:) & info.latency_vec(:) > ...
        reshape(getPerUserDT(params, N_User), [], 1) + 1e-9);

    v.total = v.out_of_bounds + v.uav_separation + v.uav_rrh_separation + ...
        v.connect_capacity + v.offload_capacity + v.missing_offload + ...
        v.energy_violation + v.latency_violation;
end


function DT = getPerUserDT(params, N_User)
    if isscalar(params.DT)
        DT = params.DT * ones(N_User, 1);
    else
        DT = params.DT(:);
    end
end


function v = getdef(s, f, d)
    if isfield(s, f) && ~isempty(s.(f)); v = s.(f); else; v = d; end
end
