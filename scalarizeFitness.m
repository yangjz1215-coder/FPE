function fit = scalarizeFitness(util, lat, nrg, uav_pos, priorities, params)
% scalarizeFitness - 标量适应度 (与 calcFitness 的 G1 权重口径一致)
%
% 目的: 让基线算法只调用一次 calcMEC_Objectives, 从同一次评估结果同时得到
%       归档目标值与标量适应度, 消除旧版 calcFitness + calcMEC 的重复评估
%       (旧版每个候选评估两次, 评估预算与 runtime 不具可比性).
    N_UAV = size(uav_pos, 1);
    N_User = numel(priorities);

    max_utility = sum(priorities);
    max_latency = N_User * params.max_latency;
    if isfield(params, 'energy_norm_max') && params.energy_norm_max > 0
        max_energy = params.energy_norm_max;
    else
        max_energy = params.E_max * N_UAV;
    end

    w = [0.75, 0.12, 0.13];    % G1: utility 侧重 (与 calcFitness 默认一致)
    if isfield(params, 'test_weights')
        w = params.test_weights(1, :);
    end

    nu = min(1, max(0, util / max_utility));
    nl = min(1, max(0, lat / max_latency));
    ne = min(1, max(0, nrg / max_energy));
    base_fit = w(1) * nu + w(2) * (1 - nl) + w(3) * (1 - ne);

    % 防扎堆惩罚 + 分散探索奖励 (与 calcFitness 一致, 不额外评估目标函数)
    dispersion = 0;
    penalty = 0;
    if N_UAV > 1 && isfield(params, 'D_UU')
        min_distances = zeros(N_UAV, 1);
        for i = 1:N_UAV
            dists = sqrt(sum((uav_pos - repmat(uav_pos(i, :), N_UAV, 1)) .^ 2, 2));
            dists(i) = Inf;
            min_distances(i) = min(dists);
            for j = i+1:N_UAV
                dij = norm(uav_pos(i, :) - uav_pos(j, :));
                if dij < params.D_UU
                    penalty = penalty + 5.0 * ((params.D_UU - dij) / params.D_UU) ^ 2;
                end
            end
        end
        dispersion = min(1, mean(min_distances) / (params.D_UU * 2));
    end
    fit = max(0, base_fit + 0.05 * dispersion - penalty);
end
