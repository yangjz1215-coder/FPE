function [best_fit, bestUAV, cg_curve, best_energy, pareto_archive, front_history] = cSA_UAV(N_User, User, N_RRH, RRH, RRH_type, N_UAV, UAV_type, Ub, Lb, params, priorities)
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
    if ~isfield(params, 'RRH_radius'); params.RRH_radius = 120; end
    params.RRH = RRH;

    n_vars = N_UAV * 2;
    Np = pop_size;

    population = zeros(pop_size, n_vars);
    fitness_pop = zeros(pop_size, 1);
    mu = zeros(pop_size, n_vars);
    sigma = ones(pop_size, n_vars);

    E_remaining = params.E_max * ones(N_UAV, 1);
    pareto_archive = struct('UAV_pos', {}, 'Utility', {}, 'Latency', {}, 'Energy', {});
    front_history = struct('gen', {}, 'front', {});
    snapshot_interval = 10;
    if isfield(params, 'snapshot_interval'); snapshot_interval = params.snapshot_interval; end

    % ===== 统一种群初始化 (与 AOA 完全相同: 决策域内均匀随机) =====
    population = Lb(1) + (Ub(1) - Lb(1)) * rand(pop_size, n_vars);
    population(:, 2:2:end) = Lb(2) + (Ub(2) - Lb(2)) * rand(pop_size, N_UAV);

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
    best_energy = inf;

    cg_curve = zeros(1, max_iter);
    cg_curve(1) = max([pareto_archive.Utility]);

    for iter = 1:max_iter
        a = 2 - iter * (2 / max_iter);

        for i = 1:pop_size
            new_pos = population(i, :);
            for j = 1:n_vars
                r1 = 2 * a * rand() - a;
                r2 = 2 * pi * rand();
                r3 = 2 * rand();
                new_pos(j) = new_pos(j) + r1 * sin(r2) * (r3 * bestUAV(j) - population(i, j));
            end

            new_pos = max(Lb(1), min(Ub(1), new_pos));
            uav_pos = reshape(new_pos, N_UAV, 2);
            if ~checkConstraints(uav_pos, params.D_UU, params.D_RU, RRH)
                uav_pos = enforceConstraints(uav_pos, params.D_UU, params.D_RU, RRH);
                new_pos = reshape(uav_pos, 1, N_UAV * 2);
            end

            uav_pos_new = reshape(new_pos, N_UAV, 2);
            [cand_util, cand_lat, cand_nrg, ~] = calcMEC_Objectives(uav_pos_new, User, priorities, params);
            candidate_fit = scalarizeFitness(cand_util, cand_lat, cand_nrg, uav_pos_new, priorities, params);

            if candidate_fit > fitness_pop(i)
                winner = new_pos;
                loser = population(i, :);
                fitness_pop(i) = candidate_fit;
                population(i, :) = new_pos;

                if candidate_fit > best_fit
                    best_fit = candidate_fit;
                    bestUAV = uav_pos_new;
                end
            else
                winner = population(i, :);
                loser = new_pos;
            end

            mu(i, :) = mu(i, :) + (1 / Np) * (winner - loser);
            var_update = sigma(i, :).^2 + mu(i, :).^2 - (mu(i, :) + (1 / Np) * (winner - loser)).^2 ...
                + (1 / Np) * (winner.^2 - loser.^2);
            sigma(i, :) = sqrt(max(var_update, 1e-6));

            pareto_archive = updateParetoArchive3D(pareto_archive, uav_pos_new, cand_util, cand_lat, cand_nrg);
        end

        cg_curve(iter) = max([pareto_archive.Utility]);

        % ===== 前沿快照 (HV 收敛曲线数据源) =====
        if mod(iter, snapshot_interval) == 0 || iter == max_iter
            front_history(end+1) = struct('gen', iter, 'front', archiveToFront(pareto_archive)); %#ok<AGROW>
        end

        if mod(iter, 50) == 0
            fprintf('cSA iter %d/%d, Best fitness: %.4f\n', iter, max_iter, best_fit);
        end
    end

    if ~isempty(pareto_archive) && length(pareto_archive) >= 1
        arch_utils = [pareto_archive.Utility];
        [~, max_u_idx] = max(arch_utils);
        bestUAV = pareto_archive(max_u_idx).UAV_pos;
        best_fit = pareto_archive(max_u_idx).Utility;
        best_energy = pareto_archive(max_u_idx).Energy;
    else
        center_point_rep = repmat([500, 500], N_UAV, 1);
        fly_dist = sqrt(sum((bestUAV - center_point_rep).^2, 2));
        fly_energy = params.k_move * fly_dist;
        E_curr = max(0, params.E_max - fly_energy);
        [best_fit, best_util, ~, best_nrg] = calcFitness(bestUAV, User, priorities, E_curr, params.E_max, params.k_move, 1, ...
            params.subpop_params, N_UAV, params.cover_radius, RRH, 0.5, N_RRH, RRH_type, UAV_type, params);
        best_fit = best_util;
        best_energy = best_nrg;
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

function fr = archiveToFront(pareto_archive)
    n = length(pareto_archive);
    fr = zeros(n, 3);
    for k = 1:n
        fr(k, :) = [pareto_archive(k).Utility, pareto_archive(k).Latency, pareto_archive(k).Energy];
    end
end
