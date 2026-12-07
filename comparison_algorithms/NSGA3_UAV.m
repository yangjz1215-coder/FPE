function [best_fit, bestUAV, cg_curve, best_energy, pareto_archive, front_history] = NSGA3_UAV(N_User, User, N_RRH, RRH, RRH_type, N_UAV, UAV_type, Ub, Lb, params, priorities)
% NSGA3_UAV - NSGA-III baseline for the UAV-MEC deployment problem.
%
% Reference: K. Deb and H. Jain, An evolutionary many-objective optimization
% algorithm using reference-point based non-dominated sorting approach, Part I,
% IEEE Transactions on Evolutionary Computation, 2014, 18(4): 577-601.
%
% Protocol (identical to the other baselines):
%   population 120, 300 generations, 36,120 objective evaluations,
%   SBX (pc=0.9, eta_c=20) + polynomial mutation (pm=1/n_vars, eta_m=20),
%   same clip-and-repair constraint handling, same seed from run_single.
%   Das-Dennis reference points with 3 objectives and p=14 (120 points).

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
    n_obj = 3;

    pc = 0.9;
    pm = 1.0 / n_vars;
    eta_c = 20;
    eta_m = 20;

    % ===== Das-Dennis reference points (M=3, p=14 -> 120 points) =====
    Z = dasDennis3(pop_size);

    % ===== Initial population: uniform random over the decision domain =====
    population = Lb(1) + (Ub(1) - Lb(1)) * rand(pop_size, n_vars);
    population(:, 2:2:end) = Lb(2) + (Ub(2) - Lb(2)) * rand(pop_size, N_UAV);

    pareto_archive = struct('UAV_pos', {}, 'Utility', {}, 'Latency', {}, 'Energy', {});
    front_history = struct('gen', {}, 'front', {});
    snapshot_interval = 10;
    if isfield(params, 'snapshot_interval'); snapshot_interval = params.snapshot_interval; end

    objectives = zeros(pop_size, n_obj);
    for i = 1:pop_size
        uav_pos = reshape(population(i, :), N_UAV, 2);
        if ~checkConstraints(uav_pos, params.D_UU, params.D_RU, RRH)
            uav_pos = enforceConstraints(uav_pos, params.D_UU, params.D_RU, RRH);
            population(i, :) = reshape(uav_pos, 1, N_UAV * 2);
        end
        population(i, :) = max(0, min(1000, population(i, :)));

        [util, lat, nrg, ~] = calcMEC_Objectives(uav_pos, User, priorities, params);
        objectives(i, 1) = -util;
        objectives(i, 2) = lat;
        objectives(i, 3) = nrg;

        pareto_archive = updateParetoArchive3D(pareto_archive, uav_pos, util, lat, nrg);
    end

    cg_curve = zeros(1, max_iter);
    best_util_so_far = -inf;
    bestUAV = zeros(N_UAV, 2);
    best_energy = inf;

    for i = 1:pop_size
        if -objectives(i, 1) > best_util_so_far
            best_util_so_far = -objectives(i, 1);
            bestUAV = reshape(population(i, :), N_UAV, 2);
            best_energy = objectives(i, 3);
        end
    end
    cg_curve(1) = best_util_so_far;

    for iter = 1:max_iter
        % ===== Mating: random pairing, as in the unconstrained NSGA-III =====
        offspring = zeros(pop_size, n_vars);
        for i = 1:2:pop_size
            p1 = population(randi(pop_size), :);
            p2 = population(randi(pop_size), :);

            if rand() < pc
                [child1, child2] = sbxCrossover(p1, p2, Lb, Ub, eta_c);
            else
                child1 = p1;
                child2 = p2;
            end

            child1 = polynomialMutation(child1, Lb, Ub, pm, eta_m);
            child2 = polynomialMutation(child2, Lb, Ub, pm, eta_m);

            offspring(i, :) = child1;
            if i + 1 <= pop_size
                offspring(i + 1, :) = child2;
            end
        end

        % ===== Repair and clip =====
        for i = 1:pop_size
            uav_pos = reshape(offspring(i, :), N_UAV, 2);
            if ~checkConstraints(uav_pos, params.D_UU, params.D_RU, RRH)
                uav_pos = enforceConstraints(uav_pos, params.D_UU, params.D_RU, RRH);
                offspring(i, :) = reshape(uav_pos, 1, N_UAV * 2);
            end
            offspring(i, :) = max(0, min(1000, offspring(i, :)));
        end

        % ===== Evaluate offspring and update archive =====
        off_obj = zeros(pop_size, n_obj);
        for i = 1:pop_size
            uav_pos = reshape(offspring(i, :), N_UAV, 2);
            [util, lat, nrg, ~] = calcMEC_Objectives(uav_pos, User, priorities, params);
            off_obj(i, 1) = -util;
            off_obj(i, 2) = lat;
            off_obj(i, 3) = nrg;

            pareto_archive = updateParetoArchive3D(pareto_archive, uav_pos, util, lat, nrg);

            if util > best_util_so_far
                best_util_so_far = util;
                bestUAV = uav_pos;
                best_energy = nrg;
            end
        end

        % ===== NSGA-III environmental selection =====
        [population, objectives] = nsga3Selection([population; offspring], ...
            [objectives; off_obj], pop_size, Z);

        cg_curve(iter) = best_util_so_far;

        if mod(iter, snapshot_interval) == 0 || iter == max_iter
            front_history(end+1) = struct('gen', iter, 'front', archiveToFront(pareto_archive)); %#ok<AGROW>
        end

        if mod(iter, 50) == 0
            fprintf('NSGA-III iter %d/%d, Best utility: %.2f, Archive size: %d\n', ...
                iter, max_iter, best_util_so_far, length(pareto_archive));
        end
    end

    if ~isempty(pareto_archive)
        arch_utils = [pareto_archive.Utility];
        [best_fit, max_u_idx] = max(arch_utils);
        bestUAV = pareto_archive(max_u_idx).UAV_pos;
        best_energy = pareto_archive(max_u_idx).Energy;
    else
        best_fit = best_util_so_far;
    end
end


function Z = dasDennis3(pop_size)
% dasDennis3 - Das-Dennis reference points for three objectives.
% p=14 gives exactly C(16,2)=120 points; if the population differs, the
% closest p is used so that the reference set stays close to pop_size.

    if pop_size == 120
        p = 14;
    else
        p = max(2, round((sqrt(8 * pop_size + 9) - 3) / 2));
    end

    Z = zeros((p + 1) * (p + 2) / 2, 3);
    k = 0;
    for i = 0:p
        for j = 0:(p - i)
            k = k + 1;
            Z(k, :) = [i, j, p - i - j] / p;
        end
    end
end


function [new_pop, new_obj] = nsga3Selection(combined_pop, combined_obj, pop_size, Z)
% nsga3Selection - non-dominated sorting followed by reference-point selection.

    [fronts, rank] = fastNonDominatedSort(combined_obj);
    rank = rank(:);

    % Critical front: cumulative size reaches pop_size.
    cum = 0;
    max_f = numel(fronts);
    for f = 1:numel(fronts)
        if cum + numel(fronts{f}) >= pop_size
            max_f = f;
            break;
        end
        cum = cum + numel(fronts{f});
    end

    Next = rank < max_f;
    Last = find(rank == max_f);
    K = pop_size - sum(Next);

    if K > 0 && ~isempty(Last)
        choose = lastSelection(combined_obj(Next, :), combined_obj(Last, :), K, Z);
        Next(Last(choose)) = true;
    end

    new_pop = combined_pop(Next, :);
    new_obj = combined_obj(Next, :);
end


function Choose = lastSelection(PopObj1, PopObj2, K, Z)
% lastSelection - select K solutions from the critical front by reference points.

    PopObj = [PopObj1; PopObj2];
    Zmin = min(PopObj, [], 1);
    PopObj = PopObj - repmat(Zmin, size(PopObj, 1), 1);

    [N, M] = size(PopObj);
    N1 = size(PopObj1, 1);
    N2 = size(PopObj2, 1);
    NZ = size(Z, 1);

    % Normalization by extreme points.
    Extreme = zeros(1, M);
    w = zeros(M) + 1e-6 + eye(M);
    for i = 1:M
        [~, Extreme(i)] = min(max(PopObj ./ repmat(w(i, :), N, 1), [], 2));
    end
    H = PopObj(Extreme, :);
    if rcond(H) < 1e-12
        Hyperplane = pinv(H) * ones(M, 1);
    else
        Hyperplane = H \ ones(M, 1);
    end
    a = 1 ./ Hyperplane;
    if any(isnan(a)) || any(~isfinite(a)) || any(abs(a) > 1e6)
        a = max(PopObj, [], 1)';
    end
    amax = max(PopObj, [], 1)';
    bad = a <= 0;
    a(bad) = amax(bad);
    PopObj = PopObj ./ repmat(a', N, 1);

    % Associate each solution with its nearest reference line.
    Xn = PopObj ./ max(sqrt(sum(PopObj .^ 2, 2)), 1e-12);
    Zn = Z ./ max(sqrt(sum(Z .^ 2, 2)), 1e-12);
    Cosine = Xn * Zn';
    Distance = repmat(sqrt(sum(PopObj .^ 2, 2)), 1, NZ) .* sqrt(max(0, 1 - Cosine .^ 2));
    [~, pi] = min(Distance, [], 2);
    pi = pi(:)';

    % Niche count of the already selected fronts.
    rho = zeros(1, NZ);
    for j = 1:N1
        rho(pi(j)) = rho(pi(j)) + 1;
    end

    Choose = false(1, N2);
    Zchoose = true(1, NZ);
    while sum(Choose) < K
        Temp = find(Zchoose);
        if isempty(Temp)
            I = find(~Choose);
            [~, s] = min(min(Distance(N1 + I, :), [], 2));
            Choose(I(s)) = true;
            continue;
        end
        Jmin = find(rho(Temp) == min(rho(Temp)));
        j = Temp(Jmin(randi(length(Jmin))));
        I = find(~Choose & pi(N1 + 1:end) == j);
        if ~isempty(I)
            if rho(j) == 0
                [~, s] = min(Distance(N1 + I, j));
            else
                s = randi(length(I));
            end
            Choose(I(s)) = true;
            rho(j) = rho(j) + 1;
        else
            Zchoose(j) = false;
        end
    end
end


function [fronts, rank] = fastNonDominatedSort(objectives)
    n = size(objectives, 1);
    dominated_count = zeros(n, 1);
    dominates_list = cell(n, 1);

    for i = 1:n
        for j = i+1:n
            if all(objectives(i, :) <= objectives(j, :)) && any(objectives(i, :) < objectives(j, :))
                dominates_list{i} = [dominates_list{i}, j];
                dominated_count(j) = dominated_count(j) + 1;
            elseif all(objectives(j, :) <= objectives(i, :)) && any(objectives(j, :) < objectives(i, :))
                dominates_list{j} = [dominates_list{j}, i];
                dominated_count(i) = dominated_count(i) + 1;
            end
        end
    end

    fronts = {};
    current_front = find(dominated_count == 0)';
    rank = zeros(n, 1);

    while ~isempty(current_front)
        fronts{end+1} = current_front; %#ok<AGROW>
        rank(current_front) = length(fronts);
        next_front = [];
        for i = current_front
            for j = dominates_list{i}
                dominated_count(j) = dominated_count(j) - 1;
                if dominated_count(j) == 0
                    next_front = [next_front, j]; %#ok<AGROW>
                end
            end
        end
        current_front = next_front;
    end
end


function [child1, child2] = sbxCrossover(parent1, parent2, Lb, Ub, eta_c)
    n = length(parent1);
    child1 = zeros(1, n);
    child2 = zeros(1, n);

    for i = 1:n
        if rand() <= 0.5
            if abs(parent2(i) - parent1(i)) > 1e-14
                if parent1(i) < parent2(i)
                    y1 = parent1(i);
                    y2 = parent2(i);
                else
                    y1 = parent2(i);
                    y2 = parent1(i);
                end

                yl = Lb(mod(i-1, 2) + 1);
                yu = Ub(mod(i-1, 2) + 1);

                beta = 1.0 + (2.0 * (y1 - yl) / max(y2 - y1, 1e-14));
                alpha = 2.0 - beta^(-(eta_c + 1.0));
                u = rand();
                if u <= 1.0 / alpha
                    betaq = (u * alpha)^(1.0 / (eta_c + 1.0));
                else
                    betaq = (1.0 / (2.0 - u * alpha))^(1.0 / (eta_c + 1.0));
                end
                c1 = 0.5 * ((y1 + y2) - betaq * (y2 - y1));

                beta = 1.0 + (2.0 * (yu - y2) / max(y2 - y1, 1e-14));
                alpha = 2.0 - beta^(-(eta_c + 1.0));
                u = rand();
                if u <= 1.0 / alpha
                    betaq = (u * alpha)^(1.0 / (eta_c + 1.0));
                else
                    betaq = (1.0 / (2.0 - u * alpha))^(1.0 / (eta_c + 1.0));
                end
                c2 = 0.5 * ((y1 + y2) + betaq * (y2 - y1));

                c1 = max(yl, min(yu, c1));
                c2 = max(yl, min(yu, c2));

                if rand() <= 0.5
                    child1(i) = c2;
                    child2(i) = c1;
                else
                    child1(i) = c1;
                    child2(i) = c2;
                end
            else
                child1(i) = parent1(i);
                child2(i) = parent2(i);
            end
        else
            child1(i) = parent1(i);
            child2(i) = parent2(i);
        end
    end
end


function child = polynomialMutation(parent, Lb, Ub, pm, eta_m)
    n = length(parent);
    child = parent;

    for i = 1:n
        if rand() < pm
            y = parent(i);
            yl = Lb(mod(i-1, 2) + 1);
            yu = Ub(mod(i-1, 2) + 1);

            delta1 = (y - yl) / max(yu - yl, 1e-14);
            delta2 = (yu - y) / max(yu - yl, 1e-14);

            u = rand();
            if u <= 0.5
                xy = 1.0 - delta1;
                val = 2.0 * u + (1.0 - 2.0 * u) * xy^(eta_m + 1.0);
                deltaq = val^(1.0 / (eta_m + 1.0)) - 1.0;
            else
                xy = 1.0 - delta2;
                val = 2.0 * (1.0 - u) + 2.0 * (u - 0.5) * xy^(eta_m + 1.0);
                deltaq = 1.0 - val^(1.0 / (eta_m + 1.0));
            end

            y = y + deltaq * (yu - yl);
            child(i) = max(yl, min(yu, y));
        end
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
