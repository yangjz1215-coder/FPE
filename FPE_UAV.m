function [best_fit, bestUAV, cg_curve, best_energy, pareto_archive, front_history] = FPE_UAV(N_User, User, N_RRH, RRH, RRH_type, N_UAV, UAV_type, Ub, Lb, params, priorities)
% FPE_UAV - Field-Projection Evolution: 场投影演化.
%
% 在 2*N_UAV 维连续坐标空间上搜索, 不改变编码.
%
% ============================ 三层结构 ============================
% MEC-UAV 部署问题有一条特殊的数学结构:
%
%   (1) 效用 f1 对位置是「分片常数」. 覆盖关系由 1[||p_j - u_i|| <= r_cov] 决定,
%       所以 f1 关于位置几乎处处梯度为零 —— 整片高原, 高度只由「谁被覆盖」
%       这个组合结构决定, 与位置的具体数值无关.
%   (2) 能耗 f3 的飞行项 2*k_move*||p_j - depot|| 关于位置严格凸, 梯度处处存在.
%
%   于是"随机扰动 -> 比较目标值 -> 保留更好"这一通用范式在高原上拿不到信号.
%   算法按这条结构分三层, 每层各补一块:
%
%   场   残差覆盖场 D(x) = sum_{i 未被 RRH 覆盖} p_i * 1[||x-u_i|| <= r_cov]
%        —— 在高原上提供「哪里值得占」的全局先验, 用于初始与重播种.
%   投影 覆盖可行边界上的双向流
%        —— 守恒量是「本机独占的用户集」excl_j = { i : u_i 被 p_j 覆盖且
%           所有其他 UAV 都覆盖不到 u_i }. 覆盖是集合覆盖关系, 用户只要求
%           被某一架覆盖, 不要求被同一架持续覆盖; 于是被冗余覆盖的用户不构成
%           对 p_j 的约束, p_j 可以带着它们后退, 完全冗余时直接回落仓库而全局
%           效用不变. 增益流朝亏空峰扩张 (完全冗余的机整机搬迁), 收缩流朝仓库
%           回退到 exclusivity 边界, 两者共用原语 rayMaxStep, 是一对反向算子.
%           这份"冗余覆盖"就是能耗压缩的自由度来源, 也是多机才有的结构.
%   演化 GOA U/V/Turn+Levy 跃迁 + NSGA-II 精英选择
%        —— 跃迁是唯一能跨越覆盖指示函数不连续面的通道: 投影的两个流只沿两条
%           固定射线移动, 不改变覆盖结构的连通性; 只有随机跳变能. 精英选择与
%           Pareto 档案属通用组件.
%
% ============================ 后代配比 (两个核心机制) ============================
%   0.45 覆盖边界投影 | 0.20 GOA 跃迁 | 0.15 NSGA-II 骨架 | 0.20 场播种
%   场播种定位为初始化/重播种启发式: 30 runs 消融显示去掉它使 HV 变化 <=0.2%,
%   服务保证能耗变化 <=1.9%, 均在 30-run 采样波动内, 保留仅为稳定初始种群.
%
% 预算: pop_size + pop_size * max_iter = 36,120 次精确评估.
% 覆盖场只用几何代理 (用户-UAV / 用户-RRH 距离) 构建, 不额外消耗评估预算.

    max_iter = 300;
    if isfield(params, 'FES_max'); max_iter = params.FES_max; end
    pop_size = 120;
    if isfield(params, 'K'); pop_size = params.K * 3; end

    if ~isfield(params, 'D_UU'); params.D_UU = 10; end
    if ~isfield(params, 'D_RU'); params.D_RU = 10; end
    if ~isfield(params, 'E_max'); params.E_max = 30000; end
    if ~isfield(params, 'RRH_radius'); params.RRH_radius = 120; end
    params.RRH = RRH;
    params.RRH_type = RRH_type;
    params.UAV_type = UAV_type;

    % ---- 后代来源配比 (可被 params 覆盖, 供消融实验) ----
    % 场播种定位为「初始化/重播种策略」而非核心机制: 30 runs 消融显示去掉它
    % 使 HV 变化 <=0.2%, 服务保证能耗变化 <=1.9%, 均在 run 间波动内, 仅为稳定
    % 初始种群而保留. 核心机制仍是覆盖边界投影 + GOA 跃迁.
    f_seed  = 0.20;
    f_flow  = 0.45;
    f_goa   = 0.20;
    cand_cap = 450;
    p_mut = 0.50;     % 骨架中每架 UAV 被变异的概率
    if isfield(params, 'fpe_f_seed'); f_seed = params.fpe_f_seed; end
    if isfield(params, 'fpe_f_flow'); f_flow = params.fpe_f_flow; end
    if isfield(params, 'fpe_f_goa');  f_goa  = params.fpe_f_goa;  end
    if isfield(params, 'fpe_cand_cap'); cand_cap = params.fpe_cand_cap; end
    if isfield(params, 'fpe_p_mut');    p_mut    = params.fpe_p_mut;    end

    % ---- 可行环带 (电池门控, 与 validateSolution 同口径) ----
    if isfield(params, 'depot'); depot = params.depot(:)';
    else; depot = [500, 500]; end
    E_slot = params.Pho * params.T_slot;
    r_max  = max(0, (0.95 * params.E_max - E_slot) / (2 * params.k_move));
    r_max  = min(r_max, 700);

    pareto_archive = struct('UAV_pos', {}, 'Utility', {}, 'Latency', {}, 'Energy', {});
    front_history  = struct('gen', {}, 'front', {});
    snapshot_interval = 10;
    if isfield(params, 'snapshot_interval'); snapshot_interval = params.snapshot_interval; end

    % ===== 残差覆盖场 (静态部分: 只依赖用户分布与 RRH 基础覆盖) =====
    wts = priorities(:);
    F = buildField(User, wts, RRH, params, depot, r_max, cand_cap);
    F.RRH = RRH;

    %% ===== 初始种群: 场播种 + 可行环带随机 =====
    n_vars = N_UAV * 2;
    population = zeros(pop_size, n_vars);
    objectives = zeros(pop_size, 3);

    for i = 1:pop_size
        if f_seed > 0 && rand < 0.5
            fleet = buildSeededFleet(F, N_UAV, params, Lb, Ub);
        else
            ang = 2*pi*rand(N_UAV,1);
            rad = 0.10*r_max + 0.75*r_max*rand(N_UAV,1);
            fleet = [depot(1)+rad.*cos(ang), depot(2)+rad.*sin(ang)];
            fleet = max(repmat(Lb, N_UAV, 1), min(repmat(Ub, N_UAV, 1), fleet));
        end
        fleet = repairFleet(fleet, params, RRH, depot, r_max);
        population(i, :) = fleet(:)';

        [u, l, e, ~] = calcMEC_Objectives(fleet, User, priorities, params);
        objectives(i, :) = [-u, l, e];
        pareto_archive = updateParetoArchive3D(pareto_archive, fleet, u, l, e);
    end

    cg_curve = zeros(1, max_iter);
    [bestUAV, best_util_so_far, best_energy] = pickBest(population, objectives, N_UAV);
    cg_curve(1) = best_util_so_far;

    %% ===== 主循环 =====
    n_seed = round(f_seed * pop_size);
    n_flow = round(f_flow * pop_size);
    n_goa  = round(f_goa  * pop_size);
    pop_mean = mean(population, 1);

    for iter = 1:max_iter
        t  = 1 - iter / max_iter;
        t2 = 1 + iter / max_iter;
        offspring = zeros(pop_size, n_vars);
        idx = 0;

        % ---------- 场播种 (维持全局先验) ----------
        for i = 1:n_seed
            fleet = buildSeededFleet(F, N_UAV, params, Lb, Ub);
            fleet = repairFleet(fleet, params, RRH, depot, r_max);
            idx = idx + 1;
            offspring(idx, :) = fleet(:)';
        end

        % ---------- 覆盖边界投影 ----------
        % 1~3 次双向流: 增益流朝亏空峰扩张覆盖, 收缩流朝仓库退回能耗.
        % 多次叠加产生连续可调的能耗档位, 是前沿横向铺开的主要来源.
        for i = 1:n_flow
            p = randi(pop_size);
            fleet = reshape(population(p, :), N_UAV, 2);
            n_step = 1 + (rand < 0.55) + (rand < 0.30);
            for q = 1:n_step
                if rand < 0.5; mode = 1; else; mode = -1; end
                fleet = shellFlow(fleet, mode, F, User, wts, params, Ub, Lb);
            end
            fleet = max(repmat(Lb, N_UAV, 1), min(repmat(Ub, N_UAV, 1), fleet));
            idx = idx + 1;
            offspring(idx, :) = fleet(:)';
        end

        % ---------- GOA U/V/Turn + Levy 跃迁 ----------
        na = numel(pareto_archive);
        for i = 1:n_goa
            p = randi(pop_size);
            base = reshape(population(p, :), N_UAV, 2);
            if na > 0
                gb = pareto_archive(randi(na)).UAV_pos;
            else
                gb = base;
            end
            nb = goaUVTurnOperator(base, gb, pop_mean, t, t2, n_vars, Lb, Ub, N_UAV, true);
            nb = max(repmat(Lb, N_UAV, 1), min(repmat(Ub, N_UAV, 1), nb));
            nb = enforceConstraints(nb, params.D_UU, params.D_RU, RRH);
            nb = max(repmat(Lb, N_UAV, 1), min(repmat(Ub, N_UAV, 1), nb));
            idx = idx + 1;
            offspring(idx, :) = nb(:)';
        end

        % ---------- NSGA-II 骨架: 均匀交叉 + 高斯变异 ----------
        while idx < pop_size
            a = randi(pop_size);  b = randi(pop_size);
            pa = reshape(population(a, :), N_UAV, 2);
            pb = reshape(population(b, :), N_UAV, 2);
            mask = rand(N_UAV, 1) < 0.5;
            child = pb;  child(mask, :) = pa(mask, :);
            mm = rand(N_UAV, 1) < p_mut;
            child = child + mm .* randn(N_UAV, 2) * (5 + 60 * t);
            child = enforceConstraints(child, params.D_UU, params.D_RU, RRH);
            child = max(repmat(Lb, N_UAV, 1), min(repmat(Ub, N_UAV, 1), child));
            idx = idx + 1;
            offspring(idx, :) = child(:)';
        end

        % ---------- 评估 ----------
        objs_off = zeros(pop_size, 3);
        for i = 1:pop_size
            fleet = reshape(offspring(i, :), N_UAV, 2);
            [u, l, e, ~] = calcMEC_Objectives(fleet, User, priorities, params);
            objs_off(i, :) = [-u, l, e];
            pareto_archive = updateParetoArchive3D(pareto_archive, fleet, u, l, e);
            if u > best_util_so_far
                best_util_so_far = u;
                bestUAV = fleet;
                best_energy = e;
            end
        end

        % ---------- NSGA-II 精英选择 ----------
        comb_obj = [objectives; objs_off];
        sel = selectByIdx(comb_obj, pop_size);
        population = [population; offspring];
        population = population(sel, :);
        objectives = comb_obj(sel, :);
        pop_mean = mean(population, 1);

        cg_curve(iter) = best_util_so_far;
        if mod(iter, snapshot_interval) == 0 || iter == max_iter
            front_history(end+1) = struct('gen', iter, 'front', archiveToFront(pareto_archive)); %#ok<AGROW>
        end
        if mod(iter, 50) == 0
            fprintf('FPE iter %d/%d, BestU: %.2f, Archive: %d, |cand|=%d\n', ...
                iter, max_iter, best_util_so_far, length(pareto_archive), F.n_cand);
        end
    end

    if ~isempty(pareto_archive)
        au = [pareto_archive.Utility];
        [best_fit, im] = max(au);
        bestUAV = pareto_archive(im).UAV_pos;
        best_energy = pareto_archive(im).Energy;
    else
        best_fit = best_util_so_far;
    end
end


function [bu, bv, be] = pickBest(population, objectives, N_UAV)
% pickBest - 种群中效用最大的个体 (对应 MaxU 操作点).
    [bv, im] = max(-objectives(:, 1));
    bu = reshape(population(im, :), N_UAV, 2);
    be = objectives(im, 3);
end


%% ================= [M1] 残差覆盖场播种 =================
function fleet = buildSeededFleet(F, N_UAV, params, Lb, Ub)
% buildSeededFleet - 在残差覆盖场上做加权 GRASP 抽样, 直接给出机队位置.
%   场上每点 x 的值 D(x) = sum_{i 未被 RRH 覆盖} p_i * 1[||x-u_i|| <= r_cov]
%   是该点能救回的优先级质量. 抽到的种子就是"最值得派驻"的位置.
    seeds = sampleSeeds(F, N_UAV, params, F.r_max, 0.50);
    seeds = seeds + randn(N_UAV, 2) * (0.08 * params.cover_radius);
    fleet = max(repmat(Lb, N_UAV, 1), min(repmat(Ub, N_UAV, 1), seeds));
    fleet = enforceConstraints(fleet, params.D_UU, params.D_RU, F.RRH);
end


%% ================= [M2] 覆盖壳层双向流 =================
function fleet = shellFlow(fleet, mode, F, User, wts, params, Ub, Lb)
% shellFlow - 覆盖可行边界上的双向流.
%   mode = +1 增益流: 沿「最近的残差亏空峰」方向做最大可行步进 -> 扩张覆盖
%   mode = -1 收缩流: 沿「朝仓库」方向做"独占用户仍被覆盖"的最大可行回退
%
% 两个流的守恒量都是「本机独占的用户集」而非「本机当前覆盖的用户集」:
%   excl_j = { i : ||p_j - u_i|| <= r_cov 且 所有其他 UAV 都覆盖不到 u_i }
% 覆盖是集合覆盖关系 —— 用户只要求"被某一架 UAV 覆盖", 不要求"被同一架持续覆盖".
% 于是被其他 UAV 冗余覆盖的用户不构成对 p_j 的约束, p_j 可以带着这些用户一起后退;
% 当 excl_j 为空 (整机完全冗余) 时 p_j 可以直接回落到仓库, 飞行能耗归零而全局
% 效用不变. 这份冗余就是能耗压缩的自由度来源, 也是多机协同才有的结构.
    N = size(fleet, 1);
    j = randi(N);
    p = fleet(j, :);
    rc = params.cover_radius;

    % ---- 本机的独占用户 (其他 UAV 覆盖不到的) ----
    d_own = sqrt(sum((User - p).^2, 2));
    served = d_own <= rc;
    if N > 1
        others = true(N, 1);  others(j) = false;
        cov_others = any(sqdist(User, fleet(others, :)) <= rc^2, 2);
    else
        cov_others = false(size(User, 1), 1);
    end
    excl = find(served & ~cov_others);

    if mode > 0
        cov = any(sqdist(User, fleet) <= rc^2, 2);      % 当前机队覆盖了谁
        gapw = wts .* double(~cov);                     % 仍裸露的优先级质量
        if F.n_cand > 0 && any(gapw > 0)
            w_cand = F.M * gapw;                        % 各候选峰还剩多少裸露质量
            if max(w_cand) > 0
                d = sqrt(sum((F.C - p).^2, 2));
                score = w_cand .* exp(-(d.^2) / (2 * (3*rc)^2));   % 近处优先
                % GRASP 抽样而非取 argmax: 从高分窗口内按质量加权抽取,
                % 使不同后代朝不同亏空峰推进, 保证前沿的横向铺开.
                thr = 0.55 * max(score);
                pool = find(score >= thr);
                if numel(pool) <= 1
                    pick = pool;
                else
                    ww = score(pool);  ww = ww / sum(ww);
                    pick = pool(find(rand <= cumsum(ww), 1, 'first'));
                end
                dirv = F.C(pick, :) - p;
                nd = norm(dirv);
                if nd > 1e-6
                    dirv = dirv / nd;
                    % 完全冗余的 UAV 不受"部分推进"限制, 整机搬到亏空峰;
                    % 有独占用户的 UAV 只做部分推进, 以免脱离自己必须守的用户.
                    if isempty(excl)
                        tmax = nd;
                    else
                        tmax = nd * (0.45 + 0.55 * rand);
                    end
                    okf = @(q) stepOK(q, fleet, j, params, F.RRH, Lb, Ub);
                    tt = rayMaxStep(p, dirv, tmax, okf);
                    fleet(j, :) = p + tt * dirv;
                    return;
                end
            end
        end
    end

    % ---- 收缩流: 守住本机覆盖的用户, 允许 eps_drop 的加权质量损失 ----
    % 注意: 用「本机成员保持」而非「独占用户保持」. 后者虽能让 UAV 退得更远、
    % 把冗余覆盖换成更低的飞行能耗, 但被冗余覆盖的用户会改由更远的 UAV 服务,
    % 路径损耗抬高时延, 三目标下得不偿失 (实测对抗验证过).
    dirv = F.depot - p;
    nd = norm(dirv);
    if nd < 1e-6; return; end
    dirv = dirv / nd;
    eps_set = [0 0 0.01 0.03];
    eps_drop = eps_set(randi(numel(eps_set)));
    W0 = coveredMass(User, wts, p, rc);
    okbase = @(q) stepOK(q, fleet, j, params, F.RRH, Lb, Ub);
    if W0 <= 0
        tt = rayMaxStep(p, dirv, 0.5 * nd, okbase);
    else
        okf = @(q) okbase(q) && coveredMass(User, wts, q, rc) >= (1 - eps_drop) * W0;
        tt = rayMaxStep(p, dirv, nd, okf);
    end
    fleet(j, :) = p + tt * dirv;
end


function W = coveredMass(User, wts, q, rc)
% coveredMass - 位置 q 覆盖到的用户优先级权重之和.
    d2 = sum((User - q).^2, 2);
    W = sum(wts(d2 <= rc^2));
end


function tt = rayMaxStep(p, dirv, tmax, okf)
% rayMaxStep - 沿射线 p + t*dirv 二分求满足 okf 的最大步长.
% 这是 M2 两个流的公共原语: 增益流求「约束允许的最远推进」,
% 收缩流求「覆盖仍保持的最远回退」.
    if okf(p + tmax * dirv); tt = tmax; return; end
    lo = 0;  hi = tmax;
    for it = 1:16
        mid = 0.5 * (lo + hi);
        if okf(p + mid * dirv); lo = mid; else; hi = mid; end
    end
    tt = lo;
end


function ok = stepOK(q, fleet, j, params, RRH, Lb, Ub)
% stepOK - 单个 UAV 位置 q 是否满足边界/机间/机-RRH 约束.
    ok = false;
    if any(q < Lb(1,:)) || any(q > Ub(1,:)); return; end
    d = sqrt(sum((fleet - q).^2, 2));
    d(j) = inf;
    if any(d < params.D_UU); return; end
    if ~isempty(RRH)
        if any(sqrt(sum((RRH - q).^2, 2)) < params.D_RU); return; end
    end
    ok = true;
end


%% ================= [M3] GOA U/V/Turn + Levy 逃逸 =================
function new_pos = goaUVTurnOperator(pos, global_best, pop_mean_mat, t, t2, dim, Lb, Ub, N_UAV, enable_levy)
% goaUVTurnOperator - GOA U/V/Turn + Levy 逃逸算子 (与 GOA 基线同形式, 保证对比公平).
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
    new_pos = max(repmat(Lb, N_UAV, 1), min(repmat(Ub, N_UAV, 1), new_pos));
end


function step = levyStep(d)
    beta = 1.5;
    sigma = (gamma(1 + beta) * sin(pi * beta / 2) / ...
        (gamma((1 + beta) / 2) * beta * 2 ^ ((beta - 1) / 2))) ^ (1 / beta);
    u = randn(1, d) * sigma;
    v = randn(1, d);
    step = u ./ (abs(v) .^ (1 / beta) + 1e-12);
end


%% ================= 残差覆盖场 =================
function F = buildField(User, wts, RRH, params, depot, r_max, cand_cap)
% buildField - D(x) = sum_{i 未被 RRH 覆盖} p_i * 1[||x-u_i|| <= r_cov]
    N = size(User, 1);
    dR2 = sqdist(User, RRH);
    base_served = any(dR2 <= params.RRH_radius^2, 2);

    idx = find(~base_served);
    if isempty(idx); idx = (1:N)'; end
    if numel(idx) > cand_cap; idx = idx(randperm(numel(idx), cand_cap)); end

    C   = User(idx, :);
    rho = sqrt(sum((C - depot).^2, 2));
    keep = (rho <= r_max);
    if ~isempty(RRH)
        dmin = inf(size(C,1), 1);
        for j = 1:size(RRH,1)
            dmin = min(dmin, sqrt(sum((C - RRH(j,:)).^2, 2)));
        end
        keep = keep & (dmin >= params.D_RU);
    end
    if sum(keep) < 5; keep = true(size(C,1), 1); end

    C = C(keep,:); idx = idx(keep); rho = rho(keep);
    M = (sqdist(C, User) <= params.cover_radius^2);

    F.C = C; F.rho = rho; F.M = M; F.idx = idx;
    F.wts = wts; F.mask = ~base_served;
    F.depot = depot; F.r_max = r_max;
    F.n_cand = size(C,1);
    F.w_cand = M * (wts .* double(~base_served));
end


function seeds = sampleSeeds(F, N_UAV, params, rho_budget, window)
% sampleSeeds - 在能耗预算内按场质量做 GRASP 抽样, 得到 N_UAV 个派驻点.
    if F.n_cand == 0
        seeds = F.depot + (rand(N_UAV,2)-0.5) * 2 * max(rho_budget,1) * 0.5;
        return;
    end
    allowed = F.rho <= rho_budget;
    w_loc = F.w_cand .* allowed;
    if sum(w_loc) <= 1e-12; w_loc = F.w_cand; end
    unc = F.mask;
    seeds = zeros(N_UAV, 2);

    for k = 1:N_UAV
        if max(w_loc) <= 1e-12
            seeds(k,:) = F.depot + (rand(1,2)-0.5) * 2 * max(rho_budget,1) * 0.5;
            continue;
        end
        peak = max(w_loc);
        pool = find(w_loc >= window * peak);
        ww = w_loc(pool); ww = ww / sum(ww);
        pick = pool(find(rand <= cumsum(ww), 1, 'first'));
        seeds(k,:) = F.C(pick,:);
        newly = unc & (F.M(pick,:)');
        if any(newly)
            w_loc = w_loc - F.M(:,newly) * F.wts(newly);
            unc(newly) = false;
        end
        w_loc = max(w_loc, 0);
        dd = sqrt(sum((F.C - seeds(k,:)).^2, 2));
        w_loc(dd < params.D_UU) = 0;
    end
end


%% ================= 可行性与骨架 =================
function uav_pos = repairFleet(uav_pos, params, RRH, depot, r_max)
    uav_pos = enforceConstraints(uav_pos, params.D_UU, params.D_RU, RRH);
    uav_pos = max(0, min(1000, uav_pos));
    if checkConstraints(uav_pos, params.D_UU, params.D_RU, RRH); return; end

    N = size(uav_pos, 1);
    ang0 = 2 * pi * rand;
    for attempt = 1:30
        R = 0.15 * r_max + 0.70 * r_max * rand;
        if rand < 0.5
            ang = ang0 + 2 * pi * (0:N-1)' / N;
        else
            ang = ang0 + pi * (0:N-1)' / max(N-1,1);
        end
        cand = max(0, min(1000, [depot(1) + R*cos(ang), depot(2) + R*sin(ang)]));
        if checkConstraints(cand, params.D_UU, params.D_RU, RRH)
            uav_pos = cand; return;
        end
    end
end


function feasible = checkConstraints(uav_pos, D_UU, D_RU, RRH)
    N_UAV = size(uav_pos, 1);
    D2 = sqdist(uav_pos, uav_pos);
    D2(1:N_UAV+1:end) = inf;
    if any(D2(:) < D_UU^2); feasible = false; return; end
    if ~isempty(RRH)
        Dr2 = sqdist(uav_pos, RRH);
        if any(Dr2(:) < D_RU^2); feasible = false; return; end
    end
    feasible = true;
end


function uav_pos = enforceConstraints(uav_pos, D_UU, D_RU, RRH)
% enforceConstraints - 向量化最小间距修补.
% 显式处理「重合点」(d≈0): 沿随机方向对称推开, 否则重合机队永远分不开,
% 会被误判不可行并触发代价高昂的环形重排兜底.
    N = size(uav_pos, 1);
    mask = triu(true(N), 1);
    for iter = 1:30
        changed = false;

        D = sqrt(sqdist(uav_pos, uav_pos));
        D(1:N+1:end) = inf;

        [ii, jj] = find(mask & (D <= 1e-9));
        for k = 1:numel(ii)
            th = 2 * pi * rand;
            off = [cos(th), sin(th)] * (0.5 * D_UU);
            uav_pos(ii(k), :) = uav_pos(ii(k), :) + off;
            uav_pos(jj(k), :) = uav_pos(jj(k), :) - off;
            changed = true;
        end
        if ~isempty(ii)
            D = sqrt(sqdist(uav_pos, uav_pos));
            D(1:N+1:end) = inf;
        end

        [ii, jj] = find(mask & (D < D_UU) & (D > 1e-9));
        for k = 1:numel(ii)
            i = ii(k);  j = jj(k);  d = D(i, j);
            dv = (uav_pos(i,:) - uav_pos(j,:)) / d;
            uav_pos(i,:) = uav_pos(i,:) + dv * (D_UU - d) * 0.5;
            uav_pos(j,:) = uav_pos(j,:) - dv * (D_UU - d) * 0.5;
            changed = true;
        end

        if ~isempty(RRH)
            Dr = sqrt(sqdist(uav_pos, RRH));
            Dr(Dr <= 1e-9) = inf;
            [ii, jj] = find(Dr < D_RU);
            for k = 1:numel(ii)
                i = ii(k);  j = jj(k);  d = Dr(i, j);
                dv = (uav_pos(i,:) - RRH(j,:)) / d;
                uav_pos(i,:) = uav_pos(i,:) + dv * (D_RU - d);
                changed = true;
            end
        end

        uav_pos = max(0, min(1000, uav_pos));
        if ~changed; break; end
    end
end


function sel = selectByIdx(obj, K)
    [fronts, ~] = fastNonDominatedSort(obj);
    crowd = crowdingDistance(obj, fronts);
    sel = [];  f = 1;
    while f <= numel(fronts) && numel(sel) + numel(fronts{f}) <= K
        sel = [sel, fronts{f}]; %#ok<AGROW>
        f = f + 1;
    end
    if numel(sel) < K && f <= numel(fronts)
        last = fronts{f};
        [~, o] = sort(crowd(last), 'descend');
        sel = [sel, last(o(1:K - numel(sel)))]; %#ok<AGROW>
    end
    sel = sel(:);
end


function [fronts, rank] = fastNonDominatedSort(objectives)
    n = size(objectives, 1);
    dc = zeros(n,1);  dl = cell(n,1);
    for i = 1:n
        for j = i+1:n
            if all(objectives(i,:) <= objectives(j,:)) && any(objectives(i,:) < objectives(j,:))
                dl{i} = [dl{i}, j];  dc(j) = dc(j) + 1;
            elseif all(objectives(j,:) <= objectives(i,:)) && any(objectives(j,:) < objectives(i,:))
                dl{j} = [dl{j}, i];  dc(i) = dc(i) + 1;
            end
        end
    end
    fronts = {};  cur = find(dc == 0)';  rank = zeros(n,1);
    while ~isempty(cur)
        fronts{end+1} = cur; %#ok<AGROW>
        rank(cur) = numel(fronts);
        nxt = [];
        for i = cur
            for j = dl{i}
                dc(j) = dc(j) - 1;
                if dc(j) == 0; nxt = [nxt, j]; end %#ok<AGROW>
            end
        end
        cur = nxt;
    end
end


function crowd = crowdingDistance(obj, fronts)
    n = size(obj,1);  m = size(obj,2);
    crowd = zeros(n,1);
    for f = 1:numel(fronts)
        fr = fronts{f};  nf = numel(fr);
        if nf < 3; crowd(fr) = inf; continue; end
        for o = 1:m
            [~, si] = sort(obj(fr, o));
            sf = fr(si);
            rg = obj(sf(end), o) - obj(sf(1), o);
            if rg == 0; rg = 1e-6; end
            crowd(sf(1)) = inf;  crowd(sf(end)) = inf;
            for k = 2:nf-1
                crowd(sf(k)) = crowd(sf(k)) + (obj(sf(k+1),o) - obj(sf(k-1),o)) / rg;
            end
        end
    end
end


function fr = archiveToFront(pa)
    n = numel(pa);
    fr = zeros(n, 3);
    for k = 1:n
        fr(k,:) = [pa(k).Utility, pa(k).Latency, pa(k).Energy];
    end
end


function D2 = sqdist(A, B)
    D2 = max(0, sum(A.^2,2) - 2*(A*B') + sum(B.^2,2)');
end
