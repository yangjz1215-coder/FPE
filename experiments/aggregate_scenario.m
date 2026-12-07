function agg = aggregate_scenario(map_name, alg_list)
% aggregate_scenario - 汇总已缓存的 run 结果 -> 场景级对比指标
%
% 指标: HV / IGD / Spread (leave-one-out 参考前沿) + Wilcoxon (CMOA vs 各基线)
%       HV 收敛曲线 (来自逐代前沿快照, 真实 HV-vs-代数)
% 输出: experiments/results/aggregated/comparison_<map>.mat + 控制台表格

    script_dir = fileparts(mfilename('fullpath'));
    project_dir = fileparts(script_dir);
    addpath(genpath(project_dir));
    runs_root = fullfile(results_root(), 'runs');

    % ===== 上下文 (模型版本校验 + 归一化基准) =====
    [~, priorities, N_User, ~, ~, ~, ~, ~, ~, ~, params, ~] = experiment_context(project_dir, map_name);
    max_U = sum(priorities);
    max_L = N_User * params.max_latency;
    max_E = params.energy_norm_max;

    if nargin < 2 || isempty(alg_list)
        alg_list = {'CMOA', 'cSA', 'GOA', 'AOA', 'NSGA2', 'MOEAD', 'NSGA3', 'KnEA'};
    end

    % ===== 收集各算法全部 run =====
    results = struct();
    n_runs_all = [];
    for a = 1:numel(alg_list)
        alg_name = alg_list{a};
        d = fullfile(runs_root, alg_name, map_name);
        files = dir(fullfile(d, 'run_*.mat'));
        if isempty(files)
            fprintf('[跳过] %s @ %s 无结果\n', alg_name, map_name);
            continue;
        end
        [~, ix] = sort({files.name});
        files = files(ix);
        n = numel(files);
        n_runs_all(a) = n;
        res_a = struct();
        fronts = cell(n, 1);
        for r = 1:n
            S = load(fullfile(d, files(r).name), 'res');
            if ~isfield(S.res, 'model_version') || ~strcmp(S.res.model_version, params.model_version)
                error(['%s/%s 来自旧模型版本 (%s), 与当前 %s 不一致; ' ...
                    '请先归档旧结果并重跑, 避免新旧数据混入同一张表.'], ...
                    alg_name, files(r).name, ...
                    getfielddef(S.res, 'model_version', 'unknown'), params.model_version);
            end
            res_a.archive_utilities(r, 1) = S.res.maxU.Utility;
            res_a.archive_latencies(r, 1) = S.res.maxU.Latency;
            res_a.archive_energies(r, 1) = S.res.maxU.Energy;
            res_a.knee_utilities(r, 1) = S.res.knee.Utility;
            res_a.knee_latencies(r, 1) = S.res.knee.Latency;
            res_a.knee_energies(r, 1) = S.res.knee.Energy;
            res_a.cov_high(r, 1) = S.res.cov_high;
            res_a.cov_total(r, 1) = S.res.cov_total;
            res_a.success_rates(r, 1) = S.res.maxU.SuccessRate;
            res_a.runtimes(r, 1) = S.res.runtime;
            res_a.pareto_sizes(r, 1) = S.res.pareto_size;
            res_a.cg_curves{r, 1} = S.res.cg_curve;
            res_a.front_histories{r, 1} = S.res.front_history;
            % 用户级指标 (A' 新增)
            um = getfielddef(S.res, 'user_metrics', struct());
            res_a.p4_rates(r, 1)        = getfielddef(um, 'p4_rate', NaN);
            res_a.conn_rates(r, 1)      = getfielddef(um, 'conn_rate', NaN);
            res_a.unsatisfied(r, 1)     = getfielddef(um, 'unsatisfied_users', NaN);
            res_a.share_bbu(r, 1)       = getfielddef(um, 'share_bbu', NaN);
            res_a.share_relay_uav(r, 1) = getfielddef(um, 'share_relay_uav', NaN);
            res_a.energy_viol(r, 1)     = getfielddef(um, 'energy_violation_rate', NaN);
            res_a.mean_latency_ms(r, 1) = getfielddef(um, 'mean_latency_ms', NaN);
            res_a.energy_flight(r, 1)   = getfielddef(um, 'energy_flight', NaN);
            res_a.energy_hover(r, 1)    = getfielddef(um, 'energy_hover', NaN);
            res_a.energy_compute(r, 1)  = getfielddef(um, 'energy_compute', NaN);
            res_a.energy_relay(r, 1)    = getfielddef(um, 'energy_relay', NaN);
            res_a.hover_share(r, 1)     = getfielddef(um, 'hover_share', NaN);
            res_a.active_uav(r, 1)      = getfielddef(um, 'active_uav', NaN);
            if ~isempty(S.res.eval_stats)
                res_a.eval_stats{r, 1} = S.res.eval_stats;
            end
            fronts{r} = S.res.archive_front;
        end
        res_a.n_runs = n;
        res_a.pareto_fronts = fronts;
        results.(alg_name) = res_a;
    end

    valid_algs = fieldnames(results);
    if numel(valid_algs) < 2
        error('至少需要两个算法的结果才能对比');
    end

    % ===== 归一化前沿 =====
    all_fronts = struct();
    for a = 1:numel(valid_algs)
        name = valid_algs{a};
        n = results.(name).n_runs;
        pf_norm = cell(n, 1);
        for r = 1:n
            pf = results.(name).pareto_fronts{r};
            pfn = zeros(size(pf));
            pfn(:, 1) = (max_U - pf(:, 1)) / (max_U + 1e-6);
            pfn(:, 2) = pf(:, 2) / (max_L + 1e-6);
            pfn(:, 3) = pf(:, 3) / (max_E + 1e-6);
            pf_norm{r} = pfn;
        end
        results.(name).pareto_fronts_norm = pf_norm;
        all_fronts.(name) = vertcat(pf_norm{:});
    end

    ref_point = [1.1, 1.1, 1.1];

    % ===== HV / IGD / Spread (公共参照前沿: 全体算法联合, 消除 leave-one-out 漂移) =====
    union_all = [];
    for b = 1:numel(valid_algs)
        union_all = [union_all; all_fronts.(valid_algs{b})]; %#ok<AGROW>
    end
    ref_front = extractNonDominated(unique(union_all, 'rows'));
    for a = 1:numel(valid_algs)
        name = valid_algs{a};

        n = results.(name).n_runs;
        hvs = nan(n, 1); igds = nan(n, 1); spreads = nan(n, 1);
        for r = 1:n
            try
                m = calculate_all_metrics(results.(name).pareto_fronts_norm{r}, ref_front, ref_point);
                hvs(r) = m.hv; igds(r) = m.igd; spreads(r) = m.spread;
            catch
            end
        end
        results.(name).hv_values = hvs;
        results.(name).igd_values = igds;
        results.(name).spread_values = spreads;
        results.(name).mean_hv = mean(hvs, 'omitnan');  results.(name).std_hv = std(hvs, 0, 'omitnan');
        results.(name).mean_igd = mean(igds, 'omitnan'); results.(name).std_igd = std(igds, 0, 'omitnan');
        results.(name).mean_spread = mean(spreads, 'omitnan'); results.(name).std_spread = std(spreads, 0, 'omitnan');
        results.(name).mean_utility = mean(results.(name).archive_utilities, 'omitnan');
        results.(name).std_utility = std(results.(name).archive_utilities, 0, 1);
        results.(name).mean_knee_utility = mean(results.(name).knee_utilities, 'omitnan');
        results.(name).mean_knee_latency = mean(results.(name).knee_latencies, 'omitnan');
        results.(name).mean_knee_energy = mean(results.(name).knee_energies, 'omitnan');
        results.(name).mean_runtime = mean(results.(name).runtimes, 'omitnan');
        results.(name).mean_success_rate = mean(results.(name).success_rates, 'omitnan');
        results.(name).mean_cov_high = mean(results.(name).cov_high, 'omitnan');
        results.(name).mean_p4_rate = mean(results.(name).p4_rates, 'omitnan');
        results.(name).std_p4_rate = std(results.(name).p4_rates, 0, 'omitnan');
        results.(name).mean_conn_rate = mean(results.(name).conn_rates, 'omitnan');
        results.(name).mean_unsatisfied = mean(results.(name).unsatisfied, 'omitnan');
        results.(name).mean_share_bbu = mean(results.(name).share_bbu, 'omitnan');
        results.(name).mean_share_relay_uav = mean(results.(name).share_relay_uav, 'omitnan');
        results.(name).mean_energy_viol = mean(results.(name).energy_viol, 'omitnan');
        results.(name).latency_ms_runs = results.(name).mean_latency_ms;   % 保留逐次值供 CSV 导出
        results.(name).mean_latency_ms  = mean(results.(name).latency_ms_runs, 'omitnan');
        results.(name).mean_energy_flight  = mean(results.(name).energy_flight, 'omitnan');
        results.(name).mean_energy_hover   = mean(results.(name).energy_hover, 'omitnan');
        results.(name).mean_energy_compute = mean(results.(name).energy_compute, 'omitnan');
        results.(name).mean_energy_relay   = mean(results.(name).energy_relay, 'omitnan');
        results.(name).mean_hover_share    = mean(results.(name).hover_share, 'omitnan');
        results.(name).mean_active_uav     = mean(results.(name).active_uav, 'omitnan');
        results.(name).mean_maxU_energy    = mean(results.(name).archive_energies, 'omitnan');
    end

    % ===== 全局归一化膝点 (公平跨算法对比, 修复 v1 自归一化缺陷) =====
    gU_min = inf; gU_max = -inf; gL_min = inf; gL_max = -inf; gE_min = inf; gE_max = -inf;
    for a2 = 1:numel(valid_algs)
        nm2 = valid_algs{a2}; rr2 = results.(nm2);
        for k2 = 1:rr2.n_runs
            pf2 = rr2.pareto_fronts{k2};
            gU_min = min(gU_min, min(pf2(:,1))); gU_max = max(gU_max, max(pf2(:,1)));
            gL_min = min(gL_min, min(pf2(:,2))); gL_max = max(gL_max, max(pf2(:,2)));
            gE_min = min(gE_min, min(pf2(:,3))); gE_max = max(gE_max, max(pf2(:,3)));
        end
    end
    kw2 = [0.30, 0.35, 0.35]; rho2 = 0.001;
    for a2 = 1:numel(valid_algs)
        nm2 = valid_algs{a2}; rr2 = results.(nm2);
        dsum = 0; ku = 0; kl = 0; ke = 0;
        for k2 = 1:rr2.n_runs
            pf2 = rr2.pareto_fronts{k2};
            nrm2 = [(gU_max - pf2(:,1))/(gU_max-gU_min+1e-9), (pf2(:,2)-gL_min)/(gL_max-gL_min+1e-9), ...
                    (pf2(:,3)-gE_min)/(gE_max-gE_min+1e-9)];
            gaps2 = nrm2 .* kw2;
            cd2 = max(gaps2, [], 2) + rho2 * sum(gaps2, 2);
            [dmin2, ki2] = min(cd2);
            dsum = dsum + dmin2; ku = ku + pf2(ki2,1); kl = kl + pf2(ki2,2); ke = ke + pf2(ki2,3);
        end
        results.(nm2).gknee_D = dsum / rr2.n_runs;
        results.(nm2).gknee_U = ku / rr2.n_runs;
        results.(nm2).gknee_L = kl / rr2.n_runs;
        results.(nm2).gknee_E = ke / rr2.n_runs;
    end

    % ===== Wilcoxon (CMOA vs 基线) =====
    ref_name = 'CMOA';
    if isfield(results, ref_name)
        for metric_f = {'hv_values', 'igd_values', 'spread_values'}
            ref_vals = results.(ref_name).(metric_f{1})(:);
            ref_vals = ref_vals(~isnan(ref_vals));
            wt = cell(0, 4);
            for a = 1:numel(valid_algs)
                name = valid_algs{a};
                if strcmp(name, ref_name); continue; end
                cmp_vals = results.(name).(metric_f{1})(:);
                cmp_vals = cmp_vals(~isnan(cmp_vals));
                if length(ref_vals) < 3 || length(cmp_vals) < 3
                    p_val = NaN; h = NaN;
                else
                    [p_val, h] = wilcoxon_test(ref_vals, cmp_vals);
                end
                wt(end+1, :) = {['CMOA vs. ', name], p_val, h, metric_f{1}}; %#ok<AGROW>
            end
            switch metric_f{1}
                case 'hv_values'; results.wilcoxon_hv = wt;
                case 'igd_values'; results.wilcoxon_igd = wt;
                case 'spread_values'; results.wilcoxon_spread = wt;
            end
        end
    end

    % ===== HV 收敛曲线 (来自前沿快照, 真实 HV-vs-代数) =====
    conv = struct();
    snap_gens = [];
    for a = 1:numel(valid_algs)
        name = valid_algs{a};
        fh = results.(name).front_histories{1};
        if isempty(fh); continue; end
        snap_gens = arrayfun(@(x) x.gen, fh);
        n_snap = numel(fh);
        curve = nan(n_snap, results.(name).n_runs);
        for r = 1:results.(name).n_runs
            fhr = results.(name).front_histories{r};
            if numel(fhr) ~= n_snap; continue; end
            for s = 1:n_snap
                pf = fhr(s).front;
                pfn = zeros(size(pf));
                pfn(:, 1) = (max_U - pf(:, 1)) / (max_U + 1e-6);
                pfn(:, 2) = pf(:, 2) / (max_L + 1e-6);
                pfn(:, 3) = pf(:, 3) / (max_E + 1e-6);
                try
                    m = calculate_all_metrics(pfn, ref_point * 0, ref_point);  % IGD 需要参考前沿, 这里只用 HV
                    curve(s, r) = m.hv;
                catch
                end
            end
        end
        conv.(name).gens = snap_gens;
        conv.(name).hv_mean = mean(curve, 2, 'omitnan');
        conv.(name).hv_std = std(curve, 0, 2, 'omitnan');
    end
    results.hv_convergence = conv;

    % ===== 控制台汇总表 =====
    fprintf('\n========== %s 对比汇总 (n runs: ', map_name);
    for a = 1:numel(valid_algs); fprintf('%s=%d ', valid_algs{a}, results.(valid_algs{a}).n_runs); end
    fprintf(') ==========\n');
    fprintf('%-8s | %-16s | %-16s | %-16s | %-10s | %-8s | %-8s\n', ...
        'Alg', 'HV', 'IGD', 'Spread', 'MaxU', 'KneeU', 'runtime/s');
    fprintf('%s\n', repmat('-', 1, 100));
    for a = 1:numel(valid_algs)
        name = valid_algs{a};
        r = results.(name);
        fprintf('%-8s | %.4f±%.4f | %.4f±%.4f | %.4f±%.4f | %8.2f | %8.2f | %8.1f\n', ...
            name, r.mean_hv, r.std_hv, r.mean_igd, r.std_igd, r.mean_spread, r.std_spread, ...
            r.mean_utility, r.mean_knee_utility, r.mean_runtime);
    end
    fprintf('\n--- 用户级指标 (MaxU 操作点) ---\n');
    fprintf('%-8s | %-12s | %-10s | %-12s | %-10s | %-10s | %-10s\n', ...
        'Alg', 'P4完成率', '连接率', '未满足用户', 'BBU占比', 'UAV中继占比', '能量违规率');
    for a = 1:numel(valid_algs)
        name = valid_algs{a}; r = results.(name);
        fprintf('%-8s | %.4f       | %.4f     | %8.1f     | %.4f     | %.4f      | %.4f\n', ...
            name, r.mean_p4_rate, r.mean_conn_rate, r.mean_unsatisfied, ...
            r.mean_share_bbu, r.mean_share_relay_uav, r.mean_energy_viol);
    end

    fprintf('\n--- 时延与能耗构成 (MaxU 操作点) ---\n');
    fprintf('%-8s | %-10s | %-9s | %-9s | %-9s | %-9s | %-8s\n', ...
        'Alg', '时延/ms', '飞行/kJ', '悬停/kJ', '计算/kJ', '中继/kJ', '悬停占比');
    for a = 1:numel(valid_algs)
        name = valid_algs{a}; r = results.(name);
        fprintf('%-8s | %8.1f   | %7.2f   | %7.2f   | %7.2f   | %7.2f   | %.3f\n', ...
            name, r.mean_latency_ms, r.mean_energy_flight/1e3, r.mean_energy_hover/1e3, ...
            r.mean_energy_compute/1e3, r.mean_energy_relay/1e3, r.mean_hover_share);
    end

    if isfield(results, 'wilcoxon_hv')
        fprintf('\n--- Wilcoxon (CMOA vs 基线, p<0.05 显著) ---\n');
        for t = 1:size(results.wilcoxon_hv, 1)
            fprintf('%-28s p=%.3g  h=%d\n', results.wilcoxon_hv{t, 1}, ...
                results.wilcoxon_hv{t, 2}, results.wilcoxon_hv{t, 3});
        end
    end

    % ===== 输出目录 =====
    out_dir = fullfile(results_root(), 'aggregated');
    if ~exist(out_dir, 'dir'); mkdir(out_dir); end

    % ===== 逐次运行明细 CSV (供后续统计/可视化; 含每次运行时间) =====
    csv_runs = fullfile(out_dir, ['runs_', map_name, '.csv']);
    fid = fopen(csv_runs, 'w');
    fprintf(fid, ['algorithm,run,runtime_s,HV,IGD,Spread,MaxU,KneeU,E_MaxU_kJ,E_Knee_kJ,' ...
        'success_rate,conn_rate,P4_rate,unsatisfied,share_BBU,share_UAV_relay,latency_ms,' ...
        'E_flight_kJ,E_hover_kJ,E_compute_kJ,E_relay_kJ,hover_share,energy_violation,active_UAV\n']);
    for a = 1:numel(valid_algs)
        name = valid_algs{a}; r = results.(name);
        for k = 1:r.n_runs
            fprintf(fid, '%s,%d,%.2f,%.6f,%.6f,%.6f,%.2f,%.2f,%.3f,%.3f,%.4f,%.4f,%.4f,%.1f,%.4f,%.4f,%.1f,%.2f,%.2f,%.4f,%.4f,%.4f,%.4f,%.1f\n', ...
                name, k, r.runtimes(k), r.hv_values(k), r.igd_values(k), r.spread_values(k), ...
                r.archive_utilities(k), r.knee_utilities(k), r.archive_energies(k)/1e3, r.knee_energies(k)/1e3, ...
                r.success_rates(k), r.conn_rates(k), r.p4_rates(k), r.unsatisfied(k), ...
                r.share_bbu(k), r.share_relay_uav(k), r.latency_ms_runs(k), ...
                r.energy_flight(k)/1e3, r.energy_hover(k)/1e3, r.energy_compute(k)/1e3, r.energy_relay(k)/1e3, ...
                r.hover_share(k), r.energy_viol(k), r.active_uav(k));
        end
    end
    fclose(fid);

    % ===== 算法级均值/标准差 CSV (含运行时间) =====
    csv_sum = fullfile(out_dir, ['summary_', map_name, '.csv']);
    fid = fopen(csv_sum, 'w');
    fprintf(fid, ['algorithm,n_runs,runtime_mean_s,runtime_std_s,HV_mean,HV_std,IGD_mean,IGD_std,' ...
        'Spread_mean,Spread_std,MaxU_mean,MaxU_std,KneeU_mean,KneeU_std,' ...
        'E_MaxU_kJ_mean,E_MaxU_kJ_std,E_Knee_kJ_mean,E_Knee_kJ_std,' ...
        'success_mean,latency_ms_mean,conn_rate_mean,P4_rate_mean\n']);
    for a = 1:numel(valid_algs)
        name = valid_algs{a}; r = results.(name);
        fprintf(fid, '%s,%d,%.2f,%.2f,%.6f,%.6f,%.6f,%.6f,%.6f,%.6f,%.2f,%.2f,%.2f,%.2f,%.3f,%.3f,%.3f,%.3f,%.4f,%.1f,%.4f,%.4f\n', ...
            name, r.n_runs, r.mean_runtime, std(r.runtimes), r.mean_hv, r.std_hv, ...
            r.mean_igd, r.std_igd, r.mean_spread, r.std_spread, ...
            r.mean_utility, std(r.archive_utilities), r.mean_knee_utility, std(r.knee_utilities), ...
            mean(r.archive_energies)/1e3, std(r.archive_energies)/1e3, ...
            mean(r.knee_energies)/1e3, std(r.knee_energies)/1e3, ...
            r.mean_success_rate, r.mean_latency_ms, r.mean_conn_rate, r.mean_p4_rate);
    end
    fclose(fid);
    fprintf('已保存明细: %s\n已保存汇总: %s\n', csv_runs, csv_sum);

    % ===== 保存 =====
    agg = results;
    agg.map_name = map_name;
    agg.alg_list = valid_algs;
    save(fullfile(out_dir, ['comparison_', map_name, '.mat']), 'agg', '-v7.3');
    fprintf('\n已保存: results/aggregated/comparison_%s.mat\n', map_name);
end


function v = getfielddef(s, f, d)
    if isstruct(s) && isfield(s, f) && ~isempty(s.(f))
        v = s.(f);
    else
        v = d;
    end
end


function pf = extractNonDominated(points)
    n = size(points, 1);
    is_dominated = false(n, 1);
    for i = 1:n
        for j = 1:n
            if i ~= j
                if all(points(j, :) <= points(i, :)) && any(points(j, :) < points(i, :))
                    is_dominated(i) = true; break;
                end
            end
        end
    end
    pf = points(~is_dominated, :);
end
