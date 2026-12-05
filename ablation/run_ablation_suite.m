function run_ablation_suite(map_name, n_runs, variants, n_workers)
% run_ablation_suite - 消融套件驱动 (独立变体目录 + 统一任务池)
%
% 目录约定:
%   变体算法: cmoa/ablation/variants/CMOA_ABL_*.m (每个变体一个独立文件)
%   模型/场景: 全部复用 experiment_context + calcMEC_Objectives, 不重复实现
%   结果:     experiments/results_v4/ablation/<变体>/<地图>/run_XX.mat
%   汇总:     experiments/results_v4/aggregated/ablation_<地图>.mat / .csv
%
% 变体设计 (每个只替换一个机制, 其余与 CMOA 完全一致):
%   CMOA_ABL_full    全机制 (基准; 通常直接复用 runs/CMOA 的同种子结果)
%   CMOA_ABL_noPICS  PICS -> 均匀随机初始化
%   CMOA_ABL_noALS   协方差采样 -> 各向同性标量 sigma
%   CMOA_ABL_noMAPM  多区域组合 -> 单区域单吸引子
%   CMOA_ABL_noSHR   去除肩部区域 -> 标准 U/L/E 三区域
%   CMOA_ABL_noADAU  区域锚点冻结 (无档案反馈)
%   CMOA_ABL_noGOA   关闭 GOA 全局逃逸
%   CMOA_ABL_noLevy  Levy 重尾 -> 高斯小步长
%
% 用法:
%   run_ablation_suite('Map1_Medium', 30)
%   run_ablation_suite('Map1_Medium', 30, {'CMOA_ABL_noPICS','CMOA_ABL_noSHR'})

    script_dir = fileparts(mfilename('fullpath'));
    project_dir = fileparts(script_dir);   % FIX(v15): 套件位于 cmoa/ablation（一层深），原两层解析错指 D:\CMOA
    addpath(genpath(project_dir));

    if nargin < 1 || isempty(map_name); map_name = 'Map1_Medium'; end
    if nargin < 2 || isempty(n_runs);   n_runs = 30; end
    if nargin < 3 || isempty(variants)
        variants = {'CMOA_ABL_noPICS', 'CMOA_ABL_noALS', 'CMOA_ABL_noMAPM', ...
                    'CMOA_ABL_noSHR', 'CMOA_ABL_noADAU', 'CMOA_ABL_noGOA', 'CMOA_ABL_noLevy'};
    end
    if nargin < 4 || isempty(n_workers); n_workers = 3; end

    run_batch(variants, map_name, n_runs, n_workers);
    aggregate_ablation(project_dir, map_name, variants);
end


function aggregate_ablation(project_dir, map_name, variants)
    abl_root = fullfile(results_root(), 'ablation');
    runs_root = fullfile(results_root(), 'runs');

    [~, priorities, N_User, ~, ~, ~, ~, ~, ~, ~, params] = experiment_context(project_dir, map_name);
    max_U = sum(priorities);
    max_L = N_User * params.max_latency;
    max_E = params.energy_norm_max;

    % ===== 读取 proposed 基准 (对比实验缓存, 同种子) =====
    base = load_runs(fullfile(runs_root, 'CMOA', map_name));

    % ===== 读取各变体 =====
    V = struct();
    for v = 1:numel(variants)
        V.(variants{v}) = load_runs(fullfile(abl_root, variants{v}, map_name));
    end

    % ===== 联合参考前沿 (全部变体 + proposed, 归一化后非支配) =====
    allpts = [];
    for v = 1:numel(variants)
        for r = 1:numel(V.(variants{v}).fronts)
            allpts = [allpts; normalize_front(V.(variants{v}).fronts{r}, max_U, max_L, max_E)]; %#ok<AGROW>
        end
    end
    for r = 1:numel(base.fronts)
        allpts = [allpts; normalize_front(base.fronts{r}, max_U, max_L, max_E)]; %#ok<AGROW>
    end
    ref_front = non_dominated(allpts);

    ref_point = [1.1, 1.1, 1.1];
    base_hvs = front_hv(base.fronts, max_U, max_L, max_E, ref_point);
    base_hv = mean(base_hvs);
    base_igd = mean(front_igd(base.fronts, ref_front, max_U, max_L, max_E));
    fprintf('\n========== 消融汇总 (%s, n=%d) ==========\n', map_name, base.n);
    fprintf('%-18s | %-16s | %-7s | %-16s | %-9s | %-9s | %-9s | %-8s | %-7s\n', ...
        'Variant', 'HV', 'dHV%', 'IGD', 'KneeU', 'MaxU', 'E_MaxU/kJ', '成功率', '时间/s');
    fprintf('%s\n', repmat('-', 1, 120));

    rows = cell(0, 13);
    fprintf('%-18s | %.4f±%.4f | %+7.2f | %.4f          | %8.1f | %8.1f | %9.1f | %.4f  | %7.1f\n', ...
        'CMOA (proposed)', base_hv, std(base_hvs), 0, ...
        base_igd, base.kneeU, base.maxU, base.eMaxU/1e3, base.success, base.rt);
    rows(end+1, :) = {'CMOA (proposed)', base_hv, 0, base_igd, base.kneeU, base.maxU, ...
        base.eMaxU/1e3, base.success, base.rt, base.latency, std(base_hvs), base.n, NaN};

    for v = 1:numel(variants)
        name = variants{v}; if isempty(V.(name).fronts); continue; end
        hv  = mean(front_hv(V.(name).fronts, max_U, max_L, max_E, ref_point));
        hvs = front_hv(V.(name).fronts, max_U, max_L, max_E, ref_point);
        igd = mean(front_igd(V.(name).fronts, ref_front, max_U, max_L, max_E));
        dhv = 100 * (hv - base_hv) / base_hv;
        p = wilcoxon_test(hvs, front_hv(base.fronts, max_U, max_L, max_E, ref_point));
        fprintf('%-18s | %.4f±%.4f | %+7.2f | %.4f          | %8.1f | %8.1f | %9.1f | %.4f  | %7.1f\n', ...
            name, hv, std(hvs), dhv, igd, V.(name).kneeU, V.(name).maxU, V.(name).eMaxU/1e3, V.(name).success, V.(name).rt);
        rows(end+1, :) = {name, hv, dhv, igd, V.(name).kneeU, V.(name).maxU, V.(name).eMaxU/1e3, ...
            V.(name).success, V.(name).rt, V.(name).latency, std(hvs), V.(name).n, p};
    end

    out_dir = fullfile(results_root(), 'aggregated');
    if ~exist(out_dir, 'dir'); mkdir(out_dir); end
    save(fullfile(out_dir, ['ablation_', map_name, '.mat']), 'rows', 'variants', 'map_name');
    fid = fopen(fullfile(out_dir, ['ablation_', map_name, '.csv']), 'w');
    fprintf(fid, 'variant,n_runs,HV,HV_std,dHV_percent,IGD,KneeU,MaxU,E_MaxU_kJ,success_rate,latency_ms,runtime_s,p_HV_vs_CMOA\n');
    for r = 1:size(rows, 1)
        fprintf(fid, '%s,%d,%.6f,%.6f,%.3f,%.6f,%.2f,%.2f,%.2f,%.4f,%.1f,%.1f,%.4g\n', ...
            rows{r,1}, rows{r,12}, rows{r,2}, rows{r,11}, rows{r,3}, rows{r,4}, ...
            rows{r,5}, rows{r,6}, rows{r,7}, rows{r,8}, rows{r,10}, rows{r,9}, rows{r,13});
    end
    fclose(fid);
    fprintf('\n已保存: results_v4/aggregated/ablation_%s.mat / .csv\n', map_name);
end


function S = load_runs(d)
    S = struct('fronts', {{}}, 'n', 0, 'maxU', NaN, 'kneeU', NaN, 'eMaxU', NaN, ...
               'success', NaN, 'rt', NaN, 'latency', NaN, 'igd', NaN);
    fs = dir(fullfile(d, 'run_*.mat'));
    if isempty(fs); return; end
    S.n = numel(fs);
    S.fronts = cell(1, S.n);
    maxU = zeros(S.n,1); kneeU = zeros(S.n,1); eMax = zeros(S.n,1); succ = zeros(S.n,1);
    rt = zeros(S.n,1); lat = zeros(S.n,1);
    for k = 1:S.n
        R = load(fullfile(d, fs(k).name)); r = R.res;
        S.fronts{k} = r.archive_front;
        maxU(k) = r.maxU.Utility; kneeU(k) = r.knee.Utility; eMax(k) = r.maxU.Energy;
        succ(k) = r.maxU.SuccessRate; rt(k) = r.runtime; lat(k) = r.maxU.Latency;
    end
    S.maxU = mean(maxU); S.kneeU = mean(kneeU); S.eMaxU = mean(eMax);
    S.success = mean(succ); S.rt = mean(rt); S.latency = mean(lat);
end

function pf = normalize_front(F, maxU, maxL, maxE)
    pf = [(maxU - F(:,1)) / (maxU + 1e-6), F(:,2) / (maxL + 1e-6), F(:,3) / (maxE + 1e-6)];
end

function h = front_hv(fronts, maxU, maxL, maxE, ref_point)
    h = nan(numel(fronts),1);
    for k = 1:numel(fronts)
        try
            m = calculate_all_metrics(normalize_front(fronts{k}, maxU, maxL, maxE), [], ref_point);
            h(k) = m.hv;
        catch
        end
    end
end

function d = front_igd(fronts, ref_front, maxU, maxL, maxE)
    d = nan(numel(fronts),1);
    for k = 1:numel(fronts)
        P = normalize_front(fronts{k}, maxU, maxL, maxE);
        if isempty(P); continue; end
        dist = zeros(size(P,1),1);
        for i = 1:size(P,1)
            dist(i) = min(sqrt(sum((ref_front - P(i,:)).^2, 2)));
        end
        d(k) = mean(dist);
    end
end

function pf = non_dominated(P)
    n = size(P,1); keep = true(n,1);
    for i = 1:n
        for j = 1:n
            if i ~= j && all(P(j,:) <= P(i,:)) && any(P(j,:) < P(i,:))
                keep(i) = false; break;
            end
        end
    end
    pf = P(keep,:);
end
