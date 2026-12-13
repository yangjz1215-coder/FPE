% run_generalization_suite.m - 泛化实验套件 (R3#2: 空间分布 + 任务负载)
%
% 空间泛化: Map2(双中心) Map3(边缘散落) Map4(单中心密集) Map5(多中心分散) — Medium
% 负载泛化: Map1_Medium_LightLoad / Map1_Medium_HeavyLoad — Medium
% (Map1_Medium 基准已由对比套件覆盖)
%
% 结果统一进入 results_v4/runs/<算法>/<地图名>/run_XX.mat (与对比实验同树, 可复用)
% 汇总输出: results_v4/aggregated/generalization_Medium.mat + 泛化对比表
%
% 用法:
%   run_generalization_suite(15)      % 每算法每图 15 次 (首次验证口径)
%   run_generalization_suite(30)      % 论文终稿口径

function run_generalization_suite(n_runs, alg_list, n_workers)
    script_dir = fileparts(mfilename('fullpath'));
    experiments_dir = fullfile(script_dir, '..', 'experiments');
    addpath(genpath(fullfile(script_dir, '..')));

    if nargin < 1 || isempty(n_runs); n_runs = 15; end
    if nargin < 2 || isempty(alg_list)
        alg_list = {'FPE', 'cSA', 'GOA', 'NSGA2', 'MOEAD', 'NSGA3', 'KnEA'};
    end
    if nargin < 3 || isempty(n_workers); n_workers = 3; end

    gen_maps = {'Map2_Medium', 'Map3_Medium', 'Map4_Medium', 'Map5_Medium', ...
                'Map1_Medium_LightLoad', 'Map1_Medium_HeavyLoad'};

    for m = 1:numel(gen_maps)
        fprintf('\n########## 泛化地图: %s ##########\n', gen_maps{m});
        run_batch(alg_list, gen_maps{m}, n_runs, n_workers);
    end

    aggregate_generalization(gen_maps, alg_list);
end


function aggregate_generalization(gen_maps, alg_list)
    script_dir = fileparts(mfilename('fullpath'));
    experiments_dir = fullfile(script_dir, '..', 'experiments');
    addpath(experiments_dir);
    runs_root = fullfile(results_root(), 'runs');

    summary = struct();
    summary.maps = gen_maps;
    summary.algs = alg_list;

    fprintf('\n==================== 泛化对比汇总 (Medium) ====================\n');
    fprintf('%-22s | %-10s | %-16s | %-16s | %-9s\n', 'Map', 'Alg', 'HV', 'IGD', 'MaxU');
    fprintf('%s\n', repmat('-', 1, 80));

    for m = 1:numel(gen_maps)
        map_name = gen_maps{m};
        for a = 1:numel(alg_list)
            alg_name = alg_list{a};
            d = fullfile(runs_root, alg_name, map_name);
            files = dir(fullfile(d, 'run_*.mat'));
            if isempty(files); continue; end
            [~, ix] = sort({files.name});
            files = files(ix);
            n = numel(files);
            fronts = cell(1, n);
            for r = 1:n
                S = load(fullfile(d, files(r).name), 'res');
                fronts{r} = S.res.archive_front;
            end
            summary.(map_name).(alg_name).fronts = fronts;
            summary.(map_name).(alg_name).n = n;
        end
    end

    % 全局归一化基准: 每张图内部跨算法归一化 (图间不可比, 图内可比)
    summary.tables = {};
    row_idx = 0;
    for m = 1:numel(gen_maps)
        map_name = gen_maps{m};
        pts = []; algs_have = {};
        for a = 1:numel(alg_list)
            alg_name = alg_list{a};
            if isfield(summary.(map_name), alg_name)
                pts = [pts; vertcat(summary.(map_name).(alg_name).fronts{:})]; %#ok<AGROW>
                algs_have{end+1} = alg_name; %#ok<AGROW>
            end
        end
        if isempty(pts); continue; end
        max_U = max(pts(:,1)); max_L = max(pts(:,2)); max_E = max(pts(:,3));
        ref_point = [1.1, 1.1, 1.1];
        for a = 1:numel(algs_have)
            alg_name = algs_have{a};
            rr = summary.(map_name).(alg_name);
            hvs = nan(rr.n, 1); igds = nan(rr.n, 1);
            for r = 1:rr.n
                pf = rr.fronts{r};
                pfn = [(max_U - pf(:,1))/(max_U+1e-6), pf(:,2)/(max_L+1e-6), pf(:,3)/(max_E+1e-6)];
                try
                    mm = calculate_all_metrics(pfn, [], ref_point);
                    hvs(r) = mm.hv; igds(r) = mm.igd;
                catch
                end
            end
            summary.(map_name).(alg_name).hv = mean(hvs, 'omitnan');
            summary.(map_name).(alg_name).hv_std = std(hvs, 0, 'omitnan');
            summary.(map_name).(alg_name).igd = mean(igds, 'omitnan');
            summary.(map_name).(alg_name).igd_std = std(igds, 0, 'omitnan');
            summary.(map_name).(alg_name).maxU = mean(cellfun(@(f) max(f(:,1)), rr.fronts));
            fprintf('%-22s | %-10s | %.4f±%.4f | %.4f±%.4f | %7.2f\n', ...
                map_name, alg_name, summary.(map_name).(alg_name).hv, ...
                summary.(map_name).(alg_name).hv_std, summary.(map_name).(alg_name).igd, ...
                summary.(map_name).(alg_name).igd_std, summary.(map_name).(alg_name).maxU);
        end
    end

    out_dir = fullfile(results_root(), 'aggregated');
    if ~exist(out_dir, 'dir'); mkdir(out_dir); end
    save(fullfile(out_dir, 'generalization_Medium.mat'), 'summary');
    fprintf('\n已保存: results/aggregated/generalization_Medium.mat\n');
end
