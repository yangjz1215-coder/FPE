% run_sensitivity_suite.m - 超参数敏感性套件 (中场景, 数据驱动, 无硬编码)
%
% 扫描维度 (回应 R1-C5: 关键参数全覆盖, 含吸引子相关/档案/初始化方差/更新频率):
%   P1 sigma_init    {50, 100, 150, 200, 300}     初始采样幅度
%   P2 sigma_min     {5, 10, 15, 20, 25}          区域下限
%   P3 lr            {0.1, 0.2, 0.3, 0.4, 0.5}    ADAU 学习率
%   P4 top_M         {6, 9, 12, 15, 18}           ADAU 精英邻居数
%   P5 als_lambda    {0.1, 0.2, 0.3, 0.5, 0.7}    ALS 收缩系数 (新机制参数)
%   P6 goa_prob      {0.1, 0.25, 0.5, 0.75}       GOA 逃逸概率
%   P7 adau_interval {5, 10, 15, 20}              档案更新频率
%   P8 archive_limit {250, 500, 750, 1000}        档案容量
%   P9 knee weights  4 组权重配置                  膝点权重
%
% 结果存放: results/sensitivity/<P编号_参数名>/<配置标签>/<场景>/run_XX.mat
% 汇总输出: results/aggregated/sensitivity_<场景>.mat + 控制台表
%
% 用法:
%   run_sensitivity_suite('Map1_Medium', 10)                    % 全部 9 相位
%   run_sensitivity_suite('Map1_Medium', 10, {'P1','P5'})       % 指定相位
%   run_sensitivity_suite('Map1_Medium', 30)                    % 论文终稿口径

function run_sensitivity_suite(map_name, n_runs, phases, n_workers)
    script_dir = fileparts(mfilename('fullpath'));
    addpath(genpath(fileparts(script_dir)));

    if nargin < 1 || isempty(map_name); map_name = 'Map1_Medium'; end
    if nargin < 2 || isempty(n_runs); n_runs = 10; end
    if nargin < 3 || isempty(phases)
        phases = {'P1_sigma_init', 'P2_sigma_min', 'P3_lr', 'P4_topM', ...
                  'P5_als_lambda', 'P6_goa_prob', 'P7_adau_interval', ...
                  'P8_archive_limit', 'P9_knee_weights'};
    end
    if nargin < 4 || isempty(n_workers); n_workers = 3; end

    phase_defs = definePhases();

    for ph = 1:numel(phases)
        pname = phases{ph};
        if ~isKey(phase_defs, pname)
            error('未知相位: %s', pname);
        end
        def = phase_defs(pname);
        fprintf('\n===== 相位 %s (%s) =====\n', pname, def.param_name);

        for c = 1:numel(def.configs)
            tag = sprintf('CMOA_SENS_%s_%s', pname, def.tags{c});
            ov = struct();
            ov.(def.param_field) = def.configs{c};
            fprintf('--- %s: %s = %s ---\n', pname, def.param_field, mat2str(def.configs{c}));
            run_batch({tag}, map_name, n_runs, n_workers, ov);
        end
    end

    aggregate_sensitivity(map_name, phases);
end


function aggregate_sensitivity(map_name, phases)
    script_dir = fileparts(mfilename('fullpath'));
    sens_root = fullfile(results_root(), 'sensitivity');
    addpath(genpath(fileparts(script_dir)));

    phase_defs = definePhases();
    report = struct();
    report.map_name = map_name;
    report.phases = phases;

    for ph = 1:numel(phases)
        pname = phases{ph};
        if ~isKey(phase_defs, pname); continue; end
        def = phase_defs(pname);
        pd = struct('param_name', def.param_name, 'hv_mean', [], 'hv_std', [], 'n', []);
        pd.configs = def.configs;   % 供绘图标出默认档虚线
        pd.tags = def.tags;   % 赋值方式携带 cell, 避免 struct() 的 cell 展开副作用
        for c = 1:numel(def.configs)
            tag = sprintf('CMOA_SENS_%s_%s', pname, def.tags{c});
            d = fullfile(sens_root, tag, map_name);
            files = dir(fullfile(d, 'run_*.mat'));
            if isempty(files); continue; end
            hvs = nan(numel(files), 1);
            for r = 1:numel(files)
                S = load(fullfile(d, files(r).name), 'res');
                pf = S.res.archive_front;
                pd.fronts{r} = pf; %#ok<AGROW>
            end
            pd.n(c) = numel(files);
                    end
        report.(pname) = pd;
    end

    % 归一化: 与主对比相同的场景上界, 保证 HV 可与主表直接比较
    [~, priorities, N_User, ~, ~, ~, ~, ~, ~, ~, params] = ...
        experiment_context(fileparts(script_dir), map_name);
    max_U = sum(priorities);
    max_L = N_User * params.max_latency;
    max_E = params.energy_norm_max;

    fn = fieldnames(report);
    has_data = false;
    for f = 1:numel(fn)
        v = report.(fn{f});
        if isstruct(v) && isfield(v, 'fronts') && ~isempty(v.fronts)
            has_data = true;
        end
    end
    if ~has_data
        fprintf('无敏感性数据可汇总\n');
        return;
    end

    % 逐相位逐配置计算 HV (场景归一化) 并输出表格
    for f = 1:numel(fn)
        name = fn{f};
        if strcmp(name, 'map_name') || strcmp(name, 'phases'); continue; end
        v = report.(name);
        fprintf('\n--- %s (%s) ---\n', name, v.param_name);
        for c = 1:numel(v.tags)
            d = fullfile(sens_root, sprintf('CMOA_SENS_%s_%s', name, v.tags{c}), map_name);
            files = dir(fullfile(d, 'run_*.mat'));
            if isempty(files); continue; end
            hvs = nan(numel(files), 1);
            for r = 1:numel(files)
                S = load(fullfile(d, files(r).name), 'res');
                pf = S.res.archive_front;
                pfn = [(max_U - pf(:,1))/(max_U+1e-6), pf(:,2)/(max_L+1e-6), pf(:,3)/(max_E+1e-6)];
                try
                    m = calculate_all_metrics(pfn, [], [1.1 1.1 1.1]);
                    hvs(r) = m.hv;
                catch
                end
            end
            report.(name).hv_mean(c) = mean(hvs, 'omitnan');
            report.(name).hv_std(c) = std(hvs, 0, 'omitnan');
            fprintf('  %-12s HV = %.4f±%.4f (n=%d)\n', v.tags{c}, report.(name).hv_mean(c), report.(name).hv_std(c), numel(files));
        end
    end

    out = fullfile(results_root(), 'aggregated');
    if ~exist(out, 'dir'); mkdir(out); end
    save(fullfile(out, ['sensitivity_', map_name, '.mat']), 'report');
    fprintf('\n已保存: results/aggregated/sensitivity_%s.mat\n', map_name);
end


function ph = definePhases()
    ph = containers.Map();
    ph('P1_sigma_init')    = struct('param_name', 'sigma_init',    'param_field', 'sigma_init', ...
        'configs', {{50, 100, 150, 200, 300}}, ...
        'tags', {{'50', '100', '150', '200', '300'}});
    ph('P2_sigma_min')     = struct('param_name', 'sigma_min',     'param_field', 'sigma_min', ...
        'configs', {{5, 10, 15, 20, 25}}, ...
        'tags', {{'5', '10', '15', '20', '25'}});
    ph('P3_lr')            = struct('param_name', 'learning_rate', 'param_field', 'learning_rate', ...
        'configs', {{0.1, 0.2, 0.3, 0.4, 0.5}}, ...
        'tags', {{'01', '02', '03', '04', '05'}});
    ph('P4_topM')          = struct('param_name', 'top_M',         'param_field', 'top_M', ...
        'configs', {{6, 9, 12, 15, 18}}, ...
        'tags', {{'6', '9', '12', '15', '18'}});
    ph('P5_als_lambda')    = struct('param_name', 'als_lambda',    'param_field', 'als_lambda', ...
        'configs', {{0.1, 0.2, 0.3, 0.5, 0.7}}, ...
        'tags', {{'01', '02', '03', '05', '07'}});
    ph('P6_goa_prob')      = struct('param_name', 'goa_prob',      'param_field', 'goa_prob', ...
        'configs', {{0.1, 0.25, 0.5, 0.75}}, ...
        'tags', {{'01', '025', '05', '075'}});
    ph('P7_adau_interval') = struct('param_name', 'adau_interval', 'param_field', 'adau_interval', ...
        'configs', {{5, 10, 15, 20}}, ...
        'tags', {{'5', '10', '15', '20'}});
    ph('P8_archive_limit') = struct('param_name', 'archive_limit', 'param_field', 'archive_limit', ...
        'configs', {{250, 500, 750, 1000}}, ...
        'tags', {{'250', '500', '750', '1000'}});
    ph('P9_knee_weights')  = struct('param_name', 'knee_weights',  'param_field', 'knee_weights', ...
        'configs', {{[0.30 0.35 0.35], [0.34 0.33 0.33], [0.40 0.30 0.30], [0.25 0.375 0.375]}}, ...
        'tags', {{'C1', 'C2', 'C3', 'C4'}});
end
