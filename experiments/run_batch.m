function run_batch(alg_list, map_name, n_runs, n_workers, param_overrides)
% run_batch - 全算法统一任务池批量运行 (默认 3 workers, 每次 run 独立保存)
%
% 用法:
%   run_batch({'FPE'}, 'Map1_Medium', 5, 3)
%   run_batch({'FPE','cSA','GOA','NSGA2','MOEAD','NSGA3','KnEA'}, 'Map1_Medium', 5, 3)
%
% 调度: 6 算法 x 5 次 = 30 个相互独立的任务一次性投递到 parfor,
%       避免"每算法 5 次 = 3+2 波"造成的 worker 空转 (负载全程均衡)
%
% 结果: experiments/results_v4/runs/<alg>/<map>/run_XX.mat (已存在且同协议则跳过)

    script_dir = fileparts(mfilename('fullpath'));
    project_dir = fileparts(script_dir);
    addpath(genpath(project_dir));

    if nargin < 5; param_overrides = []; end
    if nargin < 4 || isempty(n_workers); n_workers = 3; end

    % ===== 并行池 (单一 MATLAB 主进程 + n_workers) =====
    pool = gcp('nocreate');
    if isempty(pool)
        c = parcluster('local');
        jsl = fullfile(tempdir, 'fpe_parallel');
        if ~exist(jsl, 'dir'); mkdir(jsl); end
        c.JobStorageLocation = jsl;
        if n_workers > c.NumWorkers; c.NumWorkers = n_workers; end
        fprintf('启动并行池 (%d workers, storage=%s)...\n', n_workers, jsl);
        parpool(c, n_workers);
    else
        fprintf('复用并行池 (%d workers)\n', pool.NumWorkers);
    end

    % ===== 构建统一任务池 (算法 x run), 同时做断点续跑过滤 =====
    tasks_alg = {};
    tasks_run = [];
    for a = 1:numel(alg_list)
        alg_name = alg_list{a};
        out_dir = fullfile(results_root(), alg_category(alg_name), alg_name, map_name);
        if ~exist(out_dir, 'dir'); mkdir(out_dir); end

        [~, ~, ~, ~, ~, ~, ~, ~, ~, ~, params_ref] = experiment_context(project_dir, map_name);
        params_eff = params_ref;
        if ~isempty(param_overrides)
            fnp = fieldnames(param_overrides);
            for kp = 1:numel(fnp); params_eff.(fnp{kp}) = param_overrides.(fnp{kp}); end
        end

        todo = [];
        n_stale = 0;
        for r = 1:n_runs
            f = fullfile(out_dir, sprintf('run_%02d.mat', r));
            if ~exist(f, 'file')
                todo = [todo, r]; %#ok<AGROW>
                continue;
            end
            if ~isRunUpToDate(f, params_eff)
                n_stale = n_stale + 1;
                todo = [todo, r]; %#ok<AGROW>
            end
        end
        fprintf('--- %s @ %s: 已完成 %d/%d, 待跑 %d (失效重跑 %d) ---\n', alg_name, map_name, ...
            n_runs - numel(todo), n_runs, numel(todo), n_stale);

        for r = todo
            tasks_alg{end+1} = alg_name; %#ok<AGROW>
            tasks_run(end+1) = r;        %#ok<AGROW>
        end
    end

    if isempty(tasks_run)
        fprintf('所有 run 均已是最新结果, 无需重跑.\n');
        return;
    end

    fprintf('>>> 任务池: %d 个独立 run, %d workers, 预计 %d 波\n', ...
        numel(tasks_run), n_workers, ceil(numel(tasks_run) / n_workers));

    t_all = tic;
    parfor t = 1:numel(tasks_run)
        run_single(tasks_alg{t}, map_name, tasks_run(t), project_dir, param_overrides);
    end
    fprintf('>>> 全部完成, 总耗时 %.1f 分钟\n', toc(t_all) / 60);
end


function ok = isRunUpToDate(f, params_eff)
% 模型版本或评估预算不一致 -> 旧结果作废, 必须重跑
    ok = false;
    try
        S = load(f, 'res');
        if ~isfield(S.res, 'model_version') || ~isfield(S.res, 'config'); return; end
        if ~strcmp(S.res.model_version, params_eff.model_version); return; end
        cfg = S.res.config;
        if isfield(cfg, 'FES_max') && cfg.FES_max ~= params_eff.FES_max; return; end
        if isfield(cfg, 'K') && cfg.K ~= params_eff.K; return; end
        if isfield(cfg, 'sigma_init') && isfield(params_eff, 'sigma_init') ...
                && cfg.sigma_init ~= params_eff.sigma_init; return; end
        if isfield(cfg, 'goa_prob') && isfield(params_eff, 'goa_prob') ...
                && cfg.goa_prob ~= params_eff.goa_prob; return; end
        % FPE 配比参数: 敏感性分析时同一目录下不同档位必须重跑
        fpe_keys = {'fpe_f_seed', 'fpe_f_flow', 'fpe_f_goa', 'fpe_p_mut'};
        for kk = 1:numel(fpe_keys)
            if isfield(cfg, fpe_keys{kk}) && isfield(params_eff, fpe_keys{kk}) ...
                    && cfg.(fpe_keys{kk}) ~= params_eff.(fpe_keys{kk}); return; end
        end
        ok = true;
    catch
        ok = false;
    end
end
