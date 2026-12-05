% run_full_suite.m - 全量实验一键驱动 (单 MATLAB 主进程 + 3 workers 贯穿全程)
%
% 顺序执行四类实验, 已完成的 run 自动跳过 (断点续跑):
%   阶段1 对比:  {CMOA,cSA,GOA,AOA,NSGA2,MOEAD} × {Small,Medium,Large} × 30 runs
%   阶段2 消融:  6 变体 × {Small,Medium,Large} × 30 runs
%   阶段3 敏感性: 4 参数 18 配置 × 6 runs (会话约定) (仅 Medium)
%   阶段4 泛化:  6 泛化地图 × 6 算法 × 15 runs (Medium)
%
% 数据完整性: 每个 run 的 mat 自带
%   archive_front (HV/IGD/Spread 计算源) / front_history (HV收敛曲线源) /
%   maxU+knee 操作点 (U/L/E) / cov_high+cov_total / success_rates /
%   runtimes / eval_stats (CMOA) / config 配置指纹
%   -> HV, IGD, Spread, 时间对比, 操作点, 实用指标 全部可准确收集
%
% 本脚本只负责跑, 不做结果分析; 汇总由 aggregate_* 脚本按需另行调用。

function run_full_suite()
    script_dir = fileparts(mfilename('fullpath'));
    addpath(genpath(fileparts(script_dir)));
    t_all = tic;

    algs = {'cSA', 'GOA', 'AOA', 'NSGA2', 'MOEAD', 'CMOA'};
    maps = {'Map1_Medium', 'Map1_Small', 'Map1_Large'};
    abl_maps = {'Map1_Medium', 'Map1_Small', 'Map1_Large'};
    status = struct('phase', {}, 'ok', {}, 'minutes', {});

    % ================= 阶段 1: 对比实验 =================
    fprintf('\n############################################################\n');
    fprintf('# 阶段 1/4: 对比实验 (6 算法 × 3 场景 × 30 runs, 跳过已完成)\n');
    fprintf('############################################################\n');
    t1 = tic;
    try
        for m = 1:numel(maps)
            fprintf('\n>>> 对比地图: %s\n', maps{m});
            run_batch(algs, maps{m}, 30, 3);
        end
        phase_ok('对比实验', true, t1, status);
    catch ME
        fprintf('[阶段1 异常] %s\n', ME.message);
        phase_ok('对比实验', false, t1, status);
    end

    % ================= 阶段 2: 消融实验 =================
    fprintf('\n############################################################\n');
    fprintf('# 阶段 2/4: 消融实验 (6 变体 × 3 场景 × 30 runs)\n');
    fprintf('############################################################\n');
    t2 = tic;
    try
        for m = 1:numel(abl_maps)
            fprintf('\n>>> 消融场景: %s\n', abl_maps{m});
            run_ablation_suite(abl_maps{m}, 30);
        end
        phase_ok('消融实验', true, t2, status);
    catch ME
        fprintf('[阶段2 异常] %s\n', ME.message);
        phase_ok('消融实验', false, t2, status);
    end

    % ================= 阶段 3: 敏感性分析 =================
    fprintf('\n############################################################\n');
    fprintf('# 阶段 3/4: 敏感性分析 (4 参数 18 配置 × 6 runs (会话约定), Medium)\n');
    fprintf('############################################################\n');
    t3 = tic;
    try
        run_sensitivity_suite('Map1_Medium', 6, {'P1_sigma_init', 'P5_als_lambda', 'P6_goa_prob', 'P8_archive_limit'});
        phase_ok('敏感性分析', true, t3, status);
    catch ME
        fprintf('[阶段3 异常] %s\n', ME.message);
        phase_ok('敏感性分析', false, t3, status);
    end

    % ================= 阶段 4: 泛化实验 =================
    fprintf('\n############################################################\n');
    fprintf('# 阶段 4/4: 泛化实验 (6 泛化地图 × 6 算法 × 15 runs, Medium)\n');
    fprintf('############################################################\n');
    t4 = tic;
    try
        cd(fullfile(fileparts(script_dir), 'generalization'));
        run_generalization_suite(15);
        cd(script_dir);
        phase_ok('泛化实验', true, t4, status);
    catch ME
        fprintf('[阶段4 异常] %s\n', ME.message);
        phase_ok('泛化实验', false, t4, status);
        cd(script_dir);
    end

    % ================= 总计 =================
    fprintf('\n############################################################\n');
    fprintf('# 全量实验总报告\n');
    fprintf('############################################################\n');
    for k = 1:numel(status)
        fprintf('  %-12s %s  耗时 %.1f h\n', status(k).phase, tf(status(k).ok), status(k).minutes / 60);
    end
    fprintf('  总耗时: %.1f h\n', toc(t_all) / 3600);
    fprintf('  完成时间: %s\n', datestr(now));
    fprintf('  结果位置: experiments/results/{runs, ablation, sensitivity}/\n');
end


function phase_ok(name, ok, t, status)
    mins = toc(t) / 60;
    status(end+1) = struct('phase', name, 'ok', ok, 'minutes', mins); %#ok<AGROW>
    fprintf('\n>>> [%s] %s 完成, 耗时 %.1f h\n', tf(ok), name, mins / 60);
end

function s = tf(ok)
    if ok; s = 'OK'; else; s = 'FAIL'; end
end
