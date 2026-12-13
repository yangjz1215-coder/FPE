function fig = plot_sensitivity(map_name, fig_path)
% plot_sensitivity - 敏感性分析图 (从聚合结果真实读取, 无任何硬编码)
%
% 修复旧版 P0-2 问题: 旧 plot_sensitivity_combined.m 的全部数值是手写字符串,
% 与实验数据不符且含未测过的配置; 本脚本从 results/aggregated/sensitivity_*.mat
% 逐相位逐配置读取真实 HV 均值绘制.
%
% 用法: plot_sensitivity('Map1_Medium')  -> figures/sensitivity/sensitivity_v2.png

    script_dir = fileparts(mfilename('fullpath'));
    addpath(genpath(fileparts(script_dir)));
    if nargin < 2 || isempty(fig_path)
        fig_dir = fullfile(results_root(), 'aggregated');
        if ~exist(fig_dir, 'dir'); mkdir(fig_dir); end
        fig_path = fullfile(fig_dir, ['sensitivity_', map_name, '.png']);
    end

    S = load(fullfile(results_root(), 'aggregated', ['sensitivity_', map_name, '.mat']), 'report');
    report = S.report;
    phases = report.phases;

    % 展示名映射
    disp_names = containers.Map();
    disp_names('P1_sigma_init')    = '\sigma_{init}';
    disp_names('P2_sigma_min')     = '\sigma_{min}';
    disp_names('P3_lr')            = '\eta (learning rate)';
    disp_names('P4_topM')          = 'M (elite neighbors)';
    disp_names('P5_als_lambda')    = '\lambda (ALS shrinkage)';
    disp_names('P6_goa_prob')      = 'p (GOA escape)';
    disp_names('P7_adau_interval') = 'ADAU interval';
    disp_names('P8_archive_limit') = 'archive limit';
    disp_names('P9_knee_weights')  = 'knee weights';

    n_ph = numel(phases);
    n_row = ceil(n_ph / 3);
    fig = figure('Position', [50, 50, 1500, 450 * n_row], 'Color', 'w');

    for p = 1:n_ph
        pname = phases{p};
        v = report.(pname);
        subplot(n_row, min(3, n_ph), p); hold on;
        x = 1:numel(v.tags);
        if ~isfield(v, 'hv_mean'); v.hv_mean = nan(1, numel(v.tags)); v.hv_std = nan(1, numel(v.tags)); end
        b = bar(x, v.hv_mean, 0.6, 'FaceColor', [0 0.447 0.741], 'EdgeColor', 'k', 'LineWidth', 0.8);
        errorbar(x, v.hv_mean, v.hv_std, 'LineStyle', 'none', 'Color', [0.3 0.3 0.3], 'LineWidth', 1.0);
        % 高亮最优配置
        [~, bi] = max(v.hv_mean);
        b.XData(bi);  %#ok<NASGU>
        patch_handle = findobj(gca, 'Type', 'bar');
        xc = get(patch_handle, 'XData');
        if iscell(xc); xc = xc{1}; end
        bar(xc(bi), v.hv_mean(bi), 0.6, 'FaceColor', [0.85 0.325 0.098], 'EdgeColor', 'k');
        set(gca, 'XTick', x, 'XTickLabel', v.tags, 'FontName', 'Times New Roman', 'FontSize', 10);
        xlabel(disp_names(pname), 'FontWeight', 'bold', 'FontName', 'Times New Roman');
        ylabel('HV', 'FontWeight', 'bold', 'FontName', 'Times New Roman');
        ylim_smart = [min(v.hv_mean) - 2 * max(v.hv_std) - 1e-6, max(v.hv_mean) + 2 * max(v.hv_std) + 1e-6];
        ylim(ylim_smart);
        title(sprintf('(%c) %s', char('a' + p - 1), disp_names(pname)), ...
            'FontWeight', 'bold', 'FontName', 'Times New Roman');
        grid on; ax = gca; ax.GridLineStyle = ':'; ax.GridAlpha = 0.5; box on;
    end
    sgtitle(sprintf('Parameter Sensitivity Analysis (%s, data-driven)', map_name), ...
        'FontWeight', 'bold', 'FontName', 'Times New Roman', 'FontSize', 13);

    exportgraphics(fig, fig_path, 'Resolution', 300);
    fprintf('敏感性图已保存: %s\n', fig_path);
end
