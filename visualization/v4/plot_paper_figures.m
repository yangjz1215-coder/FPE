function plot_paper_figures()
% plot_paper_figures - 基于 results_v4 生成论文全部图表 (数据驱动, 无硬编码)
%
% 输出: cmoa/figures/v4/{comparison,ablation,sensitivity,generalization}/*.png
% 用法: plot_paper_figures
%
% 说明:
%   - 对比/泛化数据来自 results_v4/aggregated/*.csv (逐 run)
%   - 收敛曲线来自 convergence_<map>.mat (逐代 HV 均值)
%   - 消融来自 ablation_runs_Map1_Medium.mat (逐 run)
%   - 敏感性来自 sensitivity_Map1_Medium.mat + 跨规模极档目录

    here = fileparts(mfilename('fullpath'));
    project_dir = fileparts(fileparts(here));   % cmoa
    addpath(genpath(project_dir));

    root = results_root();
    agg = fullfile(root, 'aggregated');
    out_root = fullfile(project_dir, 'figures', 'v4');
    d_cmp = fullfile(out_root, 'comparison');
    d_abl = fullfile(out_root, 'ablation');
    d_sen = fullfile(out_root, 'sensitivity');
    d_gen = fullfile(out_root, 'generalization');
    dirs = {d_cmp, d_abl, d_sen, d_gen};
    for i = 1:numel(dirs)
        if ~exist(dirs{i}, 'dir'); mkdir(dirs{i}); end
    end

    maps = {'Map1_Small', 'Map1_Medium', 'Map1_Large'};
    map_tags = {'Small', 'Medium', 'Large'};
    algs = {'CMOA','cSA','GOA','AOA','NSGA2','MOEAD','NSGA3','KnEA'};
    disp_names = {'CMOA','cSA','GOA','AOA','NSGA-II','MOEA/D','NSGA-III','KnEA'};
    C = alg_colors();

    plot_hv_box(agg, maps, map_tags, algs, disp_names, C, d_cmp);
    plot_metric_box(agg, maps, map_tags, algs, disp_names, C, d_cmp, 'IGD', 'IGD', 'fig_igd_box');
    plot_metric_box(agg, maps, map_tags, algs, disp_names, C, d_cmp, 'Spread', 'Spread', 'fig_spread_box');
    plot_runtime(agg, maps, map_tags, algs, disp_names, C, d_cmp);
    plot_convergence(agg, maps, map_tags, algs, disp_names, C, d_cmp);
    plot_pareto_2d(agg, project_dir, algs, disp_names, C, d_cmp);
    plot_pareto_3d(agg, project_dir, algs, disp_names, C, d_cmp);
    plot_operating_points(agg, maps, map_tags, algs, disp_names, C, d_cmp);
    plot_ablation(agg, d_abl);
    plot_sensitivity(agg, root, project_dir, d_sen);
    plot_generalization(agg, algs, disp_names, C, d_gen);

    fprintf('\n全部图表已输出到: %s\n', out_root);
end


%% ===================== 对比: HV / IGD / Spread / 时间 =====================
function plot_hv_box(agg, maps, tags, algs, names, C, outdir)
    fig = figure('Position',[40 40 1000 340], 'Color','w');
    tl = tiledlayout(fig, 1, 3, 'TileSpacing','compact', 'Padding','loose');
    for m = 1:numel(maps)
        T = readtable(fullfile(agg, ['runs_', maps{m}, '.csv']));
        ax = nexttile(tl); hold(ax,'on');
        for a = 1:numel(algs)
            y = T.HV(strcmp(T.algorithm, algs{a}));
            boxchart(repmat(a, numel(y), 1), y, 'BoxFaceColor', C(a,:), ...
                'BoxEdgeColor', [0.15 0.15 0.15], 'MarkerStyle', '.', 'MarkerSize', 6);
        end
        set(ax,'XTick',1:numel(algs),'XTickLabel',names,'FontName','Times New Roman','FontSize',9);
        xtickangle(ax, 45);
        ylabel(ax,'HV','FontName','Times New Roman','FontSize',10.5);
        title(ax,tags{m},'FontName','Times New Roman','FontSize',10.5,'FontWeight','normal');
        style_ax(ax, 10.5);
    end
    exportgraphics(fig, fullfile(outdir,'fig_hv_box.png'), 'Resolution', 600);
    close(fig);
end


function plot_metric_box(agg, maps, tags, algs, names, C, outdir, col, ylab, fname)
    fig = figure('Position',[40 40 1250 380], 'Color','w');
    for m = 1:numel(maps)
        T = readtable(fullfile(agg, ['runs_', maps{m}, '.csv']));
        subplot(1,3,m); hold on;
        for a = 1:numel(algs)
            y = T.(col)(strcmp(T.algorithm, algs{a}));
            boxchart(repmat(a, numel(y), 1), y, 'BoxFaceColor', C(a,:), ...
                'BoxEdgeColor', [0.15 0.15 0.15], 'MarkerStyle', '.', 'MarkerSize', 6);
        end
        set(gca,'XTick',1:numel(algs),'XTickLabel',names,'FontName','Times New Roman','FontSize',8);
        xtickangle(45);
        ylabel(ylab,'FontName','Times New Roman');
        title(tags{m},'FontName','Times New Roman','FontWeight','normal');
        style_ax(gca);
    end
    exportgraphics(fig, fullfile(outdir,[fname,'.png']), 'Resolution', 600);
    close(fig);
end


function plot_runtime(agg, maps, tags, algs, names, C, outdir)
    fig = figure('Position',[40 40 1250 380], 'Color','w');
    for m = 1:numel(maps)
        T = readtable(fullfile(agg, ['runs_', maps{m}, '.csv']));
        mu = zeros(1,numel(algs)); sd = zeros(1,numel(algs));
        for a = 1:numel(algs)
            y = T.runtime_s(strcmp(T.algorithm, algs{a}));
            mu(a) = mean(y); sd(a) = std(y);
        end
        subplot(1,3,m);
        b = bar(1:numel(algs), mu, 0.62, 'FaceColor','flat', 'EdgeColor','k');
        for a = 1:numel(algs); b.CData(a,:) = C(a,:); end
        hold on;
        errorbar(1:numel(algs), mu, sd, 'LineStyle','none', 'Color',[0.2 0.2 0.2], 'CapSize',4);
        set(gca,'XTick',1:numel(algs),'XTickLabel',names,'FontName','Times New Roman','FontSize',8);
        xtickangle(45);
        ylabel('Runtime (s)','FontName','Times New Roman');
        title(tags{m},'FontName','Times New Roman','FontWeight','normal');
        style_ax(gca);
    end
    exportgraphics(fig, fullfile(outdir,'fig_runtime_bar.png'), 'Resolution', 600);
    close(fig);
end


function plot_convergence(agg, maps, tags, algs, names, C, outdir)
    fig = figure('Position',[40 40 800 360], 'Color','w');
    tl = tiledlayout(fig, 1, 3, 'TileSpacing','compact', 'Padding','loose');
    ax_first = gobjects(1); hs = gobjects(1, numel(algs));
    for m = 1:numel(maps)
        S = load(fullfile(agg, ['convergence_', maps{m}, '.mat']));
        ax = nexttile(tl); hold(ax,'on');
        for a = 1:numel(algs)
            c = S.conv.(algs{a});
            x = c.gen; y = c.hv_mean; s = c.hv_std;
            ok = ~isnan(y);
            fill(ax, [x(ok) fliplr(x(ok))], [y(ok)-s(ok) fliplr(y(ok)+s(ok))], C(a,:), ...
                'FaceAlpha',0.12, 'EdgeColor','none');
            h = plot(ax, x(ok), y(ok), '-', 'Color', C(a,:), 'LineWidth', 1.4);
            if m == 1; hs(a) = h; end
        end
        set(ax,'FontName','Times New Roman','FontSize',10.5);
        xlabel(ax,'Generation','FontName','Times New Roman','FontSize',10.5);
        ylabel(ax,'HV (mean \pm std)','FontName','Times New Roman','FontSize',10.5);
        title(ax,tags{m},'FontName','Times New Roman','FontSize',10.5,'FontWeight','normal');
        style_ax(ax, 10.5);
        if m == 1; ax_first = ax; end
    end
    lg = legend(ax_first, hs, names, 'Orientation','horizontal', 'NumColumns', numel(algs), ...
        'FontName','Times New Roman', 'FontSize', 10, 'Box','off');
    lg.Layout.Tile = 'north';
    exportgraphics(fig, fullfile(outdir,'fig_convergence_hv.png'), 'Resolution', 600);
    close(fig);
end


function plot_pareto_2d(agg, project_dir, algs, names, C, outdir)
    S = load(fullfile(agg, 'fronts_Map1_Medium.mat'));
    [~, priorities, N_User, ~, ~, ~, ~, ~, ~, ~, params] = ...
        experiment_context(project_dir, 'Map1_Medium');
    maxU = sum(priorities); maxL = N_User*params.max_latency; maxE = params.energy_norm_max;

    rng(7);
    fig = figure('Position',[40 40 800 340], 'Color','w');
    tl = tiledlayout(fig, 1, 3, 'TileSpacing','compact', 'Padding','loose');
    xlabs = {'Normalized -Utility','Normalized -Utility','Normalized latency'};
    ylabs = {'Normalized latency','Normalized energy','Normalized energy'};
    ax_first = gobjects(1); hs = gobjects(1, numel(algs));
    for p = 1:3
        ax = nexttile(tl); hold(ax,'on');
        for a = 1:numel(algs)
            F = S.fronts_out.(algs{a});
            if p == 1
                X = (maxU - F(:,1))/maxU; Y = F(:,2)/maxL;
            elseif p == 2
                X = (maxU - F(:,1))/maxU; Y = F(:,3)/maxE;
            else
                X = F(:,2)/maxL; Y = F(:,3)/maxE;
            end
            if numel(X) > 2500
                idx = randperm(numel(X), 2500);
                X = X(idx); Y = Y(idx);
            end
            scatter(ax, X, Y, 3, C(a,:), 'filled', 'MarkerFaceAlpha',0.28, ...
                'MarkerEdgeAlpha',0.05);
            if p == 1
                hs(a) = scatter(ax, NaN, NaN, 20, C(a,:), 'filled');
            end
        end
        xlabel(ax, xlabs{p}, 'FontName','Times New Roman', 'FontSize',10.5);
        ylabel(ax, ylabs{p}, 'FontName','Times New Roman', 'FontSize',10.5);
        set(ax,'FontName','Times New Roman','FontSize',10.5);
        style_ax(ax, 10.5);
        if p == 1; ax_first = ax; end
    end
    lg = legend(ax_first, hs, names, 'Orientation','horizontal', 'NumColumns', numel(algs), ...
        'FontName','Times New Roman', 'FontSize', 10, 'Box','off');
    lg.Layout.Tile = 'north';
    exportgraphics(fig, fullfile(outdir,'fig_pareto_2d_medium.png'), 'Resolution', 600);
    close(fig);
end


function plot_pareto_3d(agg, project_dir, algs, names, C, outdir)
    S = load(fullfile(agg, 'fronts_Map1_Medium.mat'));
    [~, priorities, N_User, ~, ~, ~, ~, ~, ~, ~, params] = ...
        experiment_context(project_dir, 'Map1_Medium');
    maxU = sum(priorities); maxL = N_User*params.max_latency; maxE = params.energy_norm_max;

    rng(7);
    fig = figure('Position',[40 40 820 620], 'Color','w');
    hold on; grid on; box on;
    h = gobjects(1,numel(algs));
    for a = 1:numel(algs)
        F = S.fronts_out.(algs{a});
        X = (maxU - F(:,1))/maxU;
        Y = F(:,2)/maxL;
        Z = F(:,3)/maxE;
        if numel(X) > 2500
            idx = randperm(numel(X), 2500);
            X = X(idx); Y = Y(idx); Z = Z(idx);
        end
        scatter3(X, Y, Z, 4, C(a,:), 'filled', ...
            'MarkerFaceAlpha',0.22, 'MarkerEdgeAlpha',0.04);
        h(a) = scatter3(nan, nan, nan, 24, C(a,:), 'filled');
    end
    xlabel('Normalized -Utility','FontName','Times New Roman','FontSize',10.5);
    ylabel('Normalized latency','FontName','Times New Roman','FontSize',10.5);
    zlabel('Normalized energy','FontName','Times New Roman','FontSize',10.5);
    set(gca,'FontName','Times New Roman','FontSize',10.5);
    view(-38,24);
    legend(h, names, 'Location','northeast', 'NumColumns',4, ...
        'FontName','Times New Roman', 'FontSize',9.5, 'Box','off');
    ax = gca;
    if isprop(ax, 'Toolbar') && ~isempty(ax.Toolbar)
        ax.Toolbar.Visible = 'off';
    end
    exportgraphics(fig, fullfile(outdir,'fig_pareto_3d_medium.png'), 'Resolution', 600);
    close(fig);
end


function plot_operating_points(agg, maps, tags, algs, names, C, outdir)
    fig = figure('Position',[40 40 1250 620], 'Color','w');
    for m = 1:numel(maps)
        T = readtable(fullfile(agg, ['summary_', maps{m}, '.csv']));
        subplot(2,3,m);
        plot_grouped(T, algs, C, 'MaxU_mean', 'MaxU_std');
        title([tags{m}, ': MaxU utility'],'FontName','Times New Roman','FontWeight','normal');
        ylabel('Utility','FontName','Times New Roman');
        set(gca,'XTick',1:numel(algs),'XTickLabel',names,'FontSize',8);
        xtickangle(45);
        style_ax(gca);

        subplot(2,3,m+3);
        plot_grouped(T, algs, C, 'KneeU_mean', 'KneeU_std');
        title([tags{m}, ': knee utility'],'FontName','Times New Roman','FontWeight','normal');
        ylabel('Utility','FontName','Times New Roman');
        set(gca,'XTick',1:numel(algs),'XTickLabel',names,'FontSize',8);
        xtickangle(45);
        style_ax(gca);
    end
    exportgraphics(fig, fullfile(outdir,'fig_operating_points.png'), 'Resolution', 600);
    close(fig);
end


function plot_grouped(T, algs, C, col_mean, col_std)
    n = numel(algs); mu = zeros(1,n); sd = zeros(1,n);
    for a = 1:n
        mu(a) = T.(col_mean)(strcmp(T.algorithm, algs{a}));
        sd(a) = T.(col_std)(strcmp(T.algorithm, algs{a}));
    end
    b = bar(1:n, mu, 0.62, 'FaceColor','flat', 'EdgeColor','k'); hold on;
    for a = 1:n; b.CData(a,:) = C(a,:); end
    errorbar(1:n, mu, sd, 'LineStyle','none', 'Color',[0.2 0.2 0.2], 'CapSize',4);
    set(gca,'FontName','Times New Roman','FontSize',8.5);
    ylim([0, max(mu+sd)*1.10]);
end


%% ===================== 消融 =====================
function plot_ablation(agg, outdir)
    S = load(fullfile(agg, 'ablation_runs_Map1_Medium.mat'));
    A = S.A;
    tags = A.tags;
    all_names = {'Full CMOA','w/o PICS','w/o ALS','w/o MAPM','w/o SHR','w/o ADAU','w/o GOA','w/o Levy'};
    base = mean(A.hv{1});

    % Main text reports the five significant variants only.  ALS and the
    % shoulder region are statistically neutral and are kept in the supplement.
    sel = [4 7 6 8 2];                       % MAPM, GOA, ADAU, Levy, PICS
    sel_names = {'w/o MAPM','w/o GOA','w/o ADAU','w/o Levy','w/o PICS'};
    Cbar = [0.85 0.33 0.10; 0.49 0.18 0.56; 0.93 0.69 0.13; 0.30 0.75 0.93; 0.20 0.60 0.35];
    Cbox = [0.11 0.31 0.55; Cbar];
    box_names = [{'Full CMOA'}, sel_names];
    C8 = [0.00 0.33 0.60; 0.45 0.62 0.78; 0.60 0.75 0.88; 0.85 0.33 0.10; ...
          0.75 0.75 0.75; 0.93 0.69 0.13; 0.49 0.18 0.56; 0.30 0.75 0.93];

    % HV change in percent (zero baseline, so bar length equals the effect)
    dhv = 100*(cellfun(@mean, A.hv(sel)) - base)/base;
    pv = cellfun(@(x) local_p(x, A.hv{1}), A.hv(sel));
    fig = figure('Position',[40 40 720 360], 'Color','w');
    b = barh(1:numel(dhv), dhv, 0.62, 'FaceColor','flat', 'EdgeColor','k');
    for i = 1:numel(dhv); b.CData(i,:) = Cbar(i,:); end
    hold on;
    xline(0, 'Color',[0.2 0.2 0.2], 'LineWidth',0.8);
    for i = 1:numel(dhv)
        text(0.45, i, sprintf('%+.2f%%  (p=%.1e)', dhv(i), pv(i)), ...
            'FontName','Times New Roman','FontSize',8.5,'VerticalAlignment','middle');
    end
    set(gca,'YTick',1:numel(dhv),'YTickLabel',sel_names,'YDir','reverse', ...
        'FontName','Times New Roman','FontSize',9);
    xlim([min(dhv)*1.12, 2.9]);
    xlabel('\Delta HV relative to the full CMOA (%)','FontName','Times New Roman','FontSize',9);
    style_ax(gca, 9);
    exportgraphics(fig, fullfile(outdir,'fig_ablation_hv.png'), 'Resolution', 600);
    close(fig);

    % 次要指标 (supplement: all eight configurations)
    fig = figure('Position',[40 40 1250 350], 'Color','w');
    eKJ = cellfun(@(x) x/1e3, A.eMax, 'UniformOutput', false);
    metrics = {A.kneeU, 'Knee utility'; eKJ, 'MaxU energy (kJ)'; A.runtime, 'Runtime (s)'};
    for q = 1:3
        subplot(1,3,q); hold on;
        vals = metrics{q,1}; mm = cellfun(@mean, vals); ss = cellfun(@std, vals);
        bb = bar(1:numel(tags), mm, 0.62, 'FaceColor','flat', 'EdgeColor','k');
        for i = 1:numel(tags); bb.CData(i,:) = C8(i,:); end
        errorbar(1:numel(tags), mm, ss, 'LineStyle','none', 'Color',[0.2 0.2 0.2], 'CapSize',4);
        set(gca,'XTick',1:numel(tags),'XTickLabel',{'Full','PICS','ALS','MAPM','SHR','ADAU','GOA','Levy'}, ...
            'FontName','Times New Roman','FontSize',9);
        xtickangle(35);
        ylabel(metrics{q,2},'FontName','Times New Roman');
        style_ax(gca);
    end
    sgtitle('Ablation: secondary operating metrics (Medium, 30 runs)', ...
        'FontName','Times New Roman','FontSize',11);
    exportgraphics(fig, fullfile(outdir,'fig_ablation_secondary.png'), 'Resolution', 600);
    close(fig);

    % HV box (main text: full plus five variants, one colour per variant)
    hv_sel = [A.hv(1), A.hv(sel)];
    fig = figure('Position',[40 40 760 380], 'Color','w'); hold on;
    for i = 1:numel(hv_sel)
        boxchart(repmat(i, numel(hv_sel{i}), 1), hv_sel{i}, 'BoxFaceColor', Cbox(i,:), ...
            'BoxFaceAlpha', 1, 'BoxEdgeColor',[0.15 0.15 0.15], 'MarkerStyle','.');
    end
    set(gca,'XTick',1:numel(hv_sel),'XTickLabel',box_names,'FontName','Times New Roman','FontSize',8.5);
    xtickangle(30); ylabel('HV','FontName','Times New Roman'); style_ax(gca);
    exportgraphics(fig, fullfile(outdir,'fig_ablation_box.png'), 'Resolution', 600);
    close(fig);
end


%% ===================== 敏感性 =====================
function plot_sensitivity(agg, root, project_dir, outdir)
    S = load(fullfile(agg, 'sensitivity_Map1_Medium.mat'));
    report = S.report;
    phases = {'P1_sigma_init','P5_als_lambda','P6_goa_prob','P8_archive_limit'};
    titles = {'(a) \sigma_{init}','(b) \lambda_{ALS}','(c) p_{GOA}','(d) archive limit'};
    xlabels = {'\sigma_{init}','\lambda_{ALS}','p_{GOA}','archive limit'};
    ticklabels = {{'50','100','150','200','300'}, ...
                  {'0.1','0.2','0.3','0.5','0.7'}, ...
                  {'0.1','0.25','0.5','0.75'}, ...
                  {'250','500','750','1000'}};
    defs = [150, 0.3, 0.25, 500];

    fig = figure('Position',[40 40 820 640], 'Color','w');
    for p = 1:numel(phases)
        v = report.(phases{p});
        x = 1:numel(v.tags);
        subplot(2,2,p); hold on;
        errorbar(x, v.hv_mean, v.hv_std, '-o', 'Color',[0 0.33 0.60], ...
            'MarkerFaceColor',[0 0.33 0.60], 'MarkerSize',5, 'LineWidth',1.3, 'CapSize',4);
        if isfield(v,'configs') && ~isempty(v.configs)
            xd = find(abs(v.configs - defs(p)) < 1e-9);
            if ~isempty(xd)
                yline(v.hv_mean(xd), '--', 'Color',[0.5 0.5 0.5], 'LineWidth',0.9);
            end
        end
        set(gca,'XTick',x,'XTickLabel',ticklabels{p},'FontName','Times New Roman','FontSize',10.5);
        xlabel(xlabels{p}, 'FontName','Times New Roman','FontSize',10.5);
        ylabel('HV (mean \pm std)','FontName','Times New Roman','FontSize',10.5);
        title(titles{p},'FontName','Times New Roman','FontSize',10.5,'FontWeight','normal');
        style_ax(gca, 10.5);
    end
    exportgraphics(fig, fullfile(outdir,'fig_sensitivity.png'), 'Resolution', 600);
    close(fig);

    % 跨规模极档
    [maxU_s, maxL_s, maxE_s] = bounds_for(project_dir, 'Map1_Small');
    [maxU_l, maxL_l, maxE_l] = bounds_for(project_dir, 'Map1_Large');
    configs = {
        'default',        fullfile(root,'runs','CMOA','Map1_Small'),   fullfile(root,'runs','CMOA','Map1_Large');
        '\sigma=50',      fullfile(root,'sensitivity','CMOA_SENS_XS_sigma_init_50','Map1_Small'),  fullfile(root,'sensitivity','CMOA_SENS_XS_sigma_init_50','Map1_Large');
        '\sigma=300',     fullfile(root,'sensitivity','CMOA_SENS_XS_sigma_init_300','Map1_Small'), fullfile(root,'sensitivity','CMOA_SENS_XS_sigma_init_300','Map1_Large');
        '\lambda=0.1',    fullfile(root,'sensitivity','CMOA_SENS_XS_als_lambda_01','Map1_Small'),  fullfile(root,'sensitivity','CMOA_SENS_XS_als_lambda_01','Map1_Large');
        '\lambda=0.7',    fullfile(root,'sensitivity','CMOA_SENS_XS_als_lambda_07','Map1_Small'),  fullfile(root,'sensitivity','CMOA_SENS_XS_als_lambda_07','Map1_Large')};
    mu = zeros(2,size(configs,1)); sd = mu;
    for c = 1:size(configs,1)
        [mu(1,c), sd(1,c)] = hv_dir(configs{c,2}, maxU_s, maxL_s, maxE_s);
        [mu(2,c), sd(2,c)] = hv_dir(configs{c,3}, maxU_l, maxL_l, maxE_l);
    end
    fig = figure('Position',[40 40 1000 360], 'Color','w');
    nC = size(configs,1);
    for s = 1:2
        subplot(1,2,s);
        b = bar(1:nC, mu(s,:), 0.6, 'FaceColor',[0.30 0.60 0.80], 'EdgeColor','k');
        hold on;
        errorbar(1:nC, mu(s,:), sd(s,:), 'LineStyle','none', 'Color',[0.2 0.2 0.2], 'CapSize',4);
        set(gca,'XTick',1:nC,'XTickLabel',configs(:,1),'FontName','Times New Roman','FontSize',8.5);
        xtickangle(25); ylabel('HV','FontName','Times New Roman');
        if s==1; title('(a) Small scenario','FontName','Times New Roman','FontWeight','normal');
        else; title('(b) Large scenario','FontName','Times New Roman','FontWeight','normal'); end
        ylim([min(mu(s,:)-sd(s,:))*0.97, max(mu(s,:)+sd(s,:))*1.03]);
        style_ax(gca);
    end
    sgtitle('Cross-scale spot check of \sigma_{init} and \lambda_{ALS}', ...
        'FontName','Times New Roman','FontSize',11);
    exportgraphics(fig, fullfile(outdir,'fig_sensitivity_cross_scale.png'), 'Resolution', 600);
    close(fig);

    fprintf('敏感性: Medium 4 参数 + Small/Large 极档已出图\n');
end


function [maxU,maxL,maxE] = bounds_for(project_dir, map_name)
    [~, priorities, N_User, ~, ~, ~, ~, ~, ~, ~, params] = experiment_context(project_dir, map_name);
    maxU = sum(priorities); maxL = N_User*params.max_latency; maxE = params.energy_norm_max;
end


function [m,s] = hv_dir(d, maxU, maxL, maxE)
    fs = dir(fullfile(d, 'run_*.mat'));
    h = nan(numel(fs),1);
    for k = 1:numel(fs)
        S = load(fullfile(d, fs(k).name), 'res');
        F = S.res.archive_front;
        P = [(maxU - F(:,1))/maxU, F(:,2)/maxL, F(:,3)/maxE];
        h(k) = hypervolume(P, [1.1 1.1 1.1]);
    end
    m = mean(h, 'omitnan'); s = std(h, 'omitnan');
end


%% ===================== 泛化 =====================
function plot_generalization(agg, algs, names, C, outdir)
    maps = {'Map1_Medium_LightLoad','Map1_Medium_HeavyLoad','Map2_Medium','Map3_Medium'};
    titles = {'(a) Light load','(b) Heavy load','(c) Map2','(d) Map3'};
    fig_h = figure('Position',[40 40 860 700], 'Color','w');
    fig_i = figure('Position',[40 40 860 700], 'Color','w');
    for m = 1:numel(maps)
        T = readtable(fullfile(agg, ['summary_', maps{m}, '.csv']));
        mu = zeros(1,numel(algs)); sd = mu; igd = mu; igds = mu;
        for a = 1:numel(algs)
            row = find(strcmp(T.algorithm, algs{a}), 1);
            mu(a) = T.HV_mean(row); sd(a) = T.HV_std(row);
            igd(a) = T.IGD_mean(row); igds(a) = T.IGD_std(row);
        end
        figure(fig_h); subplot(2,2,m);
        bar_group(mu, sd, C, 9.5); set(gca,'XTick',1:numel(algs),'XTickLabel',names);
        xtickangle(40);
        ylabel('HV','FontName','Times New Roman','FontSize',10.5);
        title(titles{m},'FontName','Times New Roman','FontSize',10.5,'FontWeight','normal');
        style_ax(gca, 10.5);

        figure(fig_i); subplot(2,2,m);
        bar_group(igd, igds, C, 9.5); set(gca,'XTick',1:numel(algs),'XTickLabel',names);
        xtickangle(40);
        ylabel('IGD','FontName','Times New Roman','FontSize',10.5);
        title(titles{m},'FontName','Times New Roman','FontSize',10.5,'FontWeight','normal');
        style_ax(gca, 10.5);
    end
    exportgraphics(fig_h, fullfile(outdir,'fig_generalization_hv.png'), 'Resolution', 600);
    close(fig_h);
    exportgraphics(fig_i, fullfile(outdir,'fig_generalization_igd.png'), 'Resolution', 600);
    close(fig_i);
end


function bar_group(mu, sd, C, fs)
    if nargin < 4 || isempty(fs); fs = 8.5; end
    b = bar(1:numel(mu), mu, 0.62, 'FaceColor','flat', 'EdgeColor','k'); hold on;
    for a = 1:numel(mu); b.CData(a,:) = C(a,:); end
    errorbar(1:numel(mu), mu, sd, 'LineStyle','none', 'Color',[0.2 0.2 0.2], 'CapSize',4);
    set(gca,'FontName','Times New Roman','FontSize',fs);
    ylim([0, max(mu+sd)*1.12]);
end


%% ===================== 样式 =====================
function p = local_p(a, b)
    a = a(~isnan(a)); b = b(~isnan(b));
    try
        p = wilcoxon_test(a, b);
    catch
        try
            p = ranksum(a, b);
        catch
            p = NaN;
        end
    end
end


function C = alg_colors()
    C = [0.00 0.33 0.60;   % CMOA
         0.85 0.33 0.10;   % cSA
         0.93 0.69 0.13;   % GOA
         0.49 0.18 0.56;   % AOA
         0.47 0.67 0.19;   % NSGA2
         0.30 0.75 0.93;   % MOEAD
         0.00 0.60 0.50;   % NSGA3
         0.55 0.35 0.15];  % KnEA
end


function style_ax(ax, fs)
    if nargin < 2 || isempty(fs); fs = 8.5; end
    if isprop(ax, 'Toolbar') && ~isempty(ax.Toolbar)
        ax.Toolbar.Visible = 'off';
    end
    set(ax, 'FontName','Times New Roman', 'FontSize',fs, 'Box','off', 'TickDir','out', ...
        'LineWidth',0.7);
    grid(ax,'on'); ax.GridLineStyle = ':'; ax.GridAlpha = 0.25; ax.Layer = 'bottom';
end
