function cat = alg_category(alg_name)
% alg_category - 结果存放类别 (对比实验 / 消融实验 分开存放, 互不干扰)
%
% runs/     : 对比实验 (proposed CMOA + 5 基线)
% ablation/ : 消融变体 (CMOA_noXXX 标签) 与设计备选对照 (CMOA_ARB)

    baselines = {'cSA', 'GOA', 'AOA', 'NSGA2', 'MOEAD'};
    if strcmp(alg_name, 'CMOA') || any(strcmp(alg_name, baselines))
        cat = 'runs';
    elseif strncmp(alg_name, 'CMOA_SENS', 9)
        cat = 'sensitivity';
    else
        cat = 'ablation';
    end
end
