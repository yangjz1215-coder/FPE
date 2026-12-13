function cat = alg_category(alg_name)
% alg_category - 结果存放类别 (对比实验 / 消融实验 分开存放, 互不干扰)
%
% runs/     : 对比实验 (proposed FPE + 6 基线)
% ablation/ : FPE 消融变体 (FPE_noSeed / FPE_noFlow / FPE_noGOA)

    baselines = {'cSA', 'GOA', 'NSGA2', 'MOEAD', 'NSGA3', 'KnEA'};
    if strcmp(alg_name, 'FPE') || any(strcmp(alg_name, baselines))
        cat = 'runs';
    elseif strncmp(alg_name, 'FPE_no', 6)
        cat = 'ablation';
    elseif strncmp(alg_name, 'FPE_SENS', 8)
        cat = 'sensitivity';
    else
        cat = 'ablation';
    end
end
