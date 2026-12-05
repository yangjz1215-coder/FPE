% generate_load_variants.m - 任务负载泛化地图生成 (R3#2: different task loads)
%
% 空间分布与 Map1 完全一致 (同一用户位置/优先级), 仅任务参数三档
% (相对 Medium 基准: D 80-320 KB / C 0.2-0.6 GHz / DT 2.5-5 s)
%   Light: D∈[40,160]KB   C∈[0.1,0.3]GHz  DT∈[3.5,6.0]s  (轻载, 宽松截止期)
%   Heavy: D∈[160,480]KB  C∈[0.4,0.9]GHz  DT∈[2.0,3.5]s  (重载, 紧截止期)
%
% 输出: maps/Map1_Medium_LightLoad.mat / Map1_Medium_HeavyLoad.mat
%       (experiment_context 会自动优先使用地图内携带的 D/C/DT)

function generate_load_variants()
    maps_dir = fullfile(fileparts(mfilename('fullpath')), '..', 'maps');
    base = load(fullfile(maps_dir, 'Map1_Medium.mat'));
    N_User = base.N_User;

    rng(20261118);   % 负载变体用固定种子 (与地图同等的"固定"地位)

    variants = struct( ...
        'LightLoad', struct('D_lo', 40, 'D_hi', 160, 'C_lo', 0.1, 'C_hi', 0.3, 'DT_lo', 3.5, 'DT_hi', 6.0), ...
        'HeavyLoad', struct('D_lo', 160, 'D_hi', 480, 'C_lo', 0.4, 'C_hi', 0.9, 'DT_lo', 2.0, 'DT_hi', 3.5));

    names = fieldnames(variants);
    for k = 1:numel(names)
        v = variants.(names{k});
        D = ((v.D_hi - v.D_lo) * rand(N_User, 1) + v.D_lo) * 8192;
        C = ((v.C_hi - v.C_lo) * rand(N_User, 1) + v.C_lo) * 1e9;
        DT = (v.DT_hi - v.DT_lo) * rand(N_User, 1) + v.DT_lo;
        out = struct();
        out.User = base.User;
        out.priorities = base.priorities;
        out.N_User = N_User;
        out.Lb = base.Lb; out.Ub = base.Ub;
        out.D = D; out.C = C; out.DT = DT;
        out.load_tag = lower(names{k});
        save(fullfile(maps_dir, ['Map1_Medium_', names{k}, '.mat']), '-struct', 'out');
        fprintf('已生成: Map1_Medium_%s  (D∈[%g,%g]KB C∈[%g,%g]GHz DT∈[%g,%g]s)\n', ...
            names{k}, v.D_lo, v.D_hi, v.C_lo, v.C_hi, v.DT_lo, v.DT_hi);
    end
end
