function generateMaps()
    fprintf('========== 生成固定测试地图 ==========\n');

    Lb = [0, 0];
    Ub = [1000, 1000];
    center = [500, 500];

    % ===== 场景配置表 (v4: 小/中/大三场景独立配置) =====
    % 每个场景有自己的节点规模、任务画像、时延门限、带宽/算力资源与机载电池;
    % 模型常数 (H, alpha0, sigma2, ki, 天线增益) 跨场景一致, 见 experiment_context.
    scenarios = scenario_table();

    map_dir = fullfile(fileparts(mfilename('fullpath')), '..', 'maps');
    if ~exist(map_dir, 'dir')
        mkdir(map_dir);
    end

    for s_idx = 1:numel(scenarios)
        sc = scenarios{s_idx};
        scenario_name = sc.name;
        N_User = sc.N_User;
        N_UAV  = sc.N_UAV;

        fprintf('\n--- 生成场景: %s (%d用户, %dUAV, %dRRH) ---\n', ...
            scenario_name, N_User, N_UAV, sc.N_RRH);

        ratios = [0.25, 0.25, 0.25, 0.25];
        counts = floor(ratios * N_User);
        remainder = N_User - sum(counts);
        extra_indices = randperm(length(ratios), remainder);
        for i = 1:remainder
            counts(extra_indices(i)) = counts(extra_indices(i)) + 1;
        end
        task_levels = [];
        for i = 1:length(ratios)
            task_levels = [task_levels; i * ones(counts(i), 1)];
        end
        priorities = task_levels(randperm(N_User));

        N_RRH = sc.N_RRH;
        N_eRRH = sc.N_eRRH;
        RRH = Lb + (Ub - Lb) .* rand(N_RRH, 2);
        RRH_type = zeros(N_RRH, 1);
        RRH_type(1:N_eRRH) = 1;

        N_eUAV = sc.N_eUAV;
        UAV_type = zeros(N_UAV, 1);
        UAV_type(1:N_eUAV) = 1;

        % 任务画像: D 单位为 bit (KB x 8192 bit), C 为 CPU cycles, DT 为秒
        D  = (sc.D_KB_lo  + (sc.D_KB_hi  - sc.D_KB_lo)  * rand(N_User,1)) * 8192;
        C  = (sc.C_G_lo   + (sc.C_G_hi   - sc.C_G_lo)   * rand(N_User,1)) * 1e9;
        DT =  sc.DT_lo    + (sc.DT_hi    - sc.DT_lo)    * rand(N_User,1);

        % 资源/能量参数随场景一起落盘 (experiment_context 的唯一来源)
        N_CR  = sc.N_CR;   N_CU  = sc.N_CU;   N_CEU = sc.N_CEU;
        N_ERT = sc.N_ERT;  N_EUT = sc.N_EUT;
        B_node   = sc.B_node;      % 单节点总带宽 (Hz) = 并发槽位 x 0.9 MHz
        F_BBU    = sc.F_BBU;       % BBU 池总算力 (Hz)
        E_max    = sc.E_max;       % 单机电池能量预算 (J)
        T_slot   = sc.T_slot;      % 单时隙时长 (s)
        P_hov    = sc.P_hov;       % 悬停功率 (W)
        k_move   = sc.k_move;      % 转移能耗系数 (J/m, 往返按 2 倍计)
        cover_radius = sc.cover_radius;
        RRH_radius   = sc.RRH_radius;
        f_eRRH   = sc.f_eRRH;
        f_eUAV   = sc.f_eUAV;

        save(fullfile(map_dir, sprintf('Map_%s_Config.mat', scenario_name)), ...
            'N_User', 'N_UAV', 'N_RRH', 'N_eRRH', 'N_eUAV', ...
            'RRH', 'RRH_type', 'UAV_type', 'priorities', ...
            'D', 'C', 'DT', 'Lb', 'Ub', 'center', ...
            'N_CR', 'N_CU', 'N_CEU', 'N_ERT', 'N_EUT', ...
            'B_node', 'F_BBU', 'E_max', 'T_slot', 'P_hov', 'k_move', ...
            'cover_radius', 'RRH_radius', 'f_eRRH', 'f_eUAV');

        fprintf('  保存配置: Map_%s_Config.mat  (D=%.0f-%.0fKB, DT=%.1f-%.1f s, E_max=%.0f kJ)\n', ...
            scenario_name, sc.D_KB_lo, sc.D_KB_hi, sc.DT_lo, sc.DT_hi, E_max/1000);
    end

    map_types = {
        1, 'Map1', 'Uniform', '均匀分布';
        2, 'Map2', 'BiCenter', '双中心聚集';
        3, 'Map3', 'EdgeScatter', '边缘散落';
        4, 'Map4', 'SingleCenter', '单中心密集';
        5, 'Map5', 'MultiCenter', '多中心分散'
    };

    for m_idx = 1:size(map_types, 1)
        map_num = map_types{m_idx, 1};
        map_prefix = map_types{m_idx, 2};
        generator_name = map_types{m_idx, 3};
        map_desc = map_types{m_idx, 4};

        fprintf('\n--- 生成地图类型: %s (%s) ---\n', map_prefix, map_desc);

        for s_idx = 1:numel(scenarios)
            scenario_name = scenarios{s_idx}.name;
            N_User = scenarios{s_idx}.N_User;

            switch generator_name
                case 'Uniform'
                    User = Lb + (Ub - Lb) .* rand(N_User, 2);
                case 'BiCenter'
                    User = generateBiCenter(N_User, center, [200, 100]);
                case 'EdgeScatter'
                    User = generateEdgeScatter(N_User, Lb, Ub, center);
                case 'SingleCenter'
                    User = center + 150 * randn(N_User, 2);
                    User = max(0, min(1000, User));
                case 'MultiCenter'
                    User = generateMultiCenter(N_User, center, 4);
            end

            counts = floor([0.25, 0.25, 0.25, 0.25] * N_User);
            remainder = N_User - sum(counts);
            extra_indices = randperm(4, remainder);
            for i = 1:remainder
                counts(extra_indices(i)) = counts(extra_indices(i)) + 1;
            end
            task_levels = [];
            for i = 1:4
                task_levels = [task_levels; i * ones(counts(i), 1)];
            end
            priorities = task_levels(randperm(N_User));

            filename = sprintf('%s_%s.mat', map_prefix, scenario_name);
            if exist(fullfile(map_dir, filename), 'file')
                fprintf('  [%s] %s 已存在, 保留原用户位置\n', scenario_name, filename);
                continue;
            end
            save(fullfile(map_dir, filename), 'User', 'priorities', 'N_User', 'Lb', 'Ub');

            fprintf('  [%s] %s: %s (N_User=%d)\n', scenario_name, map_prefix, filename, N_User);
        end
    end

    fprintf('\n========== 地图生成完成 ==========\n');
    fprintf('地图保存位置: %s\n', map_dir);
    fprintf('\n生成的地图文件:\n');
    dir_files = dir(fullfile(map_dir, 'Map*.mat'));
    for i = 1:length(dir_files)
        fprintf('  - %s\n', dir_files(i).name);
    end
end

function scenarios = scenario_table()
% scenario_table - 小/中/大三场景的差异化配置 (v4)
%
% 设计口径 (三场景严格同构, 仅规模与资源量级不同):
%   1. 单用户带宽固定 0.9 MHz (5 PRB x 180 kHz) -> 节点并发槽位 = B_node / 0.9 MHz
%   2. 槽位总量 = 1.3 x 0.9 x N_User, 即覆盖 90% 用户后仍有约 30% 容量余量,
%      使容量约束真实存在但不主导成功率 (瓶颈回到部署与时延)
%   3. 覆盖半径随节点密度下降 (小场景节点稀疏 -> 半径大), 三场景初始覆盖率均在 80~90%
%   4. E_max 为单时隙能量预算 (含往返转移 + 悬停 + 计算 + 中继),
%      可支撑的最大部署半径: Small 581 m / Medium 625 m / Large 662 m
%       -> 四角 (707 m) 不可达, 电池约束真实生效
%   5. k_move = 20 J/m (5 kg 级多旋翼 300 W 巡航 @ 15 m/s), 往返按 2 倍距离计

    Lb = [0, 0]; Ub = [1000, 1000]; %#ok<NASGU>

    scenarios = {};

    s = struct();
    s.name = 'Small';  s.N_User = 200;  s.N_UAV = 8;  s.N_RRH = 8;  s.N_eRRH = 3;  s.N_eUAV = 3;
    s.D_KB_lo = 40;   s.D_KB_hi = 160;
    s.C_G_lo  = 0.1;  s.C_G_hi  = 0.4;
    s.DT_lo   = 1.5;  s.DT_hi   = 3.0;
    s.N_CR = 14;  s.N_CU = 14;  s.N_CEU = 10;  s.N_ERT = 14;  s.N_EUT = 10;
    s.B_node = 12.6e6;  s.F_BBU = 100e9;
    s.E_max = 27000;    s.T_slot = 15;  s.P_hov = 250;  s.k_move = 20;
    s.cover_radius = 180;  s.RRH_radius = 180;
    s.f_eRRH = 2e9;  s.f_eUAV = 2e9;
    scenarios{end+1} = s;

    s = struct();
    s.name = 'Medium'; s.N_User = 500;  s.N_UAV = 15; s.N_RRH = 10; s.N_eRRH = 4;  s.N_eUAV = 5;
    s.D_KB_lo = 80;   s.D_KB_hi = 320;
    s.C_G_lo  = 0.2;  s.C_G_hi  = 0.6;
    s.DT_lo   = 2.5;  s.DT_hi   = 5.0;
    s.N_CR = 22;  s.N_CU = 22;  s.N_CEU = 15;  s.N_ERT = 22;  s.N_EUT = 15;
    s.B_node = 19.8e6;  s.F_BBU = 50e9;
    s.E_max = 30000;    s.T_slot = 20;  s.P_hov = 250;  s.k_move = 20;
    s.cover_radius = 160;  s.RRH_radius = 160;
    s.f_eRRH = 2e9;  s.f_eUAV = 2e9;
    scenarios{end+1} = s;

    s = struct();
    s.name = 'Large';  s.N_User = 1000; s.N_UAV = 25; s.N_RRH = 12; s.N_eRRH = 5;  s.N_eUAV = 8;
    s.D_KB_lo = 160;  s.D_KB_hi = 480;
    s.C_G_lo  = 0.3;  s.C_G_hi  = 0.8;
    s.DT_lo   = 4.0;  s.DT_hi   = 8.0;
    s.N_CR = 30;  s.N_CU = 30;  s.N_CEU = 21;  s.N_ERT = 30;  s.N_EUT = 21;
    s.B_node = 27.0e6;  s.F_BBU = 60e9;
    s.E_max = 34000;    s.T_slot = 30;  s.P_hov = 250;  s.k_move = 20;
    s.cover_radius = 140;  s.RRH_radius = 140;
    s.f_eRRH = 2e9;  s.f_eUAV = 2e9;
    scenarios{end+1} = s;
end

function User = generateBiCenter(N_User, center, radii)
    User = zeros(N_User, 2);
    half = floor(N_User / 2);
    for i = 1:half
        r = radii(1) * sqrt(rand());
        theta = 2 * pi * rand();
        User(i, :) = center + r * [cos(theta), sin(theta)];
    end
    offset = [200, 0];
    for i = half+1:N_User
        r = radii(2) * sqrt(rand());
        theta = 2 * pi * rand();
        User(i, :) = center + offset + r * [cos(theta), sin(theta)];
    end
    if mod(N_User, 2) == 1
        User(end, :) = center + (rand(1,2) - 0.5) * 100;
    end
    User = max(0, min(1000, User));
end

function User = generateEdgeScatter(N_User, Lb, Ub, center)
    User = zeros(N_User, 2);
    margin = 150;
    n_edge = floor(N_User * 0.7);
    for i = 1:n_edge
        edge = randi(4);
        switch edge
            case 1
                User(i, :) = [Lb(1) + margin + rand() * (Ub(1) - 2*margin), Lb(2) + rand() * (Ub(2) - 2*margin)];
            case 2
                User(i, :) = [Lb(1) + rand() * (Ub(1) - 2*margin), Lb(2) + margin + rand() * (Ub(2) - 2*margin)];
            case 3
                User(i, :) = [Ub(1) - margin - rand() * (Ub(1) - 2*margin), Lb(2) + rand() * (Ub(2) - 2*margin)];
            case 4
                User(i, :) = [Lb(1) + rand() * (Ub(1) - 2*margin), Ub(2) - margin - rand() * (Ub(2) - 2*margin)];
        end
    end
    n_corner = N_User - n_edge;
    corner_size = 100;
    corners = [
        Lb + [0, 0];
        Lb + [Ub(1)-corner_size, 0];
        Lb + [0, Ub(2)-corner_size];
        Ub - [corner_size, corner_size]
    ];
    for i = 1:n_corner
        corner_idx = randi(4);
        User(n_edge + i, :) = corners(corner_idx, :) + rand(1,2) * corner_size;
    end
    User = max(0, min(1000, User));
end

function User = generateMultiCenter(N_User, center, n_centers)
    User = zeros(N_User, 2);
    spacing = 300;
    offsets = zeros(n_centers, 2);
    for c = 1:n_centers
        row = floor((c-1) / 2);
        col = mod(c-1, 2);
        offsets(c, :) = (col - 0.5) * spacing + (row - 0.5) * spacing;
    end
    per_center = floor(N_User / n_centers);
    idx = 1;
    for c = 1:n_centers
        start_idx = (c-1) * per_center + 1;
        end_idx = c * per_center;
        if c == n_centers
            end_idx = N_User;
        end
        cluster_size = length(start_idx:end_idx);
        cluster_center = center + offsets(c, :);
        User(start_idx:end_idx, :) = cluster_center + 80 * randn(cluster_size, 2);
    end
    User = max(0, min(1000, User));
end