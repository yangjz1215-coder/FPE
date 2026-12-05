% UserConnect_EnergyAware.m - 基于任务优先级的连接算法
% UAV_type: 0=普通, 1=增强型(eUAV); RRH_type: 0=普通, 1=增强型(eRRH)
%
% 模型 v4 对齐:
%   1. 覆盖半径/节点容量全部从 params 读取 (单一事实来源)
%   2. 电池不可行的 UAV (往返飞行 + 整时隙悬停装不进 E_max) 不参与接入,
%      由 params.usable_mask 传入 -> 形成真实的"最大部署半径"
%   3. 连接判据保持 Yang Algorithm 3 语义: 优先级降序 + 增强节点优先 + 最近距离 + 容量
%   4. 本文件不做速率/能耗计算 (由 UserOffloading 与 calcMEC 统一负责)
function Connect = UserConnect_EnergyAware(User, N_User, RRH, N_RRH, RRH_type, UAV, N_UAV, UAV_type, priorities, E_remaining, E_max, params)

    H = 50;
    D_RRH = 150;
    D_UAV = 150;
    N_CR = 10; N_CU = 8; N_CEU = 6; N_ERT = 10; N_EUT = 5;

    if nargin >= 12 && ~isempty(params)
        if isfield(params, 'cover_radius'); D_UAV = params.cover_radius; end
        if isfield(params, 'RRH_radius');   D_RRH = params.RRH_radius;   end
        if isfield(params, 'H');            H     = params.H;            end
        if isfield(params, 'N_CR');  N_CR  = params.N_CR;  end
        if isfield(params, 'N_CU');  N_CU  = params.N_CU;  end
        if isfield(params, 'N_CEU'); N_CEU = params.N_CEU; end
        if isfield(params, 'N_ERT'); N_ERT = params.N_ERT; end
        if isfield(params, 'N_EUT'); N_EUT = params.N_EUT; end
    end

    Dis_UserRRH = zeros(N_User, N_RRH);
    Dis_UserUAV = zeros(N_User, N_UAV);
    for i = 1:N_User
        Dis_UserRRH(i, :) = sqrt(sum((User(i, :) - RRH) .^ 2, 2));
        Dis_UserUAV(i, :) = sqrt(sum((User(i, :) - UAV) .^ 2, 2) + H^2);
    end

    Connect = zeros(1, N_User);
    Range = [D_RRH*ones(1,N_RRH), D_UAV*ones(1,N_UAV)];

    % 电池不可行的 UAV: 覆盖半径置 0 -> 永不接入 (不消耗悬停/计算/中继能量)
    if isfield(params, 'usable_mask') && numel(params.usable_mask) == N_UAV
        Range(N_RRH + 1:end) = Range(N_RRH + 1:end) .* double(params.usable_mask(:)');
    end

    % DBET 筛选支持: 仅处理采样子集
    if isfield(params, 'screen_idx') && ~isempty(params.screen_idx)
        user_list = params.screen_idx(:)';
    else
        user_list = 1:N_User;
    end
    [~, index] = sort(priorities(user_list), 'descend');
    index = user_list(index);
    Dis = [Dis_UserRRH, Dis_UserUAV];

    UAV_type_converted = zeros(size(UAV_type));
    UAV_type_converted(UAV_type == 1) = 1;
    types = [RRH_type(:)', UAV_type_converted(:)'];

    for i = 1:numel(index)
        user = index(i);
        ES_index = find(types == 1);
        valid_index = ES_index(Dis(user, ES_index) <= Range(ES_index));

        if ~isempty(valid_index)
            tmpDist = Dis(user, valid_index);
            [~, tindex] = sort(tmpDist);

            for kk = 1:length(valid_index)
                j = valid_index(tindex(kk));
                if j <= N_RRH
                    if sum(Connect == j) < N_CR && sum(Connect == j) < N_ERT
                        Connect(user) = j;
                        break;
                    end
                else
                    if sum(Connect == j) < N_CEU && sum(Connect == j) < N_EUT
                        Connect(user) = j;
                        break;
                    end
                end
            end
        end

        if Connect(user) == 0
            tmp_dis = Dis(user, :);
            tmp_dis(types == 1) = Inf;
            [~, tmp_index] = sort(tmp_dis);

            for k = 1:N_RRH + N_UAV
                j = tmp_index(k);
                if tmp_dis(j) <= Range(j)
                    if j <= N_RRH
                        if sum(Connect == j) < N_CR
                            Connect(user) = j;
                            break;
                        end
                    else
                        if sum(Connect == j) < N_CU
                            Connect(user) = j;
                            break;
                        end
                    end
                end
            end
        end
    end
end
