function root = results_root()
% results_root - 实验结果根目录 (按模型版本隔离, 防止新旧数据混杂)
%
% v2/v3 结果分别保留在 experiments/results 与 experiments/results_v3,
% 模型 v4 (真实化能耗: 往返飞行 + 整时隙悬停 + 电池约束) 的结果写入 results_v4.
    root = fullfile(fileparts(mfilename('fullpath')), 'results_v4');
    if ~exist(root, 'dir'); mkdir(root); end
end
