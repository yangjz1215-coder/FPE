function varargout = CMOA_ABL_full(varargin)
% CMOA_ABL_full - 消融基准: 与对比实验中的 CMOA 完全一致 (全机制开启)
% 说明: 模型/场景参数由外部 experiment_context 注入; 本文件只做消融身份标识
    [varargout{1:nargout}] = CMOA_main(varargin{:});
end
