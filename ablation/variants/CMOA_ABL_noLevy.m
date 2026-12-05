function varargout = CMOA_ABL_noLevy(varargin)
% CMOA_ABL_noLevy - 消融: Levy 重尾跳跃 -> 高斯小步长 (经典随机扰动)
% 其余机制与 CMOA 完全一致
    p = varargin{10};
    p.enable_levy = false;
    varargin{10} = p;
    [varargout{1:nargout}] = CMOA_main(varargin{:});
end
