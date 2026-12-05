function varargout = CMOA_ABL_noGOA(varargin)
% CMOA_ABL_noGOA - 消融: 关闭 GOA U/V/Turn 全局逃逸 -> 纯区域模型采样
% 其余机制与 CMOA 完全一致
    p = varargin{10};
    p.enable_goa = false;
    varargin{10} = p;
    [varargout{1:nargout}] = CMOA_main(varargin{:});
end
