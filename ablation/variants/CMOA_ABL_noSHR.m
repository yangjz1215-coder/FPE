function varargout = CMOA_ABL_noSHR(varargin)
% CMOA_ABL_noSHR - 消融: 去除 SHR 肩部区域 -> 标准 U/L/E 三区域组合
% 其余机制与 CMOA 完全一致
    p = varargin{10};
    p.enable_sh = false;
    varargin{10} = p;
    [varargout{1:nargout}] = CMOA_main(varargin{:});
end
