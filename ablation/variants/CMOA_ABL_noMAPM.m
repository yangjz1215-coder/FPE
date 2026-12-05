function varargout = CMOA_ABL_noMAPM(varargin)
% CMOA_ABL_noMAPM - 消融: 多区域组合 -> 单区域单吸引子 (经典单种群退化)
% 其余机制与 CMOA 完全一致
    p = varargin{10};
    p.enable_mapm = false;
    varargin{10} = p;
    [varargout{1:nargout}] = CMOA_main(varargin{:});
end
