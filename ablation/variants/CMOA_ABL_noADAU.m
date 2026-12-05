function varargout = CMOA_ABL_noADAU(varargin)
% CMOA_ABL_noADAU - 消融: 冻结区域锚点 -> 不随档案反馈更新 (静态吸引子)
% 其余机制与 CMOA 完全一致
    p = varargin{10};
    p.enable_adau = false;
    varargin{10} = p;
    [varargout{1:nargout}] = CMOA_main(varargin{:});
end
