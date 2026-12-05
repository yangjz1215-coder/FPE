function varargout = CMOA_ABL_noALS(varargin)
% CMOA_ABL_noALS - 消融: ALS 协方差塑形 -> 各向同性标量 sigma 高斯采样 (经典做法)
% 其余机制与 CMOA 完全一致
    p = varargin{10};
    p.enable_als = false;
    varargin{10} = p;
    [varargout{1:nargout}] = CMOA_main(varargin{:});
end
