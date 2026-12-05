function varargout = CMOA_ABL_noPICS(varargin)
% CMOA_ABL_noPICS - 消融: PICS 聚类播种 -> 均匀随机初始化 (标准中性替换)
% 其余机制(ALS/MAPM/SHR/ADAU/GOA/Levy)与 CMOA 完全一致
    p = varargin{10};
    p.enable_pics = false;
    varargin{10} = p;
    [varargout{1:nargout}] = CMOA_main(varargin{:});
end
