
function OPD_nm = photothermal_opd_function(theta)
% PHOTOTHERMAL OPD CALCULATION
% Input:
%   theta  - 201x1 temperature rise (K)
% Output:
%   OPD_nm - 201x1 piston-removed OPD (nm)

% Optical parameters
L = 0.005;
dn_dT = 1.0e-5;
n0 = 1.45;
alpha = 0.55e-6;

% Fixed dimensions
N = 201;

% Area weights (load once when function is initialized)
persistent area_weights

if isempty(area_weights)
    S = load('photothermal_stage9_2_parameters.mat');
    area_weights = S.area;
end

% Ensure column-vector input
theta = reshape(theta,N,1);

% Optical path change in nm
OPL_nm = L*(dn_dT+n0*alpha).*theta*1e9;

% Area-weighted piston
piston_nm = sum(area_weights.*OPL_nm)/sum(area_weights);

% Piston-removed OPD
OPD_nm = OPL_nm-piston_nm;

end

