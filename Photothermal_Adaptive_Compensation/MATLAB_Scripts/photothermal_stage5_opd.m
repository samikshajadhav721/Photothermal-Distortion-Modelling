clc;
clear;
close all;

%% LOAD STAGE 3 THERMAL RESULTS

load('photothermal_stage3_results.mat');

disp('Stage 3 thermal results loaded successfully.');
%% STAGE 5: THERMO-OPTIC OPD CALCULATION

% Material optical properties
n0 = 1.45;
dn_dT = 1.0e-5;
alpha = 0.55e-6;

% Window thickness
L = 0.005;

% Temperature rise at every radial cell and time
delta_T = T_matrix - Tamb;

% Thermo-optic contribution
OPD_refractive = L*dn_dT.*delta_T;

% Thermal expansion contribution
OPD_expansion = L*n0*alpha.*delta_T;

% Total optical path change
OPD_total = OPD_refractive + OPD_expansion;

% Remove area-weighted piston at every time
area_weights = area(:)'/sum(area);

OPD_piston = OPD_total*area_weights';

OPD_corrected = OPD_total - OPD_piston;

% Calculate RMS OPD at every time
OPD_RMS = sqrt(sum( ...
    OPD_corrected.^2 .* area_weights,2));

% Final-time results
OPD_final = OPD_total(end,:);
OPD_corrected_final = OPD_corrected(end,:);

fprintf('\n========== OPTICAL RESULTS ==========\n');

fprintf('Centre temperature rise = %.4f K\n',...
    delta_T(end,1));

fprintf('Edge temperature rise = %.4f K\n',...
    delta_T(end,end));

fprintf('Centre-to-edge OPD = %.3f nm\n',...
    (OPD_final(1)-OPD_final(end))*1e9);

fprintf('Final RMS OPD = %.3f nm\n',...
    OPD_RMS(end)*1e9);

fprintf('Maximum absolute piston-removed OPD = %.3f nm\n',...
    max(abs(OPD_corrected_final))*1e9);

%% PLOT 1: OPTICAL PATH CHANGE

figure;

plot(r*1000,OPD_final*1e9,'LineWidth',2);

xlabel('Radial distance (mm)');
ylabel('Optical path change (nm)');
title('Thermally Induced Optical Path Change');

grid on;

%% PLOT 2: PISTON-REMOVED OPD

figure;

plot(r*1000,OPD_corrected_final*1e9,'LineWidth',2);

xlabel('Radial distance (mm)');
ylabel('OPD (nm)');
title('Wavefront Distortion After Piston Removal');

grid on;

%% PLOT 3: RMS OPD WITH TIME

figure;

plot(t,OPD_RMS*1e9,'LineWidth',2);

xlabel('Time (s)');
ylabel('RMS OPD (nm)');
title('Evolution of Thermally Induced Wavefront Error');

grid on;
