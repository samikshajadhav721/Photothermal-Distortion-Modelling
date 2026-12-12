
%% STAGE 9.5: OPTICAL PATH DISTORTION ANALYSIS
% Calculate OPD from the dynamic Simulink temperature output.

clearvars -except theta_ts theta_data simOut
clc;
close all;

fprintf('\n============================================\n');
fprintf(' STAGE 9.5: SIMULINK OPD ANALYSIS\n');
fprintf('============================================\n');

%% 1. LOAD MODEL PARAMETERS AND SIMULINK OUTPUT

if ~exist('theta_ts','var')
    error(['Simulink output theta_ts is missing. ', ...
        'Run the Simulink model first.']);
end

load('photothermal_stage9_2_parameters.mat','area');

% Radial grid and geometry
N = 201;
R = 0.025;       % Window radius (m)
L = 0.005;       % Window thickness (m)

% Optical and thermal expansion coefficients
n0 = 1.45;
alpha = 0.55e-6; 
dn_dT = 1e-5;

Tamb = 293.15;   % Ambient temperature (K)

% Obtain temperature data
theta_data = squeeze(theta_ts.Data);
time = theta_ts.Time;

% Ensure temperature matrix is time samples x radial cells
if size(theta_data,2) == N
    % Correct orientation
elseif size(theta_data,1) == N
    theta_data = theta_data.';
else
    error('Unexpected temperature matrix dimensions.');
end

area = area(:);

if numel(area) ~= N
    error('Area vector must contain 201 radial cell areas.');
end

if size(theta_data,1) ~= numel(time)
    error('Temperature and time dimensions do not match.');
end

fprintf('Time samples = %d\n',numel(time));
fprintf('Radial cells = %d\n',N);

%% 2. CONVERT TEMPERATURE RISE INTO OPTICAL PATH CHANGE

% theta_data contains temperature rise above ambient.
% OPL change = L*(dn/dT + n0*alpha)*temperature rise.

OPL_nm = L*(dn_dT + n0*alpha).*theta_data*1e9;

%% 3. REMOVE AREA-WEIGHTED PISTON

% Calculate area-weighted mean OPL at each time sample.
piston_nm = (OPL_nm*area)/sum(area);

% Remove piston from every radial profile.
OPD_nm = bsxfun(@minus,OPL_nm,piston_nm);

%% 4. CALCULATE AREA-WEIGHTED RMS OPD

OPD_RMS_nm = sqrt((OPD_nm.^2*area)/sum(area));

%% 5. FINAL RESULTS

final_OPD = OPD_nm(end,:);

fprintf('\n========== FINAL OPD RESULTS ==========\n');
fprintf('Final RMS OPD = %.4f nm\n',OPD_RMS_nm(end));
fprintf('Maximum absolute OPD = %.4f nm\n', ...
    max(abs(final_OPD)));
fprintf('Final piston contribution = %.4f nm\n', ...
    piston_nm(end));

fprintf('\n========== DYNAMIC OPD RESULTS ==========\n');
fprintf('Maximum RMS OPD = %.4f nm\n',max(OPD_RMS_nm));
fprintf('Initial RMS OPD = %.4f nm\n',OPD_RMS_nm(1));

%% 6. CREATE OUTPUT FOLDERS

outputFolder = fullfile('Figures','Stage9_5');

if ~exist(outputFolder,'dir')
    mkdir(outputFolder);
end

%% 7. PLOT RMS OPD VERSUS TIME

fig1 = figure('Name','Dynamic RMS OPD','Color','w');

plot(time,OPD_RMS_nm,'LineWidth',1.8);
grid on;
xlabel('Time (s)');
ylabel('RMS OPD (nm)');
title('Dynamic RMS Optical Path Difference');

savefig(fig1,fullfile(outputFolder,'Stage9_5_RMS_OPD.fig'));
exportgraphics(fig1, ...
    fullfile(outputFolder,'Stage9_5_RMS_OPD.png'), ...
    'Resolution',300);

%% 8. PLOT FINAL RADIAL OPD PROFILE

r = ((1:N)' - 0.5)*(R/N);

fig2 = figure('Name','Final Radial OPD','Color','w');

plot(r*1000,final_OPD,'LineWidth',1.8);
grid on;
xlabel('Radial Position (mm)');
ylabel('Piston-removed OPD (nm)');
title('Final Radial Optical Path Difference');

savefig(fig2,fullfile(outputFolder,'Stage9_5_Final_OPD_Profile.fig'));
exportgraphics(fig2, ...
    fullfile(outputFolder,'Stage9_5_Final_OPD_Profile.png'), ...
    'Resolution',300);

%% 9. PLOT TEMPERATURE EVOLUTION

centre_T = theta_data(:,1) + Tamb;
mean_T = (theta_data*area)/sum(area) + Tamb;
edge_T = theta_data(:,end) + Tamb;

fig3 = figure('Name','Temperature Evolution','Color','w');

plot(time,centre_T,'LineWidth',1.6);
hold on;
plot(time,mean_T,'LineWidth',1.6);
plot(time,edge_T,'LineWidth',1.6);
grid on;

xlabel('Time (s)');
ylabel('Temperature (K)');
title('Dynamic Temperature Response');
legend('Centre','Area-weighted mean','Edge', ...
    'Location','best');

savefig(fig3,fullfile(outputFolder,'Stage9_5_Temperature_Evolution.fig'));
exportgraphics(fig3, ...
    fullfile(outputFolder,'Stage9_5_Temperature_Evolution.png'), ...
    'Resolution',300);

%% 10. SAVE NUMERICAL RESULTS

save('photothermal_stage9_5_results.mat', ...
    'time','r','area','theta_data','OPL_nm', ...
    'piston_nm','OPD_nm','OPD_RMS_nm', ...
    'centre_T','mean_T','edge_T');

fprintf('\nStage 9.5 completed successfully.\n');
fprintf('Numerical results saved to photothermal_stage9_5_results.mat\n');
fprintf('Figures saved in: %s\n',outputFolder);
