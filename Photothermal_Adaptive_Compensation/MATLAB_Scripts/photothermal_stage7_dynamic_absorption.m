
clc;
clear;
close all;

%% STAGE 7: DYNAMIC ABSORPTION AND THERMAL RESPONSE

%% 1. MATERIAL AND GEOMETRY

rho = 2200;               % Density (kg/m^3)
cp = 703;                 % Specific heat (J/kg K)
k = 1.38;                 % Thermal conductivity (W/m K)

D = 0.050;                % Diameter (m)
R = D/2;
L = 0.005;                % Thickness (m)

Tamb = 293.15;            % Ambient temperature (K)

%% 2. LASER PARAMETERS

Pin = 10;                 % Constant incident power (W)
w = 5e-3;                 % Gaussian beam radius (m)

% Absorption changes with time
absorption_values = [0.001 0.005 0.010];

%% 3. OPTICAL PARAMETERS

n0 = 1.45;
dn_dT = 1.0e-5;
alpha = 0.55e-6;

%% 4. THERMAL CONDITIONS

h = 8;
h_edge = 8;

epsilon = 0.85;
sigma = 5.670374e-8;

hrad = 4*epsilon*sigma*Tamb^3;

h_face = h + hrad;
h_edge_total = h_edge + hrad;

%% 5. RADIAL DISCRETISATION

N = 201;

dr = R/N;

r_faces = (0:N)'*dr;

r = (r_faces(1:end-1) + r_faces(2:end))/2;

area = pi*(r_faces(2:end).^2 ...
         - r_faces(1:end-1).^2);

%% 6. TIME INTERVALS

time_intervals = [
       0    500
     500   1000
    1000   1500
];

number_segments = size(time_intervals,1);

%% 7. SOLVER SETTINGS

options = odeset( ...
    'RelTol',1e-7, ...
    'AbsTol',1e-9);

% Initial temperature
T_current = Tamb*ones(N,1);

% Storage
t_all = [];
T_all = [];

%% 8. SIMULATE EACH ABSORPTION STAGE

for j = 1:number_segments

    fprintf('\n========== ABSORPTION STAGE %d ==========\n',j);

    Aabs = absorption_values(j);

    t_start = time_intervals(j,1);
    t_end = time_intervals(j,2);

    % Gaussian laser intensity
    I = (2*Pin/(pi*w^2))*exp(-2*r.^2/w^2);

    % Absorbed heat flux
    q_abs = Aabs*I;

    % Total absorbed power
    P_abs = sum(q_abs.*area);

    fprintf('Incident power = %.2f W\n',Pin);
    fprintf('Absorption = %.2f %%\n',Aabs*100);
    fprintf('Absorbed power = %.6f W\n',P_abs);

    % Time samples within this stage
    t_segment = linspace(t_start,t_end,101);

    % Solve the radial thermal model
    [t_segment,T_segment] = ode15s( ...
        @(tt,TT) radial_rhs_stage7( ...
        tt,TT,N,dr,r_faces,area,q_abs,...
        k,L,rho,cp,h_face,h_edge_total,R,Tamb), ...
        t_segment,T_current,options);

    % Avoid duplicate boundary time points
    if j > 1
        t_segment = t_segment(2:end);
        T_segment = T_segment(2:end,:);
    end

    % Store results
    t_all = [t_all; t_segment];
    T_all = [T_all; T_segment];

    % Carry final temperature into next stage
    T_current = T_segment(end,:)';

end

%% 9. CALCULATE OPTICAL DISTORTION OVER TIME

delta_T = T_all-Tamb;

% Total optical path change
OPD_total = L*(dn_dT+n0*alpha).*delta_T;

% Remove area-weighted piston
area_weights = area(:)'/sum(area);

OPD_piston = OPD_total*area_weights';

OPD_corrected = OPD_total-OPD_piston;

% RMS OPD at each time
OPD_RMS = sqrt(sum( ...
    OPD_corrected.^2.*area_weights,2));

% Convert to nanometres
OPD_RMS_nm = OPD_RMS*1e9;

%% 10. TEMPERATURE RESULTS

T_centre = T_all(:,1);
T_edge = T_all(:,end);

T_mean = T_all*area_weights';

%% 11. ABSORPTION HISTORY

absorption_history = zeros(length(t_all),1);

for i = 1:length(t_all)

    if t_all(i) < 500

        absorption_history(i) = 0.001;

    elseif t_all(i) < 1000

        absorption_history(i) = 0.005;

    else

        absorption_history(i) = 0.010;

    end

end

%% 12. PRINT RESULTS

fprintf('\n========== STAGE 7 FINAL RESULTS ==========\n');

fprintf('Final centre temperature = %.4f K\n',...
    T_centre(end));

fprintf('Final mean temperature = %.4f K\n',...
    T_mean(end));

fprintf('Final edge temperature = %.4f K\n',...
    T_edge(end));

fprintf('Final RMS OPD = %.4f nm\n',...
    OPD_RMS_nm(end));

fprintf('Maximum RMS OPD = %.4f nm\n',...
    max(OPD_RMS_nm));

fprintf('Initial RMS OPD = %.4f nm\n',...
    OPD_RMS_nm(1));

%% 13. PLOT ABSORPTION CHANGE

figure;

stairs(t_all,absorption_history*100,...
    'LineWidth',2);

xlabel('Time (s)');
ylabel('Absorption (%)');

title('Time-Varying Laser Absorption');

ylim([0 1.2]);
grid on;

%% 14. PLOT TEMPERATURE RESPONSE

figure;

plot(t_all,T_centre,'LineWidth',2);
hold on;

plot(t_all,T_mean,'LineWidth',2);

plot(t_all,T_edge,'LineWidth',2);

xlabel('Time (s)');
ylabel('Temperature (K)');

title('Thermal Response to Changing Absorption');

legend('Centre','Area-weighted mean','Edge',...
    'Location','best');

grid on;

%% 15. PLOT RMS OPD RESPONSE

figure;

plot(t_all,OPD_RMS_nm,'LineWidth',2);

xlabel('Time (s)');
ylabel('RMS OPD (nm)');

title('Dynamic Optical Distortion');

grid on;

%% 16. PLOT CENTRE-TO-EDGE TEMPERATURE DIFFERENCE

figure;

plot(t_all,T_centre-T_edge,'LineWidth',2);

xlabel('Time (s)');
ylabel('Temperature difference (K)');

title('Centre-to-Edge Temperature Gradient');

grid on;

%% 17. PLOT OPD AT SELECTED TIMES

selected_times = [0 500 1000 1500];

figure;
hold on;

for j = 1:length(selected_times)

    [~,idx] = min(abs(t_all-selected_times(j)));

    plot(r*1000,OPD_corrected(idx,:)*1e9,...
        'LineWidth',2,...
        'DisplayName',sprintf('t = %d s',selected_times(j)));

end

xlabel('Radial distance (mm)');
ylabel('Piston-removed OPD (nm)');

title('Wavefront Distortion at Selected Times');

legend('Location','best');
grid on;

%% 18. SAVE RESULTS

save('photothermal_stage7_results.mat', ...
    't_all','T_all','OPD_RMS_nm',...
    'OPD_corrected','absorption_history',...
    'T_centre','T_mean','T_edge','r','area');

disp('Stage 7 dynamic absorption results saved successfully.');


%% =========================================================
%  SAVE ALL FIGURES
%  =========================================================

% Create a folder for Stage 7 figures
figureFolder = fullfile(pwd, 'Stage7_Figures');

if ~exist(figureFolder, 'dir')
    mkdir(figureFolder);
end

% Get all open MATLAB figures
figHandles = findall(groot, 'Type', 'figure');

% Sort figures by their figure number
[~, order] = sort([figHandles.Number]);
figHandles = figHandles(order);

% Descriptive names corresponding to the five Stage 7 plots
figureNames = {
    'Stage7_Absorption_History'
    'Stage7_Thermal_Response'
    'Stage7_Dynamic_OPD'
    'Stage7_Temperature_Gradient'
    'Stage7_Wavefront_Profiles'
    };

% Save each figure as editable FIG and high-resolution PNG
for i = 1:min(length(figHandles), length(figureNames))

    fig = figHandles(i);

    % Set figure name
    set(fig, 'Name', figureNames{i}, ...
        'NumberTitle', 'off');

    % Save editable MATLAB figure
    figFile = fullfile(figureFolder, ...
        [figureNames{i}, '.fig']);

    savefig(fig, figFile);

    % Save high-resolution PNG
    pngFile = fullfile(figureFolder, ...
        [figureNames{i}, '.png']);

    exportgraphics(fig, pngFile, ...
        'Resolution', 300);

    fprintf('Saved: %s\n', figureNames{i});

end

fprintf('\nAll Stage 7 figures saved successfully.\n');
fprintf('Figure folder: %s\n', figureFolder);

%% LOCAL THERMAL MODEL FUNCTION

function dTdt = radial_rhs_stage7(~,T,N,dr,...
    r_faces,area,q_abs,k,L,rho,cp,...
    h_face,h_edge_total,R,Tamb)

    dTdt = zeros(N,1);

    for i = 1:N

        Q_laser = q_abs(i)*area(i);

        Q_face = 2*h_face*(T(i)-Tamb)*area(i);

        Q_radial = 0;

        if i > 1

            Q_left = k*L*2*pi*r_faces(i) ...
                *(T(i-1)-T(i))/dr;

            Q_radial = Q_radial+Q_left;

        end

        if i < N

            Q_right = k*L*2*pi*r_faces(i+1) ...
                *(T(i+1)-T(i))/dr;

            Q_radial = Q_radial+Q_right;

        end

        Q_edge = 0;

        if i == N

            Q_edge = h_edge_total*2*pi*R*L ...
                *(T(i)-Tamb);

        end

        thermal_capacity = rho*cp*L*area(i);

        dTdt(i) = (Q_laser+Q_radial ...
            -Q_face-Q_edge)/thermal_capacity;

    end

end
