
clc;
clear;
close all;

%% =========================================================
%  PHOTOTHERMAL DISTORTION PROJECT
%  STAGE 3: RADIAL HEAT DIFFUSION IN FUSED SILICA
% ==========================================================

%% 1. FUSED SILICA MATERIAL PROPERTIES

rho = 2200;                 % Density (kg/m^3)
cp = 703;                   % Specific heat capacity (J/kg/K)
k = 1.38;                   % Thermal conductivity (W/m/K)

%% 2. OPTICAL WINDOW GEOMETRY

D = 0.050;                  % Diameter (m)
R = D/2;                    % Radius (m)
L = 0.005;                  % Thickness (m)

%% 3. LASER PARAMETERS

P_in = 10;                  % Incident laser power (W)
A_abs = 0.01;               % Absorption fraction
w = 5e-3;                   % Gaussian beam radius (m)

P_abs_theoretical = P_in*A_abs;

%% 4. ENVIRONMENTAL PARAMETERS

T_amb = 293.15;             % Ambient temperature (K)

h = 8;                      % Face convection coefficient
h_edge = 8;                 % Edge convection coefficient

epsilon = 0.85;             % Effective emissivity assumption
sigma = 5.670374e-8;        % Stefan-Boltzmann constant

% Linearised radiation coefficient

h_rad = 4*epsilon*sigma*T_amb^3;

% Combined face and edge heat transfer coefficients

h_face = h + h_rad;
h_edge_total = h_edge + h_rad;

%% 5. RADIAL DISCRETISATION

N = 201;                    % Number of annular cells

dr = R/N;

% Cell boundaries

r_faces = (0:N)*dr;

% Cell centre positions

r = (r_faces(1:end-1) + r_faces(2:end))/2;

% Annular cell areas

area = pi*(r_faces(2:end).^2 ...
         - r_faces(1:end-1).^2);

%% 6. GAUSSIAN LASER HEATING

I = (2*P_in/(pi*w^2))*exp(-2*r.^2/w^2);

% Absorbed heat flux

q_abs = A_abs*I;

% Numerically integrated absorbed power

P_abs_numerical = sum(q_abs.*area);

fprintf('\n========== LASER POWER ==========\n');

fprintf('Theoretical absorbed power = %.5f W\n', ...
    P_abs_theoretical);

fprintf('Numerical absorbed power = %.5f W\n', ...
    P_abs_numerical);

fprintf('Power integration error = %.6f %%\n', ...
    abs(P_abs_numerical-P_abs_theoretical) ...
    /P_abs_theoretical*100);

%% 7. INITIAL TEMPERATURE

T_initial = T_amb*ones(N,1);

%% 8. THERMAL SIMULATION

tspan = [0 1500];

thermal_model = @(t,T) radial_thermal_rhs( ...
    T,r,r_faces,area,dr,R,L,rho,cp,k, ...
    q_abs,h_face,h_edge_total,T_amb);

% Stiff differential equation solver

options = odeset('RelTol',1e-6,'AbsTol',1e-8);

solution = ode15s(thermal_model,tspan, ...
    T_initial,options);

%% 9. TEMPERATURE RESULTS

t_plot = linspace(0,1500,301);

T_matrix = deval(solution,t_plot)';

% Area-weighted mean temperature

T_mean = (T_matrix*area')/sum(area);

% Final temperatures

T_final = T_matrix(end,:);

T_centre = T_final(1);

T_edge = T_final(end);

T_mean_final = T_mean(end);

fprintf('\n========== THERMAL RESULTS ==========\n');

fprintf('Final mean temperature = %.4f K\n', ...
    T_mean_final);

fprintf('Final centre temperature = %.4f K\n', ...
    T_centre);

fprintf('Final outer-cell temperature = %.4f K\n', ...
    T_edge);

fprintf('Centre-to-edge difference = %.4f K\n', ...
    T_centre-T_edge);

fprintf('Maximum temperature rise = %.4f K\n', ...
    max(T_final)-T_amb);

%% 10. FIGURE 1: RADIAL TEMPERATURE PROFILES

figure;

plot(r*1000,T_matrix(1,:),'LineWidth',1.5);

hold on;

plot(r*1000,T_matrix(round(end/4),:), ...
    'LineWidth',1.5);

plot(r*1000,T_matrix(round(end/2),:), ...
    'LineWidth',1.5);

plot(r*1000,T_matrix(end,:), ...
    'LineWidth',2);

xlabel('Radial distance (mm)');
ylabel('Temperature (K)');

title('Radial Temperature Distribution');

legend('Initial','Early','Middle','Final', ...
    'Location','best');

grid on;

%% 11. FIGURE 2: TEMPERATURE EVOLUTION

figure;

plot(t_plot,T_matrix(:,1),'LineWidth',2);

hold on;

plot(t_plot,T_mean,'LineWidth',2);

plot(t_plot,T_matrix(:,end),'LineWidth',2);

xlabel('Time (seconds)');
ylabel('Temperature (K)');

title('Temperature Evolution');

legend('Centre temperature', ...
       'Mean temperature', ...
       'Outer-edge temperature', ...
       'Location','best');

grid on;

%% 12. FIGURE 3: FINAL 2D TEMPERATURE MAP

[x,y] = meshgrid( ...
    linspace(-R,R,201), ...
    linspace(-R,R,201));

radial_distance = sqrt(x.^2+y.^2);

% Interpolate radial temperature onto 2D coordinates

r_interp = [0 r];

T_interp = [T_final(1) T_final];

T_map = interp1(r_interp,T_interp, ...
    radial_distance,'linear','extrap');

% Remove points outside the circular window

T_map(radial_distance > R) = NaN;

figure;

imagesc(x(1,:)*1000,y(:,1)*1000,T_map);

axis xy equal tight;

xlabel('X position (mm)');
ylabel('Y position (mm)');

title('Final Window Temperature Distribution');

colorbar;

%% 13. FIGURE 4: TEMPERATURE RISE

figure;

plot(r*1000,T_final-T_amb,'LineWidth',2);

xlabel('Radial distance (mm)');
ylabel('Temperature rise (K)');

title('Radial Temperature Rise Above Ambient');

grid on;

%% =========================================================
%  14. RADIAL THERMAL MODEL FUNCTION
% ==========================================================

function dTdt = radial_thermal_rhs( ...
    T,r,r_faces,area,dr,R,L,rho,cp,k, ...
    q_abs,h_face,h_edge_total,T_amb)

    N = length(T);

    dTdt = zeros(N,1);

    for i = 1:N

        %% Laser heating

        Q_laser = q_abs(i)*area(i);

        %% Heat loss through both circular faces

        Q_face = 2*h_face*(T(i)-T_amb)*area(i);

        %% Radial heat conduction

        Q_radial = 0;

        % Heat exchange with inner neighbouring cell

        if i > 1

            Q_left = k*L*2*pi*r_faces(i) ...
                *(T(i-1)-T(i))/dr;

            Q_radial = Q_radial + Q_left;

        end

        % Heat exchange with outer neighbouring cell

        if i < N

            Q_right = k*L*2*pi*r_faces(i+1) ...
                *(T(i+1)-T(i))/dr;

            Q_radial = Q_radial + Q_right;

        end

        %% Heat loss through cylindrical outer edge

        Q_edge = 0;

        if i == N

            Q_edge = h_edge_total*2*pi*R*L ...
                *(T(i)-T_amb);

        end

        %% Energy balance

        thermal_capacity = rho*cp*L*area(i);

        dTdt(i) = (Q_laser + Q_radial ...
            - Q_face - Q_edge)/thermal_capacity;

    end

end


%% SAVE STAGE 3 RESULTS FOR STAGE 5

Tamb = T_amb;
t = t_plot;

save('photothermal_stage3_results.mat', ...
    'T_matrix','t','r','area','Tamb','L');

disp('Stage 3 results saved successfully.');
