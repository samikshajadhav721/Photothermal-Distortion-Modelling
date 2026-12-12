
%% ============================================================
% STAGE 9.2: THERMAL PLANT PARAMETER INITIALISATION
% Photothermal Distortion and Adaptive Compensation
%
% Creates a 201-state radial finite-volume thermal model.
% The resulting matrices are used by a Simulink State-Space block.
%% ============================================================

clc;
clear;
close all;

fprintf('\n============================================\n');
fprintf(' STAGE 9.2: THERMAL PLANT INITIALISATION\n');
fprintf('============================================\n\n');

%% 1. GEOMETRY

R = 0.025;                 % Window radius (m)
L = 0.005;                 % Window thickness (m)
D = 2*R;                   % Window diameter (m)

N = 201;                   % Number of radial cells

rho = 2200;                % Density (kg/m^3)
cp = 703;                  % Specific heat (J/kg/K)
k = 1.38;                  % Thermal conductivity (W/m/K)

Tamb = 293.15;             % Ambient temperature (K)

%% 2. LASER PARAMETERS

Pin = 10;                  % Incident laser power (W)
w = 0.005;                 % Gaussian beam radius (m)

Aabs_nominal = 0.01;       % Nominal absorption fraction

%% 3. THERMAL BOUNDARY PARAMETERS

h_face = 8;                % Face convection coefficient
h_edge = 8;                % Edge convection coefficient

epsilon = 0.85;

sigma = 5.670374419e-8;    % Stefan-Boltzmann constant

hrad = 4*epsilon*sigma*Tamb^3;

h_face_total = h_face + hrad;
h_edge_total = h_edge + hrad;

%% 4. RADIAL FINITE-VOLUME GRID

r_edges = linspace(0,R,N+1)';

dr = R/N;

r = 0.5*(r_edges(1:end-1) + r_edges(2:end));

area = pi*(r_edges(2:end).^2 - r_edges(1:end-1).^2);

volume = area*L;

thermal_capacity = rho*cp*volume;

%% 5. CONSTRUCT THERMAL CONDUCTANCE MATRIX

% Kthermal represents conductive and environmental heat losses.
% Units: W/K.

Kthermal = zeros(N,N);

% Radial conduction between neighbouring annular cells.
for i = 1:N-1

    interface_radius = r_edges(i+1);

    centre_distance = r(i+1)-r(i);

    interface_area = 2*pi*interface_radius*L;

    G = k*interface_area/centre_distance;

    Kthermal(i,i) = Kthermal(i,i) - G;
    Kthermal(i+1,i+1) = Kthermal(i+1,i+1) - G;

    Kthermal(i,i+1) = Kthermal(i,i+1) + G;
    Kthermal(i+1,i) = Kthermal(i+1,i) + G;

end

% Heat loss through both exposed faces.
for i = 1:N

    Gface = 2*h_face_total*area(i);

    Kthermal(i,i) = Kthermal(i,i) - Gface;

end

% Heat loss through the cylindrical outer edge.
Gedge = h_edge_total*2*pi*R*L;

Kthermal(N,N) = Kthermal(N,N) - Gedge;

%% 6. CONSTRUCT STATE-SPACE MATRICES

% State:
% x = temperature rise above ambient (K)
%
% Input:
% u = total absorbed laser power (W)
%
% State equation:
% dx/dt = A*x + B*u

A = diag(1./thermal_capacity)*Kthermal;

% Exact Gaussian power fraction absorbed by each annular cell.
% The fractions sum to approximately one because the beam is
% much smaller than the optical window radius.

power_fraction = exp(-2*r_edges(1:end-1).^2/w^2) ...
               - exp(-2*r_edges(2:end).^2/w^2);

power_fraction = power_fraction/sum(power_fraction);

B = power_fraction./thermal_capacity;

% Output is the complete temperature-rise vector.
C = eye(N);

Dss = zeros(N,1);

%% 7. INITIAL CONDITIONS

theta_initial = zeros(N,1);

%% 8. NOMINAL ABSORPTION SCHEDULE

absorption_schedule = [0.001 0.005 0.010];

absorbed_power_schedule = Pin*absorption_schedule;

%% 9. NOMINAL PHYSICAL CHECKS

mass = rho*pi*R^2*L;

heat_capacity_total = mass*cp;

fprintf('========== GEOMETRY ==========\n');
fprintf('Window radius             = %.3f mm\n',R*1000);
fprintf('Window thickness          = %.3f mm\n',L*1000);
fprintf('Number of radial cells    = %d\n',N);
fprintf('Radial cell width         = %.6f mm\n',dr*1000);

fprintf('\n========== MATERIAL ==========\n');
fprintf('Density                   = %.2f kg/m^3\n',rho);
fprintf('Specific heat             = %.2f J/kg/K\n',cp);
fprintf('Thermal conductivity      = %.3f W/m/K\n',k);
fprintf('Total heat capacity       = %.4f J/K\n',heat_capacity_total);

fprintf('\n========== HEAT TRANSFER ==========\n');
fprintf('Radiation coefficient     = %.5f W/m^2/K\n',hrad);
fprintf('Face total coefficient    = %.5f W/m^2/K\n',h_face_total);
fprintf('Edge total coefficient    = %.5f W/m^2/K\n',h_edge_total);

fprintf('\n========== LASER ==========\n');
fprintf('Incident power            = %.2f W\n',Pin);
fprintf('Beam radius               = %.2f mm\n',w*1000);
fprintf('Nominal absorption        = %.3f %%\n',100*Aabs_nominal);
fprintf('Nominal absorbed power    = %.5f W\n',Pin*Aabs_nominal);

fprintf('\n========== STATE-SPACE ==========\n');
fprintf('A matrix dimensions       = %d x %d\n',size(A,1),size(A,2));
fprintf('B matrix dimensions       = %d x %d\n',size(B,1),size(B,2));
fprintf('C matrix dimensions       = %d x %d\n',size(C,1),size(C,2));
fprintf('D matrix dimensions       = %d x %d\n',size(Dss,1),size(Dss,2));

fprintf('Gaussian power fraction   = %.12f\n',sum(power_fraction));

fprintf('Maximum real eigenvalue  = %.8e 1/s\n', ...
    max(real(eig(A))));

%% 10. VERIFY MATRIX STABILITY

if max(real(eig(A))) < 0
    fprintf('\nTHERMAL MODEL STABILITY: PASS\n');
else
    warning('Thermal state-space matrix is not asymptotically stable.');
end

%% 11. SAVE PARAMETERS

save('photothermal_stage9_2_parameters.mat', ...
    'A','B','C','Dss', ...
    'R','L','D','N','dr','r','r_edges','area', ...
    'rho','cp','k','Tamb','Pin','w', ...
    'epsilon','sigma','hrad', ...
    'h_face','h_edge','h_face_total','h_edge_total', ...
    'thermal_capacity','heat_capacity_total', ...
    'power_fraction','Aabs_nominal', ...
    'absorption_schedule','absorbed_power_schedule', ...
    'theta_initial');

fprintf('\nParameter file saved successfully.\n');
fprintf('photothermal_stage9_2_parameters.mat\n');

fprintf('\nSTAGE 9.2 INITIALISATION COMPLETE.\n');
