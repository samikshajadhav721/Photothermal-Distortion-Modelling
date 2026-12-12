
clc;
clear;
close all;

%% MATERIAL AND GEOMETRY

rho = 2200;              % kg/m^3
cp = 703;                % J/(kg K)
k = 1.38;                % W/(m K)

D = 0.050;               % Window diameter (m)
R = D/2;
L = 0.005;               % Window thickness (m)

%% LASER PARAMETERS

Pin = 10;                % Incident laser power (W)
Aabs = 0.01;             % Absorption fraction
w = 5e-3;                % Gaussian beam radius (m)

%% THERMAL CONDITIONS

Tamb = 293.15;           % Ambient temperature (K)

h = 8;                   % Face convection coefficient
h_edge = 8;              % Edge convection coefficient

epsilon = 0.85;
sigma = 5.670374e-8;

hrad = 4*epsilon*sigma*Tamb^3;

h_face = h + hrad;
h_edge_total = h_edge + hrad;

%% SIMULATION SETTINGS

tspan = [0 1500];

options = odeset( ...
    'RelTol',1e-7, ...
    'AbsTol',1e-9);

mesh_values = [51 101 201];

results = zeros(length(mesh_values),5);

%% RUN ALL THREE MESHES

for j = 1:length(mesh_values)

    N = mesh_values(j);

    dr = R/N;

    r_faces = (0:N)'*dr;
    r = (r_faces(1:end-1) + r_faces(2:end))/2;

    area = pi*(r_faces(2:end).^2 ...
             - r_faces(1:end-1).^2);

    %% GAUSSIAN LASER HEATING

    I = (2*Pin/(pi*w^2))*exp(-2*r.^2/w^2);

    q_abs = Aabs*I;

    P_abs = sum(q_abs.*area);

    %% INITIAL TEMPERATURE

    T_initial = Tamb*ones(N,1);

    %% SOLVE RADIAL HEAT EQUATION

    [t,T] = ode15s( ...
        @(t,T) radial_rhs(t,T,N,dr,r_faces,...
        area,r,q_abs,k,L,rho,cp,...
        h_face,h_edge_total,R,Tamb), ...
        tspan,T_initial,options);

    T_final = T(end,:)';

    %% HEAT LOSSES AT FINAL TIME

    P_face_loss = sum( ...
        2*h_face*(T_final-Tamb).*area);

    P_edge_loss = h_edge_total*2*pi*R*L ...
                  *(T_final(end)-Tamb);

    P_loss = P_face_loss + P_edge_loss;

    %% ENERGY BALANCE RESIDUAL

    energy_residual = P_abs - P_loss;

    residual_percent = ...
        100*abs(energy_residual)/P_abs;

    %% RATE OF TEMPERATURE CHANGE

    dTdt = radial_rhs( ...
        t(end),T_final,N,dr,r_faces,...
        area,r,q_abs,k,L,rho,cp,...
        h_face,h_edge_total,R,Tamb);

    net_energy_rate = sum( ...
        rho*cp*L*area.*dTdt);

    %% AREA-WEIGHTED MEAN TEMPERATURE

    T_mean = sum(T_final.*area)/sum(area);

    %% STORE RESULTS

    results(j,:) = [ ...
        N, ...
        T_final(1), ...
        T_mean, ...
        T_final(end), ...
        residual_percent];

    fprintf('\n========== MESH %d ==========\n',N);

    fprintf('Absorbed power       = %.6f W\n',P_abs);
    fprintf('Face heat loss       = %.6f W\n',P_face_loss);
    fprintf('Edge heat loss       = %.6f W\n',P_edge_loss);
    fprintf('Total heat loss      = %.6f W\n',P_loss);

    fprintf('Energy residual      = %.8f W\n',energy_residual);
    fprintf('Energy residual      = %.6f %%\n',residual_percent);

    fprintf('Net energy rate      = %.8f W\n',net_energy_rate);

    fprintf('Centre temperature   = %.4f K\n',T_final(1));
    fprintf('Mean temperature     = %.4f K\n',T_mean);
    fprintf('Edge temperature     = %.4f K\n',T_final(end));

end

%% DISPLAY MESH COMPARISON

fprintf('\n========== MESH CONVERGENCE ==========\n');

fprintf('Cells     Centre(K)    Mean(K)      Edge(K)     Residual(%%)\n');

for j = 1:length(mesh_values)

    fprintf('%3d       %.4f       %.4f       %.4f       %.6f\n',...
        results(j,1),results(j,2),results(j,3),...
        results(j,4),results(j,5));

end

%% DIFFERENCE BETWEEN SUCCESSIVE MESHES

fprintf('\n========== MESH DIFFERENCES ==========\n');

for j = 2:length(mesh_values)

    centre_diff = abs(results(j,2)-results(j-1,2));
    mean_diff = abs(results(j,3)-results(j-1,3));
    edge_diff = abs(results(j,4)-results(j-1,4));

    fprintf('\n%d to %d cells:\n',...
        mesh_values(j-1),mesh_values(j));

    fprintf('Centre difference = %.6f K\n',centre_diff);
    fprintf('Mean difference   = %.6f K\n',mean_diff);
    fprintf('Edge difference   = %.6f K\n',edge_diff);

end

%% LOCAL FUNCTION

function dTdt = radial_rhs(~,T,N,dr,r_faces,...
    area,r,q_abs,k,L,rho,cp,...
    h_face,h_edge_total,R,Tamb)

    dTdt = zeros(N,1);

    for i = 1:N

        Q_laser = q_abs(i)*area(i);

        Q_face = 2*h_face*(T(i)-Tamb)*area(i);

        Q_radial = 0;

        if i > 1

            Q_left = k*L*2*pi*r_faces(i) ...
                *(T(i-1)-T(i))/dr;

            Q_radial = Q_radial + Q_left;

        end

        if i < N

            Q_right = k*L*2*pi*r_faces(i+1) ...
                *(T(i+1)-T(i))/dr;

            Q_radial = Q_radial + Q_right;

        end

        Q_edge = 0;

        if i == N

            Q_edge = h_edge_total*2*pi*R*L ...
                *(T(i)-Tamb);

        end

        thermal_capacity = rho*cp*L*area(i);

        dTdt(i) = (Q_laser + Q_radial ...
                   - Q_face - Q_edge) ...
                   /thermal_capacity;

    end

end
