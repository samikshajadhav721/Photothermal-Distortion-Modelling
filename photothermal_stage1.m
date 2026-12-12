
clc;
clear;
close all;

%% 1. Physical properties of fused silica

rho = 2200;             % Density (kg/m^3)
cp = 703;               % Specific heat capacity (J/kg/K)

D = 0.050;              % Window diameter (m)
r = D/2;                % Window radius (m)
L = 0.005;              % Window thickness (m)

%% 2. Calculate mass and heat capacity

V = pi*r^2*L;           % Volume (m^3)
m = rho*V;              % Mass (kg)
C = m*cp;               % Heat capacity (J/K)

%% 3. Laser parameters

P_in = 10;              % Incident laser power (W)
A_abs = 0.01;            % Absorption fraction

P_abs = P_in*A_abs;     % Absorbed power (W)

%% 4. Ambient and thermal parameters

T_amb = 293.15;         % Ambient temperature (K)

A_surface = 2*pi*r^2 + 2*pi*r*L;

h = 8;                  % Natural convection coefficient
epsilon = 0.85;         % Assumed effective emissivity
sigma = 5.670374e-8;    % Stefan-Boltzmann constant

G_conv = h*A_surface;

G_rad = 4*epsilon*sigma*A_surface*T_amb^3;

G = G_conv + G_rad;

%% 5. Calculate equilibrium and time constant

T_eq = T_amb + P_abs/G;

tau = C/G;

%% 6. Solve thermal differential equation

tspan = [0 1500];

T_initial = T_amb;

thermal_model = @(t,T) ...
    (P_abs - G*(T-T_amb))/C;

[t,T] = ode45(thermal_model,tspan,T_initial);

%% 7. Display results

fprintf('Window mass = %.5f kg\n',m);
fprintf('Heat capacity = %.3f J/K\n',C);

fprintf('Absorbed power = %.3f W\n',P_abs);

fprintf('Convection conductance = %.5f W/K\n',G_conv);
fprintf('Radiation conductance = %.5f W/K\n',G_rad);
fprintf('Total conductance = %.5f W/K\n',G);

fprintf('Thermal time constant = %.2f seconds\n',tau);
fprintf('Predicted equilibrium temperature = %.2f K\n',T_eq);

%% 8. Plot temperature response

figure;

plot(t,T,'LineWidth',2);

hold on;

yline(T_eq,'--r','Equilibrium temperature');

xlabel('Time (seconds)');
ylabel('Window temperature (K)');

title('Photothermal Temperature Response');

grid on;
legend('Window temperature','Equilibrium temperature');
