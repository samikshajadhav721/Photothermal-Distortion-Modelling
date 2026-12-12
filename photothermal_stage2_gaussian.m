
clc;
clear;
close all;

%% 1. Laser parameters

P_in = 10;              % Incident laser power (W)
A_abs = 0.01;           % Absorption fraction
w = 5e-3;               % Gaussian beam radius (m)

%% 2. Spatial coordinates

x = linspace(-0.025,0.025,201);
y = linspace(-0.025,0.025,201);

[X,Y] = meshgrid(x,y);

R = sqrt(X.^2 + Y.^2);

%% 3. Gaussian intensity distribution

I = (2*P_in/(pi*w^2))*exp(-2*R.^2/w^2);

%% 4. Absorbed heat flux

q_abs = A_abs*I;

%% 5. Plot intensity distribution

figure;

surf(X*1000,Y*1000,I,'EdgeColor','none');

xlabel('X position (mm)');
ylabel('Y position (mm)');
zlabel('Laser intensity (W/m^2)');

title('Gaussian Laser Intensity Distribution');

colorbar;
view(45,30);

%% 6. Plot absorbed heat flux

figure;

imagesc(x*1000,y*1000,q_abs);

axis xy equal tight;

xlabel('X position (mm)');
ylabel('Y position (mm)');

title('Absorbed Laser Heat Flux');

colorbar;


%% 7. Numerical integration of absorbed power

P_abs_numerical = trapz(y,trapz(x,q_abs,2));

fprintf('Theoretical absorbed power = %.4f W\n', ...
    P_in*A_abs);

fprintf('Numerical absorbed power = %.4f W\n', ...
    P_abs_numerical);

fprintf('Power integration error = %.6f %%\n', ...
    abs(P_abs_numerical-P_in*A_abs)/(P_in*A_abs)*100);
