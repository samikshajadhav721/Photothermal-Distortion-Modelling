
clc;
clear;
close all;

%% STAGE 6: LASER POWER AND ABSORPTION SENSITIVITY

%% 1. MATERIAL AND GEOMETRY

rho = 2200;
cp = 703;
k = 1.38;

D = 0.050;
R = D/2;
L = 0.005;

Tamb = 293.15;

%% 2. OPTICAL PARAMETERS

n0 = 1.45;
dn_dT = 1.0e-5;
alpha = 0.55e-6;

%% 3. LASER CASES

Pin_values = [10 10 10 50 100 100];

absorption_values = [ ...
    0.001 0.005 0.010 0.010 0.010 0.001];

case_labels = { ...
    '10 W, 0.1%', ...
    '10 W, 0.5%', ...
    '10 W, 1.0%', ...
    '50 W, 1.0%', ...
    '100 W, 1.0%', ...
    '100 W, 0.1%'};

number_cases = length(Pin_values);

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

%% 6. SIMULATION TIME

tspan = linspace(0,1500,301);

T_initial = Tamb*ones(N,1);

options = odeset( ...
    'RelTol',1e-7, ...
    'AbsTol',1e-9);

%% 7. RESULT STORAGE

absorbed_power_results = zeros(number_cases,1);

centre_temperature = zeros(number_cases,1);
mean_temperature = zeros(number_cases,1);
edge_temperature = zeros(number_cases,1);

rms_OPD_nm = zeros(number_cases,1);
centre_edge_OPD_nm = zeros(number_cases,1);

energy_residual_percent = zeros(number_cases,1);

%% 8. RUN ALL LASER CASES

for j = 1:number_cases

    Pin = Pin_values(j);
    Aabs = absorption_values(j);

    %% Gaussian laser intensity

    I = (2*Pin/(pi*(5e-3)^2))*exp(-2*r.^2/(5e-3)^2);

    q_abs = Aabs*I;

    P_abs = sum(q_abs.*area);

    %% Solve thermal model

    [t,T] = ode15s( ...
        @(t,T) radial_rhs_stage6( ...
        t,T,N,dr,r_faces,area,q_abs,...
        k,L,rho,cp,h_face,h_edge_total,R,Tamb), ...
        tspan,T_initial,options);

    T_final = T(end,:)';

    %% Temperature results

    centre_temperature(j) = T_final(1);

    mean_temperature(j) = ...
        sum(T_final.*area)/sum(area);

    edge_temperature(j) = T_final(end);

    %% Optical path change

    delta_T = T_final-Tamb;

    OPD = L*(dn_dT+n0*alpha)*delta_T;

    %% Remove area-weighted piston

    OPD_mean = sum(OPD.*area)/sum(area);

    OPD_corrected = OPD-OPD_mean;

    %% RMS optical path difference

    OPD_RMS = sqrt( ...
        sum(OPD_corrected.^2.*area)/sum(area));

    rms_OPD_nm(j) = OPD_RMS*1e9;

    %% Centre-to-edge optical path difference

    centre_edge_OPD_nm(j) = ...
        (OPD(1)-OPD(end))*1e9;

    %% Energy balance

    P_face_loss = sum( ...
        2*h_face*(T_final-Tamb).*area);

    P_edge_loss = h_edge_total*2*pi*R*L ...
                  *(T_final(end)-Tamb);

    P_loss = P_face_loss+P_edge_loss;

    energy_residual_percent(j) = ...
        100*abs(P_abs-P_loss)/P_abs;

    absorbed_power_results(j) = P_abs;

    %% Display individual case

    fprintf('\n========== CASE %d ==========\n',j);

    fprintf('Incident power       = %.2f W\n',Pin);
    fprintf('Absorption           = %.2f %%\n',Aabs*100);
    fprintf('Absorbed power       = %.6f W\n',P_abs);

    fprintf('Centre temperature   = %.4f K\n',...
        centre_temperature(j));

    fprintf('Mean temperature     = %.4f K\n',...
        mean_temperature(j));

    fprintf('Edge temperature     = %.4f K\n',...
        edge_temperature(j));

    fprintf('RMS OPD              = %.4f nm\n',...
        rms_OPD_nm(j));

    fprintf('Centre-edge OPD      = %.4f nm\n',...
        centre_edge_OPD_nm(j));

    fprintf('Energy residual      = %.4f %%\n',...
        energy_residual_percent(j));

end

%% 9. RESULTS TABLE

Results = table( ...
    Pin_values(:), ...
    absorption_values(:)*100, ...
    absorbed_power_results, ...
    centre_temperature, ...
    mean_temperature, ...
    edge_temperature, ...
    rms_OPD_nm, ...
    centre_edge_OPD_nm, ...
    energy_residual_percent, ...
    'VariableNames',{ ...
    'IncidentPower_W', ...
    'Absorption_percent', ...
    'AbsorbedPower_W', ...
    'CentreTemperature_K', ...
    'MeanTemperature_K', ...
    'EdgeTemperature_K', ...
    'RMS_OPD_nm', ...
    'CentreEdge_OPD_nm', ...
    'EnergyResidual_percent'});

fprintf('\n========== COMPLETE SENSITIVITY RESULTS ==========\n');

disp(Results);

%% 10. PLOT RMS OPD FOR ALL CASES

figure;

bar(rms_OPD_nm);

xticks(1:number_cases);
xticklabels(case_labels);
xtickangle(30);

ylabel('RMS OPD (nm)');
xlabel('Laser condition');

title('Sensitivity of Optical Distortion to Laser Conditions');

grid on;

%% 11. PLOT RMS OPD AGAINST ABSORBED POWER

figure;

plot(absorbed_power_results,rms_OPD_nm,...
    'o','MarkerSize',8,'LineWidth',2);

xlabel('Absorbed laser power (W)');
ylabel('RMS OPD (nm)');

title('RMS Optical Distortion vs Absorbed Power');

grid on;

%% 12. SAVE RESULTS

save('photothermal_stage6_results.mat', ...
    'Results','Pin_values','absorption_values',...
    'absorbed_power_results','rms_OPD_nm');

disp('Stage 6 sensitivity results saved successfully.');

%% LOCAL THERMAL MODEL FUNCTION

function dTdt = radial_rhs_stage6(~,T,N,dr,...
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
