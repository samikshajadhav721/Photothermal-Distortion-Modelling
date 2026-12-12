
%% ================================================================
%  STAGE 8.11: MODEL UNCERTAINTY STUDY
%
%  Project:
%  Photothermal Distortion Modelling and Adaptive Compensation
%  in Precision Optical Components
%
%  Purpose:
%  Investigate how uncertainty in absorption, thermal conductivity,
%  and thermo-optic coefficient affects deformable-mirror correction.
%
%  Actuator command history:
%  Selects the 5 nm/s slew-rate case from Stage 8.8.
%
%  Outputs:
%  - Uncertainty comparison
%  - RMS residual OPD histories
%  - Final temperature profiles
%  - Final residual OPD profiles
%  - .fig and 300-DPI .png figures
%  - MAT results file
%% ================================================================

clc;
clear;
close all;

fprintf('\n========================================\n');
fprintf(' STAGE 8.11: MODEL UNCERTAINTY STUDY\n');
fprintf('========================================\n');

%% 1. LOAD STAGE 8.8 RESULTS

input_file = 'photothermal_stage8_8_results.mat';

if ~isfile(input_file)
    error('Cannot find %s. Place it in the current MATLAB folder.', ...
        input_file);
end

S = load(input_file);

required_variables = {'F','actual_commands_nm','time'};

for i = 1:numel(required_variables)
    if ~isfield(S,required_variables{i})
        error('Required variable "%s" is missing from the MAT file.', ...
            required_variables{i});
    end
end

F = S.F;
actual_commands_nm = S.actual_commands_nm;
time = S.time(:);

fprintf('Stage 8.8 actuator model loaded.\n');

%% 2. SELECT ACTUATOR COMMAND HISTORY

% Stage 8.8 slew-rate sequence:
% [0.5 1 2 5 10] nm/s

slew_rate_sequence = [0.5 1 2 5 10];
selected_slew_rate = 5;

if ndims(actual_commands_nm) == 3

    number_of_histories = size(actual_commands_nm,3);

    if number_of_histories ~= numel(slew_rate_sequence)
        error(['Expected five actuator histories, but found %d. ' ...
            'Check the Stage 8.8 output file.'],number_of_histories);
    end

    selected_index = find(slew_rate_sequence == selected_slew_rate,1);

    actual_commands_nm = actual_commands_nm(:,:,selected_index);

    fprintf('\nSelected actuator history:\n');
    fprintf('Slew-rate limit = %.2f nm/s\n',selected_slew_rate);
    fprintf('History index = %d\n',selected_index);

elseif ndims(actual_commands_nm) == 2

    fprintf('\nStage 8.8 file contains one actuator history.\n');

else

    error('Unexpected actuator command array dimensions.');

end

%% 3. DIMENSION CHECKS

[Nradial,Nactuators] = size(F);

fprintf('\n========== MODEL DIMENSIONS ==========\n');
fprintf('Radial cells = %d\n',Nradial);
fprintf('Actuators = %d\n',Nactuators);
fprintf('Time samples = %d\n',numel(time));

fprintf('F dimensions: ');
disp(size(F));

fprintf('Command dimensions: ');
disp(size(actual_commands_nm));

fprintf('Time step = %.6f seconds\n',mean(diff(time)));

assert(size(actual_commands_nm,1) == Nactuators, ...
    'Number of actuator commands does not match F.');

assert(size(actual_commands_nm,2) == numel(time), ...
    'Number of command samples does not match time samples.');

assert(size(F,1) == 201, ...
    'Expected 201 radial cells.');

assert(all(isfinite(F(:))), ...
    'Influence matrix contains invalid values.');

assert(all(isfinite(actual_commands_nm(:))), ...
    'Actuator commands contain invalid values.');

dt_values = diff(time);

assert(max(abs(dt_values-mean(dt_values))) < 1e-8, ...
    'Time vector is not uniformly sampled.');

dt = mean(dt_values);

%% 4. PHYSICAL PARAMETERS

% Optical window geometry

R = 0.025;             % Radius (m)
L = 0.005;             % Thickness (m)

% Fused silica approximate material properties

rho = 2200;            % Density (kg/m^3)
cp = 703;              % Specific heat (J/kg/K)

k_nominal = 1.38;      % Thermal conductivity (W/m/K)

alpha = 0.55e-6;       % Thermal expansion coefficient (1/K)

dn_dT_nominal = 1e-5;  % Thermo-optic coefficient (1/K)

n0 = 1.45;             % Refractive index

% Environmental parameters

Tamb = 293.15;         % Ambient temperature (K)

h = 8;                 % Convection coefficient (W/m^2/K)

epsilon = 0.85;        % Emissivity

sigma = 5.670374e-8;   % Stefan-Boltzmann constant

hrad = 4*epsilon*sigma*Tamb^3;

h_face = h + hrad;
h_edge = h + hrad;

% Laser parameters

Pin = 10;              % Incident laser power (W)

w = 0.005;             % Gaussian beam radius (m)

% Absorption schedule

absorption_schedule = [0.001 0.005 0.010];

% Time boundaries

segment_boundaries = [0 500 1000 1500];

assert(abs(time(1)-segment_boundaries(1)) < 1e-8);
assert(abs(time(end)-segment_boundaries(end)) < 1e-8);

%% 5. RADIAL FINITE-VOLUME GRID

dr = R/Nradial;

radial_edges = linspace(0,R,Nradial+1)';

r = 0.5*(radial_edges(1:end-1)+radial_edges(2:end));

area = pi*(radial_edges(2:end).^2-radial_edges(1:end-1).^2);

area = area(:);

weights = area/sum(area);

% Thermal capacity of each annular cell

cell_capacity = rho*cp*L*area;

% Conductance between adjacent radial cells

interface_radius = radial_edges(2:end-1);

radial_conductance = ...
    k_nominal*L*2*pi*interface_radius/dr;

%% 6. GAUSSIAN LASER INTENSITY

I_radial = (2*Pin/(pi*w^2))*exp(-2*r.^2/w^2);

fprintf('\n========== LASER PARAMETERS ==========\n');

fprintf('Incident laser power = %.2f W\n',Pin);
fprintf('Beam radius = %.3f mm\n',w*1e3);

fprintf('Peak intensity = %.3f W/m^2\n',I_radial(1));

%% 7. UNCERTAINTY CASE DEFINITIONS

case_names = [
    "Nominal"
    "Absorption -20%"
    "Absorption +20%"
    "Conductivity -20%"
    "Conductivity +20%"
    "Thermo-optic -20%"
    "Thermo-optic +20%"
    "Combined uncertainty"
];

number_of_cases = numel(case_names);

absorption_scale = [
    1.0
    0.8
    1.2
    1.0
    1.0
    1.0
    1.0
    1.2
];

conductivity_scale = [
    1.0
    1.0
    1.0
    0.8
    1.2
    1.0
    1.0
    0.8
];

thermo_optic_scale = [
    1.0
    1.0
    1.0
    1.0
    1.0
    0.8
    1.2
    1.2
];

%% 8. CALCULATE NOMINAL MIRROR OPD

% F is 201 x 9.
% Commands are 9 x 60001.
%
% Matrix multiplication produces 201 x 60001.
% Transpose produces 60001 x 201.

mirror_OPD_nm = (2*F*actual_commands_nm)';

fprintf('\n========== MIRROR DIMENSION CHECK ==========\n');

fprintf('Mirror OPD dimensions: %d x %d\n', ...
    size(mirror_OPD_nm,1),size(mirror_OPD_nm,2));

assert(isequal(size(mirror_OPD_nm), ...
    [numel(time),Nradial]), ...
    'Mirror OPD dimensions are incorrect.');

% Remove global piston from the mirror contribution.

mirror_piston = mirror_OPD_nm*weights;

mirror_OPD_nm = mirror_OPD_nm - mirror_piston*ones(1,Nradial);

%% 9. INITIALISE OUTPUT ARRAYS

RMS_history_nm = zeros(numel(time),number_of_cases);

maximum_RMS_nm = zeros(number_of_cases,1);

final_RMS_nm = zeros(number_of_cases,1);

maximum_temperature_K = zeros(number_of_cases,1);

final_centre_temperature_K = zeros(number_of_cases,1);

final_mean_temperature_K = zeros(number_of_cases,1);

final_edge_temperature_K = zeros(number_of_cases,1);

correction_percent = zeros(number_of_cases,1);

final_temperature_profiles = zeros(number_of_cases,Nradial);

final_residual_profiles = zeros(number_of_cases,Nradial);

%% 10. SOLVE ALL UNCERTAINTY CASES

fprintf('\n========================================\n');
fprintf(' STARTING MODEL UNCERTAINTY SIMULATIONS\n');
fprintf('========================================\n');

ode_options = odeset( ...
    'RelTol',1e-6, ...
    'AbsTol',1e-8);

for c = 1:number_of_cases

    fprintf('\n----------------------------------------\n');
    fprintf('CASE %d: %s\n',c,case_names(c));
    fprintf('----------------------------------------\n');

    % Actual uncertain parameters

    absorption_actual = absorption_schedule*absorption_scale(c);

    k_actual = k_nominal*conductivity_scale(c);

    dn_dT_actual = dn_dT_nominal*thermo_optic_scale(c);

    fprintf('Absorption scale = %.2f\n',absorption_scale(c));

    fprintf('Actual conductivity = %.4f W/(m K)\n',k_actual);

    fprintf('Actual dn/dT = %.4e K^-1\n',dn_dT_actual);

    % Case-specific thermal parameters

    P.k = k_actual;
    P.rho = rho;
    P.cp = cp;
    P.L = L;
    P.R = R;
    P.Tamb = Tamb;
    P.h_face = h_face;
    P.h_edge = h_edge;
    P.Pin = Pin;
    P.w = w;
    P.r = r;
    P.area = area;
    P.cell_capacity = cell_capacity;

    P.radial_edges = radial_edges;
    P.N = Nradial;

    % Allocate temperature history

    T_history = zeros(numel(time),Nradial);

    % Initial condition

    T_initial = Tamb*ones(Nradial,1);

    %% 10A. THERMAL SEGMENT 1, 2 AND 3

    for segment = 1:3

        t_start = segment_boundaries(segment);
        t_end = segment_boundaries(segment+1);

        idx = find(time >= t_start-1e-9 & ...
                   time <= t_end+1e-9);

        t_segment = time(idx);

        P.absorption = absorption_actual(segment);

        % Solve radial thermal model

        [~,Y] = ode15s( ...
            @(t,T) radial_rhs_uncertainty(t,T,P), ...
            t_segment, ...
            T_initial, ...
            ode_options);

        % Store temperature history

        if segment == 1

            T_history(idx,:) = Y;

        else

            % Avoid duplicating the segment boundary sample.

            T_history(idx(2:end),:) = Y(2:end,:);

        end

        % Initial condition for next segment

        T_initial = Y(end,:)';

        fprintf('Thermal segment %d completed.\n',segment);

    end

    %% 10B. TEMPERATURE TO OPTICAL PATH DISTORTION

    % Approximate optical path change:
    %
    % Delta OPL = L*(dn/dT + n0*alpha)*Delta T

    optical_factor = L*(dn_dT_actual+n0*alpha)*1e9;

    OPD_raw_nm = optical_factor*(T_history-Tamb);

    % Remove area-weighted piston from each time sample.

    OPD_piston_nm = OPD_raw_nm*weights;

    OPD_actual_nm = OPD_raw_nm - OPD_piston_nm*ones(1,Nradial);

    fprintf('Actual OPD dimensions: %d x %d\n', ...
        size(OPD_actual_nm,1),size(OPD_actual_nm,2));

    %% 10C. ADD MIRROR COMPENSATION

    residual_OPD_nm = OPD_actual_nm + mirror_OPD_nm;

    % Remove piston from the combined residual.

    residual_piston_nm = residual_OPD_nm*weights;

    residual_OPD_nm = residual_OPD_nm - ...
        residual_piston_nm*ones(1,Nradial);

    assert(isequal(size(OPD_actual_nm),size(mirror_OPD_nm)), ...
        'Actual OPD and mirror OPD dimensions do not match.');

    %% 10D. CALCULATE AREA-WEIGHTED RMS OPD

    RMS_history_nm(:,c) = sqrt( ...
        sum((residual_OPD_nm.^2).*weights',2));

    % Final and maximum RMS

    maximum_RMS_nm(c) = max(RMS_history_nm(:,c));

    final_RMS_nm(c) = RMS_history_nm(end,c);

    %% 10E. TEMPERATURE RESULTS

    maximum_temperature_K(c) = max(T_history(:));

    final_temperature_profiles(c,:) = T_history(end,:);

    final_centre_temperature_K(c) = T_history(end,1);

    final_mean_temperature_K(c) = ...
        sum(T_history(end,:)'.*weights);

    final_edge_temperature_K(c) = T_history(end,end);

    %% 10F. FINAL RESIDUAL PROFILE

    final_residual_profiles(c,:) = residual_OPD_nm(end,:);

    %% 10G. CORRECTION PERCENTAGE

    original_RMS_nm = sqrt( ...
        sum((OPD_actual_nm(end,:).^2).*weights'));

    if original_RMS_nm > 0

        correction_percent(c) = ...
            (1-final_RMS_nm(c)/original_RMS_nm)*100;

    else

        correction_percent(c) = NaN;

    end

    fprintf('\nResults:\n');

    fprintf('Maximum temperature = %.4f K\n', ...
        maximum_temperature_K(c));

    fprintf('Final centre temperature = %.4f K\n', ...
        final_centre_temperature_K(c));

    fprintf('Final mean temperature = %.4f K\n', ...
        final_mean_temperature_K(c));

    fprintf('Final edge temperature = %.4f K\n', ...
        final_edge_temperature_K(c));

    fprintf('Maximum residual RMS OPD = %.6f nm\n', ...
        maximum_RMS_nm(c));

    fprintf('Final residual RMS OPD = %.6f nm\n', ...
        final_RMS_nm(c));

    fprintf('Final correction = %.4f %%\n', ...
        correction_percent(c));

    fprintf('Case %d completed.\n',c);

end

%% 11. UNCERTAINTY COMPARISON TABLE

Results = table( ...
    case_names, ...
    absorption_scale, ...
    conductivity_scale, ...
    thermo_optic_scale, ...
    maximum_temperature_K, ...
    final_centre_temperature_K, ...
    final_mean_temperature_K, ...
    final_edge_temperature_K, ...
    maximum_RMS_nm, ...
    final_RMS_nm, ...
    correction_percent, ...
    'VariableNames',{ ...
    'Case', ...
    'AbsorptionScale', ...
    'ConductivityScale', ...
    'ThermoOpticScale', ...
    'MaximumTemperature_K', ...
    'FinalCentreTemperature_K', ...
    'FinalMeanTemperature_K', ...
    'FinalEdgeTemperature_K', ...
    'MaximumResidualRMS_nm', ...
    'FinalResidualRMS_nm', ...
    'CorrectionPercent'});

fprintf('\n========================================\n');
fprintf(' FINAL UNCERTAINTY COMPARISON\n');
fprintf('========================================\n');

disp(Results);

%% 12. FIGURE OUTPUT FOLDER

output_folder = 'Stage8_11_Figures';

if ~exist(output_folder,'dir')
    mkdir(output_folder);
end

%% 13. FIGURE 1: MAXIMUM RESIDUAL RMS

fig1 = figure('Name','Stage 8.11 Maximum Residual RMS');

bar(maximum_RMS_nm);

grid on;

ylabel('Maximum residual RMS OPD (nm)');
xlabel('Uncertainty case');

title('Maximum Residual OPD Under Model Uncertainty');

xticks(1:number_of_cases);
xticklabels(case_names);
xtickangle(35);

save_stage_figure(fig1,output_folder,'Stage8_11_Maximum_RMS');

%% 14. FIGURE 2: FINAL RESIDUAL RMS

fig2 = figure('Name','Stage 8.11 Final Residual RMS');

bar(final_RMS_nm);

grid on;

ylabel('Final residual RMS OPD (nm)');
xlabel('Uncertainty case');

title('Final Residual OPD Under Model Uncertainty');

xticks(1:number_of_cases);
xticklabels(case_names);
xtickangle(35);

save_stage_figure(fig2,output_folder,'Stage8_11_Final_RMS');

%% 15. FIGURE 3: RMS HISTORY

fig3 = figure('Name','Stage 8.11 RMS History');

plot(time,RMS_history_nm,'LineWidth',1.2);

grid on;

xlabel('Time (s)');
ylabel('Residual RMS OPD (nm)');

title('Residual RMS OPD During Uncertain Thermal Conditions');

legend(case_names,'Location','best','Interpreter','none');

save_stage_figure(fig3,output_folder,'Stage8_11_RMS_History');

%% 16. FIGURE 4: FINAL TEMPERATURE PROFILES

fig4 = figure('Name','Stage 8.11 Temperature Profiles');

plot(r*1e3,final_temperature_profiles,'LineWidth',1.5);

grid on;

xlabel('Radial position (mm)');
ylabel('Temperature (K)');

title('Final Radial Temperature Profiles');

legend(case_names,'Location','best','Interpreter','none');

save_stage_figure(fig4,output_folder,'Stage8_11_Temperature_Profiles');

%% 17. FIGURE 5: FINAL RESIDUAL OPD PROFILES

fig5 = figure('Name','Stage 8.11 Residual OPD Profiles');

plot(r*1e3,final_residual_profiles,'LineWidth',1.5);

grid on;

xlabel('Radial position (mm)');
ylabel('Residual OPD (nm)');

title('Final Residual OPD Profiles After Mirror Compensation');

legend(case_names,'Location','best','Interpreter','none');

save_stage_figure(fig5,output_folder,'Stage8_11_Residual_OPD_Profiles');

%% 18. FIGURE 6: FINAL CORRECTION PERCENTAGE

fig6 = figure('Name','Stage 8.11 Correction Percentage');

bar(correction_percent);

grid on;

ylabel('Correction (%)');
xlabel('Uncertainty case');

title('Deformable Mirror Correction Under Model Uncertainty');

xticks(1:number_of_cases);
xticklabels(case_names);
xtickangle(35);

save_stage_figure(fig6,output_folder,'Stage8_11_Correction_Percentage');

%% 19. SAVE RESULTS

save('photothermal_stage8_11_results.mat', ...
    'Results', ...
    'case_names', ...
    'time', ...
    'r', ...
    'area', ...
    'weights', ...
    'RMS_history_nm', ...
    'maximum_RMS_nm', ...
    'final_RMS_nm', ...
    'maximum_temperature_K', ...
    'final_centre_temperature_K', ...
    'final_mean_temperature_K', ...
    'final_edge_temperature_K', ...
    'correction_percent', ...
    'final_temperature_profiles', ...
    'final_residual_profiles', ...
    'absorption_scale', ...
    'conductivity_scale', ...
    'thermo_optic_scale', ...
    'selected_slew_rate', ...
    'selected_index');

fprintf('\n========================================\n');
fprintf(' STAGE 8.11 COMPLETED SUCCESSFULLY\n');
fprintf('========================================\n');

fprintf('Results saved:\n');
fprintf('photothermal_stage8_11_results.mat\n');

fprintf('\nFigures saved in:\n');
fprintf('%s\n',output_folder);

fprintf('\nEach figure is saved as .fig and 300-DPI .png.\n');

%% ================================================================
%  LOCAL FUNCTION 1: RADIAL THERMAL MODEL
%% ================================================================

function dTdt = radial_rhs_uncertainty(~,T,P)

    N = P.N;

    % Radial conduction between adjacent annular cells

    radial_conductance = ...
        P.k*P.L*2*pi*P.radial_edges(2:N)/ ...
        (P.radial_edges(2)-P.radial_edges(1));

    interface_heat_flow = radial_conductance.* ...
        (T(2:end)-T(1:end-1));

    Q_conduction = zeros(N,1);

    Q_conduction(1:end-1) = ...
        Q_conduction(1:end-1)+interface_heat_flow;

    Q_conduction(2:end) = ...
        Q_conduction(2:end)-interface_heat_flow;

    % Gaussian absorbed laser power

    intensity = (2*P.Pin/(pi*P.w^2))* ...
        exp(-2*P.r.^2/P.w^2);

    absorbed_heat_flux = P.absorption*intensity;

    Q_absorbed = absorbed_heat_flux.*P.area;

    % Heat loss through the two exposed faces

    Q_face_loss = ...
        2*P.h_face*(T-P.Tamb).*P.area;

    % Heat loss through the cylindrical edge

    Q_edge_loss = zeros(N,1);

    Q_edge_loss(end) = ...
        P.h_edge*2*pi*P.R*P.L*(T(end)-P.Tamb);

    % Energy balance

    Q_net = Q_conduction + Q_absorbed ...
        - Q_face_loss - Q_edge_loss;

    dTdt = Q_net./P.cell_capacity;

end

%% ================================================================
%  LOCAL FUNCTION 2: SAVE FIGURES
%% ================================================================

function save_stage_figure(fig,folder,filename)

    fig_file = fullfile(folder,[filename '.fig']);

    png_file = fullfile(folder,[filename '.png']);

    savefig(fig,fig_file);

    exportgraphics(fig,png_file,'Resolution',300);

end
