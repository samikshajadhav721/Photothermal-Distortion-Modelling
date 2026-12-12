
%% ================================================================
% STAGE 8.12: ADAPTIVE COMPENSATION UNDER MODEL UNCERTAINTY
%
% Project:
% Photothermal Distortion Modelling and Adaptive Compensation
% in Precision Optical Components
%
% Objective:
% Compare fixed nominal actuator commands with adaptive commands
% recalculated from the current simulated wavefront distortion.
%
% Assumptions:
% 1. Ideal, instantaneous, noise-free wavefront measurement.
% 2. Reflective deformable mirror: OPD = 2 * surface displacement.
% 3. Stroke limit = +/-75 nm.
% 4. Actuator time constant = 1 second.
% 5. Actuator slew-rate limit = 5 nm/s.
% 6. Time step = 0.025 seconds.
%
% Outputs:
% - Fixed versus adaptive residual RMS histories
% - Final residual OPD profiles
% - Adaptive actuator command histories
% - Comparison table
% - MAT results file
% - .fig and 300-DPI .png figures
%% ================================================================

clc;
clear;
close all;

fprintf('\n========================================\n');
fprintf(' STAGE 8.12: ADAPTIVE COMPENSATION\n');
fprintf('========================================\n');

%% 1. LOAD STAGE 8.8 ACTUATOR DATA

input_file = 'photothermal_stage8_8_results.mat';

if ~isfile(input_file)
    error('Cannot find %s in the current folder.',input_file);
end

S = load(input_file);

required_variables = {'F','actual_commands_nm','time'};

for i = 1:numel(required_variables)

    if ~isfield(S,required_variables{i})
        error('Missing variable: %s',required_variables{i});
    end

end

F = S.F;

actual_commands_nm = S.actual_commands_nm;

time = S.time(:);

fprintf('Stage 8.8 actuator data loaded.\n');

%% 2. SELECT THE 5 nm/s FIXED COMMAND HISTORY

slew_rate_sequence = [0.5 1 2 5 10];

selected_slew_rate = 5;

if ndims(actual_commands_nm) == 3

    selected_index = find( ...
        slew_rate_sequence == selected_slew_rate,1);

    if isempty(selected_index)
        error('Selected slew rate not found.');
    end

    if size(actual_commands_nm,3) ~= 5
        error('Unexpected number of actuator histories.');
    end

    fixed_commands_nm = ...
        actual_commands_nm(:,:,selected_index);

elseif ndims(actual_commands_nm) == 2

    fixed_commands_nm = actual_commands_nm;

else

    error('Unexpected actuator command dimensions.');

end

[Nradial,Nactuators] = size(F);

Ntime = numel(time);

dt = mean(diff(time));

fprintf('\n========== LOADED MODEL ==========\n');

fprintf('Radial cells = %d\n',Nradial);
fprintf('Actuators = %d\n',Nactuators);
fprintf('Time samples = %d\n',Ntime);
fprintf('Time step = %.4f seconds\n',dt);

assert(isequal(size(fixed_commands_nm), ...
    [Nactuators Ntime]), ...
    'Fixed actuator command dimensions are incorrect.');

assert(Nradial == 201, ...
    'Expected 201 radial cells.');

%% 3. ACTUATOR PARAMETERS

stroke_limit_nm = 75;

actuator_tau = 1;

slew_rate_limit = 5;

fprintf('\n========== ACTUATOR PARAMETERS ==========\n');

fprintf('Stroke limit = +/- %.2f nm\n',stroke_limit_nm);

fprintf('Actuator time constant = %.2f s\n',actuator_tau);

fprintf('Slew-rate limit = %.2f nm/s\n',slew_rate_limit);

%% 4. PHYSICAL PARAMETERS

% Window geometry

R = 0.025;
L = 0.005;

% Fused silica properties

rho = 2200;
cp = 703;

k_nominal = 1.38;

alpha = 0.55e-6;

dn_dT_nominal = 1e-5;

n0 = 1.45;

% Environment

Tamb = 293.15;

h = 8;

epsilon = 0.85;

sigma = 5.670374e-8;

hrad = 4*epsilon*sigma*Tamb^3;

h_face = h + hrad;

h_edge = h + hrad;

% Laser

Pin = 10;

w = 0.005;

% Absorption schedule

absorption_schedule = [0.001 0.005 0.010];

% Thermal segment boundaries

segment_boundaries = [0 500 1000 1500];

assert(abs(time(1)) < 1e-8);

assert(abs(time(end)-1500) < 1e-8);

%% 5. RADIAL GRID

dr = R/Nradial;

radial_edges = linspace(0,R,Nradial+1)';

r = 0.5*(radial_edges(1:end-1)+radial_edges(2:end));

area = pi*(radial_edges(2:end).^2-radial_edges(1:end-1).^2);

area = area(:);

weights = area/sum(area);

cell_capacity = rho*cp*L*area;

%% 6. PRECOMPUTE WEIGHTED LEAST-SQUARES SOLUTION

% Mirror surface displacement:
%
% mirror_surface = F * actuator_commands
%
% Reflective mirror OPD:
%
% mirror_OPD = 2 * F * actuator_commands
%
% Find commands u that minimise:
%
% sum(weights .* (OPD + 2*F*u).^2)
%
% The unconstrained least-squares solution is calculated
% from the weighted normal equations.
%
% Stroke and slew-rate limits are applied separately.

H = 2*F;

normal_matrix = H'*(weights.*H);

normal_rhs_matrix = H'.*weights';

if rcond(normal_matrix) < 1e-12
    warning('Weighted normal matrix is poorly conditioned.');
end

adaptive_gain_matrix = normal_matrix\normal_rhs_matrix;

fprintf('\n========== ADAPTIVE OPTIMISER ==========\n');

fprintf('Influence matrix size = %d x %d\n',size(F,1),size(F,2));

fprintf('Adaptive gain matrix size = %d x %d\n', ...
    size(adaptive_gain_matrix,1), ...
    size(adaptive_gain_matrix,2));

%% 7. UNCERTAINTY CASES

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

%% 8. INITIALISE OUTPUT ARRAYS

fixed_RMS_history_nm = zeros(Ntime,number_of_cases);

adaptive_RMS_history_nm = zeros(Ntime,number_of_cases);

fixed_final_profiles_nm = zeros(number_of_cases,Nradial);

adaptive_final_profiles_nm = zeros(number_of_cases,Nradial);

adaptive_commands_all_nm = zeros( ...
    Nactuators,Ntime,number_of_cases);

maximum_temperature_K = zeros(number_of_cases,1);

final_centre_temperature_K = zeros(number_of_cases,1);

final_mean_temperature_K = zeros(number_of_cases,1);

final_edge_temperature_K = zeros(number_of_cases,1);

fixed_max_RMS_nm = zeros(number_of_cases,1);

adaptive_max_RMS_nm = zeros(number_of_cases,1);

fixed_final_RMS_nm = zeros(number_of_cases,1);

adaptive_final_RMS_nm = zeros(number_of_cases,1);

fixed_correction_percent = zeros(number_of_cases,1);

adaptive_correction_percent = zeros(number_of_cases,1);

adaptive_max_command_nm = zeros(number_of_cases,1);

adaptive_max_slew_nm_s = zeros(number_of_cases,1);

%% 9. ODE OPTIONS

ode_options = odeset( ...
    'RelTol',1e-6, ...
    'AbsTol',1e-8);

%% 10. RUN ALL UNCERTAINTY CASES

fprintf('\n========================================\n');
fprintf(' STARTING ADAPTIVE COMPENSATION STUDY\n');
fprintf('========================================\n');

for c = 1:number_of_cases

    fprintf('\n----------------------------------------\n');
    fprintf('CASE %d: %s\n',c,case_names(c));
    fprintf('----------------------------------------\n');

    %% 10A. ACTUAL UNCERTAIN PARAMETERS

    absorption_actual = ...
        absorption_schedule*absorption_scale(c);

    k_actual = k_nominal*conductivity_scale(c);

    dn_dT_actual = ...
        dn_dT_nominal*thermo_optic_scale(c);

    fprintf('Absorption scale = %.2f\n',absorption_scale(c));

    fprintf('Actual conductivity = %.4f W/(m K)\n',k_actual);

    fprintf('Actual dn/dT = %.4e K^-1\n',dn_dT_actual);

    %% 10B. PREPARE THERMAL MODEL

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

    %% 10C. CALCULATE TEMPERATURE HISTORY

    T_history = zeros(Ntime,Nradial);

    T_initial = Tamb*ones(Nradial,1);

    for segment = 1:3

        t_start = segment_boundaries(segment);

        t_end = segment_boundaries(segment+1);

        idx = find(time >= t_start-1e-9 & ...
                   time <= t_end+1e-9);

        t_segment = time(idx);

        P.absorption = absorption_actual(segment);

        [~,Y] = ode15s( ...
            @(t,T) radial_rhs_adaptive(t,T,P), ...
            t_segment, ...
            T_initial, ...
            ode_options);

        if segment == 1

            T_history(idx,:) = Y;

        else

            T_history(idx(2:end),:) = Y(2:end,:);

        end

        T_initial = Y(end,:)';

        fprintf('Thermal segment %d completed.\n',segment);

    end

    %% 10D. TEMPERATURE RESULTS

    maximum_temperature_K(c) = max(T_history(:));

    final_temperature = T_history(end,:)';

    final_centre_temperature_K(c) = final_temperature(1);

    final_mean_temperature_K(c) = ...
        sum(weights.*final_temperature);

    final_edge_temperature_K(c) = final_temperature(end);

    %% 10E. OPTICAL DISTORTION AND COMPENSATION

    % Optical path coefficient:
    %
    % Delta OPL = L*(dn/dT + n0*alpha)*Delta T

    optical_factor_nm = ...
        L*(dn_dT_actual+n0*alpha)*1e9;

    % Initial actuator state for adaptive controller

    adaptive_commands = zeros(Nactuators,1);

    % Previous command for slew-rate calculation

    previous_commands = adaptive_commands;

    % Store final profiles

    fixed_residual_final = zeros(Nradial,1);

    adaptive_residual_final = zeros(Nradial,1);

    %% 10F. TIME-STEP ADAPTIVE CONTROL LOOP

    for j = 1:Ntime

        % Current actual temperature profile

        temperature_now = T_history(j,:)';

        % Calculate actual OPD

        OPD_raw = optical_factor_nm* ...
            (temperature_now-Tamb);

        % Remove area-weighted piston

        OPD_piston = sum(weights.*OPD_raw);

        OPD_actual = OPD_raw-OPD_piston;

        %% FIXED COMMAND COMPENSATION

        % Use the precomputed Stage 8.8 actuator history.

        fixed_mirror = 2*F*fixed_commands_nm(:,j);

        fixed_mirror = fixed_mirror - ...
            sum(weights.*fixed_mirror);

        fixed_residual = OPD_actual+fixed_mirror;

        % Remove any remaining piston

        fixed_residual = fixed_residual- ...
            sum(weights.*fixed_residual);

        fixed_RMS_history_nm(j,c) = ...
            sqrt(sum(weights.*fixed_residual.^2));

        %% ADAPTIVE COMMAND CALCULATION

        % Ideal wavefront measurement is assumed.
        %
        % Recalculate actuator target using current OPD.

        target_commands = ...
            -adaptive_gain_matrix*OPD_actual;

        % Apply stroke limits to target

        target_commands = min( ...
            max(target_commands,-stroke_limit_nm), ...
            stroke_limit_nm);

        %% ACTUATOR DYNAMICS

        % First-order actuator response

        desired_change = ...
            (target_commands-adaptive_commands)*(dt/actuator_tau);

        % Apply slew-rate limit

        maximum_change = slew_rate_limit*dt;

        desired_change = min( ...
            max(desired_change,-maximum_change), ...
            maximum_change);

        % Update actual actuator position

        adaptive_commands = ...
            adaptive_commands+desired_change;

        % Enforce stroke limit

        adaptive_commands = min( ...
            max(adaptive_commands,-stroke_limit_nm), ...
            stroke_limit_nm);

        %% ADAPTIVE MIRROR CORRECTION

        adaptive_mirror = 2*F*adaptive_commands;

        % Remove mirror piston

        adaptive_mirror = adaptive_mirror- ...
            sum(weights.*adaptive_mirror);

        adaptive_residual = OPD_actual+adaptive_mirror;

        % Remove residual piston

        adaptive_residual = adaptive_residual- ...
            sum(weights.*adaptive_residual);

        % Calculate area-weighted residual RMS

        adaptive_RMS_history_nm(j,c) = ...
            sqrt(sum(weights.*adaptive_residual.^2));

        % Store commands

        adaptive_commands_all_nm(:,j,c) = adaptive_commands;

        % Store final profiles

        if j == Ntime

            fixed_residual_final = fixed_residual;

            adaptive_residual_final = adaptive_residual;

        end

        previous_commands = adaptive_commands;

    end

    %% 10G. STORE FINAL PROFILES

    fixed_final_profiles_nm(c,:) = fixed_residual_final';

    adaptive_final_profiles_nm(c,:) = adaptive_residual_final';

    %% 10H. PERFORMANCE METRICS

    fixed_max_RMS_nm(c) = max(fixed_RMS_history_nm(:,c));

    adaptive_max_RMS_nm(c) = max(adaptive_RMS_history_nm(:,c));

    fixed_final_RMS_nm(c) = fixed_RMS_history_nm(end,c);

    adaptive_final_RMS_nm(c) = adaptive_RMS_history_nm(end,c);

    % Calculate uncorrected final RMS for this case.

    OPD_final_raw = optical_factor_nm* ...
        (T_history(end,:)'-Tamb);

    OPD_final_raw = OPD_final_raw- ...
        sum(weights.*OPD_final_raw);

    original_final_RMS = ...
        sqrt(sum(weights.*OPD_final_raw.^2));

    fixed_correction_percent(c) = ...
        (1-fixed_final_RMS_nm(c)/original_final_RMS)*100;

    adaptive_correction_percent(c) = ...
        (1-adaptive_final_RMS_nm(c)/original_final_RMS)*100;

    adaptive_max_command_nm(c) = ...
        max(abs(adaptive_commands_all_nm(:,:,c)),[],'all');

    adaptive_command_difference = ...
        diff(adaptive_commands_all_nm(:,:,c),1,2);

    adaptive_max_slew_nm_s(c) = ...
        max(abs(adaptive_command_difference(:)))/dt;

    %% 10I. PRINT CASE RESULTS

    fprintf('\nTemperature results:\n');

    fprintf('Maximum temperature = %.4f K\n', ...
        maximum_temperature_K(c));

    fprintf('Final centre temperature = %.4f K\n', ...
        final_centre_temperature_K(c));

    fprintf('Final mean temperature = %.4f K\n', ...
        final_mean_temperature_K(c));

    fprintf('Final edge temperature = %.4f K\n', ...
        final_edge_temperature_K(c));

    fprintf('\nFixed compensation:\n');

    fprintf('Maximum residual RMS = %.6f nm\n', ...
        fixed_max_RMS_nm(c));

    fprintf('Final residual RMS = %.6f nm\n', ...
        fixed_final_RMS_nm(c));

    fprintf('Correction = %.4f %%\n', ...
        fixed_correction_percent(c));

    fprintf('\nAdaptive compensation:\n');

    fprintf('Maximum residual RMS = %.6f nm\n', ...
        adaptive_max_RMS_nm(c));

    fprintf('Final residual RMS = %.6f nm\n', ...
        adaptive_final_RMS_nm(c));

    fprintf('Correction = %.4f %%\n', ...
        adaptive_correction_percent(c));

    fprintf('Maximum actuator command = %.4f nm\n', ...
        adaptive_max_command_nm(c));

    fprintf('Maximum actuator slew rate = %.4f nm/s\n', ...
        adaptive_max_slew_nm_s(c));

    fprintf('Case %d completed.\n',c);

    % Release the large temperature history before next case.

    clear T_history;

end

%% 11. FINAL COMPARISON TABLE

Results = table( ...
    case_names, ...
    fixed_max_RMS_nm, ...
    adaptive_max_RMS_nm, ...
    fixed_final_RMS_nm, ...
    adaptive_final_RMS_nm, ...
    fixed_correction_percent, ...
    adaptive_correction_percent, ...
    adaptive_max_command_nm, ...
    adaptive_max_slew_nm_s, ...
    'VariableNames',{ ...
    'Case', ...
    'FixedMaximumRMS_nm', ...
    'AdaptiveMaximumRMS_nm', ...
    'FixedFinalRMS_nm', ...
    'AdaptiveFinalRMS_nm', ...
    'FixedCorrectionPercent', ...
    'AdaptiveCorrectionPercent', ...
    'AdaptiveMaximumCommand_nm', ...
    'AdaptiveMaximumSlew_nm_s'});

fprintf('\n========================================\n');
fprintf(' STAGE 8.12 FINAL COMPARISON\n');
fprintf('========================================\n');

disp(Results);

%% 12. CALCULATE ADAPTIVE IMPROVEMENT

final_RMS_improvement_percent = ...
    (fixed_final_RMS_nm-adaptive_final_RMS_nm)./ ...
    fixed_final_RMS_nm*100;

maximum_RMS_improvement_percent = ...
    (fixed_max_RMS_nm-adaptive_max_RMS_nm)./ ...
    fixed_max_RMS_nm*100;

fprintf('\n========== ADAPTIVE IMPROVEMENT ==========\n');

for c = 1:number_of_cases

    fprintf('\n%s\n',case_names(c));

    fprintf('Final RMS improvement = %.3f %%\n', ...
        final_RMS_improvement_percent(c));

    fprintf('Maximum RMS improvement = %.3f %%\n', ...
        maximum_RMS_improvement_percent(c));

end

%% 13. FIGURE OUTPUT FOLDER

output_folder = 'Stage8_12_Figures';

if ~exist(output_folder,'dir')
    mkdir(output_folder);
end

%% 14. FIGURE 1: FINAL RMS COMPARISON

fig1 = figure('Name','Stage 8.12 Final RMS Comparison');

bar([fixed_final_RMS_nm adaptive_final_RMS_nm]);

grid on;

ylabel('Final residual RMS OPD (nm)');

xlabel('Uncertainty case');

title('Fixed Versus Adaptive Compensation');

xticks(1:number_of_cases);

xticklabels(case_names);

xtickangle(35);

legend('Fixed compensation','Adaptive compensation', ...
    'Location','best');

save_stage_figure(fig1,output_folder, ...
    'Stage8_12_Final_RMS_Comparison');

%% 15. FIGURE 2: MAXIMUM RMS COMPARISON

fig2 = figure('Name','Stage 8.12 Maximum RMS Comparison');

bar([fixed_max_RMS_nm adaptive_max_RMS_nm]);

grid on;

ylabel('Maximum residual RMS OPD (nm)');

xlabel('Uncertainty case');

title('Maximum Transient Residual: Fixed Versus Adaptive');

xticks(1:number_of_cases);

xticklabels(case_names);

xtickangle(35);

legend('Fixed compensation','Adaptive compensation', ...
    'Location','best');

save_stage_figure(fig2,output_folder, ...
    'Stage8_12_Maximum_RMS_Comparison');

%% 16. FIGURE 3: RMS HISTORY FOR COMBINED UNCERTAINTY

combined_case = 8;

fig3 = figure('Name','Stage 8.12 Combined Uncertainty');

plot(time,fixed_RMS_history_nm(:,combined_case), ...
    'LineWidth',1.3);

hold on;

plot(time,adaptive_RMS_history_nm(:,combined_case), ...
    'LineWidth',1.3);

grid on;

xlabel('Time (s)');

ylabel('Residual RMS OPD (nm)');

title('Adaptive Compensation Under Combined Uncertainty');

legend('Fixed compensation','Adaptive compensation', ...
    'Location','best');

save_stage_figure(fig3,output_folder, ...
    'Stage8_12_Combined_Uncertainty_History');

%% 17. FIGURE 4: ALL ADAPTIVE RMS HISTORIES

fig4 = figure('Name','Stage 8.12 Adaptive RMS Histories');

plot(time,adaptive_RMS_history_nm,'LineWidth',1.1);

grid on;

xlabel('Time (s)');

ylabel('Adaptive residual RMS OPD (nm)');

title('Adaptive Compensation Across All Uncertainty Cases');

legend(case_names,'Location','best','Interpreter','none');

save_stage_figure(fig4,output_folder, ...
    'Stage8_12_All_Adaptive_RMS_Histories');

%% 18. FIGURE 5: FINAL RESIDUAL PROFILES

fig5 = figure('Name','Stage 8.12 Final Residual Profiles');

plot(r*1e3,fixed_final_profiles_nm(8,:), ...
    'LineWidth',1.3);

hold on;

plot(r*1e3,adaptive_final_profiles_nm(8,:), ...
    'LineWidth',1.3);

grid on;

xlabel('Radial position (mm)');

ylabel('Residual OPD (nm)');

title('Final Residual Profile: Combined Uncertainty');

legend('Fixed compensation','Adaptive compensation', ...
    'Location','best');

save_stage_figure(fig5,output_folder, ...
    'Stage8_12_Combined_Final_Profiles');

%% 19. FIGURE 6: ADAPTIVE ACTUATOR COMMANDS

fig6 = figure('Name','Stage 8.12 Adaptive Actuator Commands');

plot(time,adaptive_commands_all_nm(:,:,8)', ...
    'LineWidth',1.0);

grid on;

xlabel('Time (s)');

ylabel('Actuator displacement (nm)');

title('Adaptive Actuator Commands: Combined Uncertainty');

legend(compose('Actuator %d',1:Nactuators), ...
    'Location','bestoutside');

save_stage_figure(fig6,output_folder, ...
    'Stage8_12_Adaptive_Actuator_Commands');

%% 20. FIGURE 7: FINAL CORRECTION COMPARISON

fig7 = figure('Name','Stage 8.12 Correction Comparison');

bar([fixed_correction_percent adaptive_correction_percent]);

grid on;

ylabel('Final correction (%)');

xlabel('Uncertainty case');

title('Fixed Versus Adaptive Correction Performance');

xticks(1:number_of_cases);

xticklabels(case_names);

xtickangle(35);

legend('Fixed compensation','Adaptive compensation', ...
    'Location','best');

save_stage_figure(fig7,output_folder, ...
    'Stage8_12_Correction_Comparison');

%% 21. SAVE RESULTS

save('photothermal_stage8_12_results.mat', ...
    'Results', ...
    'case_names', ...
    'time', ...
    'r', ...
    'area', ...
    'weights', ...
    'fixed_RMS_history_nm', ...
    'adaptive_RMS_history_nm', ...
    'fixed_final_profiles_nm', ...
    'adaptive_final_profiles_nm', ...
    'adaptive_commands_all_nm', ...
    'fixed_max_RMS_nm', ...
    'adaptive_max_RMS_nm', ...
    'fixed_final_RMS_nm', ...
    'adaptive_final_RMS_nm', ...
    'fixed_correction_percent', ...
    'adaptive_correction_percent', ...
    'final_RMS_improvement_percent', ...
    'maximum_RMS_improvement_percent', ...
    'maximum_temperature_K', ...
    'final_centre_temperature_K', ...
    'final_mean_temperature_K', ...
    'final_edge_temperature_K', ...
    'adaptive_max_command_nm', ...
    'adaptive_max_slew_nm_s', ...
    'stroke_limit_nm', ...
    'actuator_tau', ...
    'slew_rate_limit', ...
    'selected_slew_rate');

%% 22. COMPLETION MESSAGE

fprintf('\n========================================\n');
fprintf(' STAGE 8.12 COMPLETED SUCCESSFULLY\n');
fprintf('========================================\n');

fprintf('Results saved:\n');

fprintf('photothermal_stage8_12_results.mat\n');

fprintf('\nFigures saved in:\n');

fprintf('%s\n',output_folder);

fprintf('\nAll figures saved as .fig and 300-DPI .png.\n');

fprintf('\nAdaptive compensation study completed.\n');

%% ================================================================
% LOCAL FUNCTION 1: RADIAL THERMAL MODEL
%% ================================================================

function dTdt = radial_rhs_adaptive(~,T,P)

    N = P.N;

    dr = P.radial_edges(2)-P.radial_edges(1);

    interface_radius = P.radial_edges(2:N);

    radial_conductance = ...
        P.k*P.L*2*pi*interface_radius/dr;

    interface_heat_flow = radial_conductance(:).* ...
        (T(2:end)-T(1:end-1));

    Q_conduction = zeros(N,1);

    Q_conduction(1:end-1) = ...
        Q_conduction(1:end-1)+interface_heat_flow;

    Q_conduction(2:end) = ...
        Q_conduction(2:end)-interface_heat_flow;

    % Gaussian absorbed laser heat

    intensity = (2*P.Pin/(pi*P.w^2))* ...
        exp(-2*P.r.^2/P.w^2);

    absorbed_heat_flux = P.absorption*intensity;

    Q_absorbed = absorbed_heat_flux.*P.area;

    % Heat loss from both exposed faces

    Q_face_loss = ...
        2*P.h_face*(T-P.Tamb).*P.area;

    % Heat loss from cylindrical edge

    Q_edge_loss = zeros(N,1);

    Q_edge_loss(end) = ...
        P.h_edge*2*pi*P.R*P.L*(T(end)-P.Tamb);

    % Energy balance

    Q_net = Q_conduction+Q_absorbed ...
        -Q_face_loss-Q_edge_loss;

    dTdt = Q_net./P.cell_capacity;

end

%% ================================================================
% LOCAL FUNCTION 2: SAVE FIGURES
%% ================================================================

function save_stage_figure(fig,folder,filename)

    fig_file = fullfile(folder,[filename '.fig']);

    png_file = fullfile(folder,[filename '.png']);

    savefig(fig,fig_file);

    exportgraphics(fig,png_file,'Resolution',300);

end
