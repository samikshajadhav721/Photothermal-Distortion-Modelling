
%% ================================================================
% STAGE 8.13: CONSTRAINED ADAPTIVE COMPENSATION
%
% Project:
% Photothermal Distortion Modelling and Adaptive Compensation
% in Precision Optical Components
%
% COMPARISON:
% 1. Fixed compensation
% 2. Adaptive compensation with clipping (Stage 8.12)
% 3. Constrained adaptive compensation (Stage 8.13)
%
% OPTIMISATION:
% Box-constrained quadratic optimisation using an active-set method.
%
% PHYSICAL CONSTRAINTS:
% Actuator stroke       = +/-75 nm
% Actuator time constant = 1 second
% Maximum slew rate    = 5 nm/s
% Simulation time step  = 0.025 seconds
%
% TOOLBOX REQUIREMENT:
% MATLAB base functionality only.
%
% OUTPUT:
% - Eight uncertainty cases
% - Fixed/adaptive/constrained comparison
% - KKT convergence statistics
% - Actuator stroke and slew-rate verification
% - Residual OPD profiles
% - Figures (.fig and 300-DPI .png)
% - MAT results file
%% ================================================================

clc;
clear;
close all;

fprintf('\n========================================\n');
fprintf(' STAGE 8.13: CONSTRAINED ADAPTIVE CONTROL\n');
fprintf('========================================\n');

%% 1. LOAD STAGE 8.8 DATA

input_file = 'photothermal_stage8_8_results.mat';

if ~isfile(input_file)
    error('Cannot find %s in the current folder.',input_file);
end

S = load(input_file);

required_variables = {'F','actual_commands_nm','time'};

for i = 1:numel(required_variables)

    if ~isfield(S,required_variables{i})
        error('Missing required variable: %s',required_variables{i});
    end

end

F = S.F;

actual_commands_nm = S.actual_commands_nm;

time = S.time(:);

fprintf('Stage 8.8 actuator data loaded.\n');

%% 2. SELECT FIXED ACTUATOR HISTORY

slew_rate_sequence = [0.5 1 2 5 10];

selected_slew_rate = 5;

if ndims(actual_commands_nm) == 3

    if size(actual_commands_nm,3) ~= 5
        error('Unexpected number of actuator histories.');
    end

    selected_index = find( ...
        slew_rate_sequence == selected_slew_rate,1);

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

if size(fixed_commands_nm,1) ~= Nactuators || ...
        size(fixed_commands_nm,2) ~= Ntime

    error('Fixed actuator command dimensions do not match.');

end

if max(abs(diff(time)-dt)) > 1e-8
    error('The simulation time vector must have a uniform time step.');
end

fprintf('\n========== MODEL DIMENSIONS ==========\n');

fprintf('Radial cells = %d\n',Nradial);
fprintf('Actuators = %d\n',Nactuators);
fprintf('Time samples = %d\n',Ntime);
fprintf('Time step = %.4f seconds\n',dt);

%% 3. ACTUATOR PARAMETERS

stroke_limit_nm = 75;

actuator_tau = 1;

slew_rate_limit = 5;

maximum_actuator_change = slew_rate_limit*dt;

fprintf('\n========== ACTUATOR LIMITS ==========\n');

fprintf('Stroke limit = +/- %.2f nm\n',stroke_limit_nm);

fprintf('Actuator time constant = %.2f seconds\n',actuator_tau);

fprintf('Slew-rate limit = %.2f nm/s\n',slew_rate_limit);

fprintf('Maximum change per step = %.5f nm\n', ...
    maximum_actuator_change);

%% 4. PHYSICAL PARAMETERS

% Optical window

R = 0.025;

L = 0.005;

% Fused silica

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

h_face = h+hrad;

h_edge = h+hrad;

% Laser

Pin = 10;

w = 0.005;

% Absorption schedule

absorption_schedule = [0.001 0.005 0.010];

segment_boundaries = [0 500 1000 1500];

if abs(time(1)) > 1e-8 || ...
        abs(time(end)-1500) > 1e-8

    error('Unexpected simulation time range.');

end

%% 5. RADIAL FINITE-VOLUME GRID

radial_edges = linspace(0,R,Nradial+1)';

r = 0.5*(radial_edges(1:end-1)+radial_edges(2:end));

area = pi*(radial_edges(2:end).^2-radial_edges(1:end-1).^2);

area = area(:);

weights = area/sum(area);

cell_capacity = rho*cp*L*area;

%% 6. WEIGHTED LEAST-SQUARES MATRICES

% Mirror optical path difference:
%
% OPD_mirror = 2*F*u
%
% H = 2*F
%
% Objective:
%
% J(u) = 0.5*(OPD + H*u)'*W*(OPD + H*u)
%
% Equivalent quadratic form:
%
% J(u) = 0.5*u'*Q*u + g'*u + constant
%
% Q = H'*W*H
% g = H'*W*OPD
%
% Constraints:
%
% -75 <= u <= 75 nm

H = 2*F;

weighted_H = weights.*H;

Q = H'*weighted_H;

Q = 0.5*(Q+Q');

B = H'.*weights';

% Check positive definiteness.

if min(eig(Q)) <= 0

    error(['Optimisation matrix is not positive definite. ', ...
        'Check the actuator influence matrix.']);

end

fprintf('\n========== OPTIMISATION MATRICES ==========\n');

fprintf('H matrix = %d x %d\n',size(H,1),size(H,2));

fprintf('Q matrix = %d x %d\n',size(Q,1),size(Q,2));

fprintf('Condition number of Q = %.4f\n',cond(Q));

%% 7. OPTIMISATION SETTINGS

maximum_iterations = 100;

optimisation_tolerance = 1e-7;

fprintf('\n========== OPTIMISATION SETTINGS ==========\n');

fprintf('Maximum iterations = %d\n',maximum_iterations);

fprintf('Relative KKT tolerance = %.1e\n', ...
    optimisation_tolerance);

%% 8. UNCERTAINTY CASES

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

%% 9. PREALLOCATE RESULTS

fixed_RMS_history_nm = zeros(Ntime,number_of_cases);

clipped_RMS_history_nm = zeros(Ntime,number_of_cases);

constrained_RMS_history_nm = zeros(Ntime,number_of_cases);

fixed_final_profiles_nm = zeros(number_of_cases,Nradial);

clipped_final_profiles_nm = zeros(number_of_cases,Nradial);

constrained_final_profiles_nm = zeros(number_of_cases,Nradial);

fixed_final_RMS_nm = zeros(number_of_cases,1);

clipped_final_RMS_nm = zeros(number_of_cases,1);

constrained_final_RMS_nm = zeros(number_of_cases,1);

fixed_max_RMS_nm = zeros(number_of_cases,1);

clipped_max_RMS_nm = zeros(number_of_cases,1);

constrained_max_RMS_nm = zeros(number_of_cases,1);

fixed_correction_percent = zeros(number_of_cases,1);

clipped_correction_percent = zeros(number_of_cases,1);

constrained_correction_percent = zeros(number_of_cases,1);

maximum_temperature_K = zeros(number_of_cases,1);

final_centre_temperature_K = zeros(number_of_cases,1);

final_mean_temperature_K = zeros(number_of_cases,1);

final_edge_temperature_K = zeros(number_of_cases,1);

clipped_max_command_nm = zeros(number_of_cases,1);

constrained_max_command_nm = zeros(number_of_cases,1);

clipped_max_slew_nm_s = zeros(number_of_cases,1);

constrained_max_slew_nm_s = zeros(number_of_cases,1);

clipped_limited_samples = zeros(number_of_cases,1);

constrained_limited_samples = zeros(number_of_cases,1);

mean_optimisation_iterations = zeros(number_of_cases,1);

maximum_optimisation_iterations = zeros(number_of_cases,1);

optimisation_converged_fraction = zeros(number_of_cases,1);

optimisation_max_kkt_residual = zeros(number_of_cases,1);

optimisation_mean_kkt_residual = zeros(number_of_cases,1);

% Combined uncertainty actuator histories

combined_clipped_commands_nm = zeros(Nactuators,Ntime);

combined_constrained_commands_nm = zeros(Nactuators,Ntime);

% ODE settings

ode_options = odeset( ...
    'RelTol',1e-6, ...
    'AbsTol',1e-8);

%% 10. START UNCERTAINTY STUDY

fprintf('\n========================================\n');
fprintf(' STARTING CONSTRAINED ADAPTIVE STUDY\n');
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

    %% 10B. THERMAL MODEL PARAMETERS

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

    %% 10C. THERMAL SIMULATION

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
            @(t,T) radial_rhs_stage813(t,T,P), ...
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

    %% 10D. TEMPERATURE METRICS

    maximum_temperature_K(c) = max(T_history(:));

    final_temperature = T_history(end,:)';

    final_centre_temperature_K(c) = final_temperature(1);

    final_mean_temperature_K(c) = ...
        sum(weights.*final_temperature);

    final_edge_temperature_K(c) = final_temperature(end);

    %% 10E. INITIALISE CONTROLLERS

    clipped_state = zeros(Nactuators,1);

    constrained_state = zeros(Nactuators,1);

    previous_constrained_target = zeros(Nactuators,1);

    %% 10F. INITIALISE TRACKING VARIABLES

    iteration_sum = 0;

    converged_count = 0;

    maximum_iteration_count = 0;

    kkt_residual_sum = 0;

    maximum_kkt_residual = 0;

    maximum_clipped_slew = 0;

    maximum_constrained_slew = 0;

    clipped_limited_count = 0;

    constrained_limited_count = 0;

    fixed_residual_final = zeros(Nradial,1);

    clipped_residual_final = zeros(Nradial,1);

    constrained_residual_final = zeros(Nradial,1);

    %% 10G. TIME-STEP CONTROL LOOP

    for j = 1:Ntime

        %% ACTUAL THERMAL OPD

        temperature_now = T_history(j,:)';

        optical_factor_nm = ...
            L*(dn_dT_actual+n0*alpha)*1e9;

        OPD_raw = optical_factor_nm*(temperature_now-Tamb);

        % Remove area-weighted piston.

        OPD_actual = OPD_raw-sum(weights.*OPD_raw);

        %% STRATEGY 1: FIXED COMPENSATION

        fixed_mirror = H*fixed_commands_nm(:,j);

        fixed_mirror = fixed_mirror- ...
            sum(weights.*fixed_mirror);

        fixed_residual = OPD_actual+fixed_mirror;

        fixed_residual = fixed_residual- ...
            sum(weights.*fixed_residual);

        fixed_RMS_history_nm(j,c) = ...
            sqrt(sum(weights.*fixed_residual.^2));

        %% STRATEGY 2: ADAPTIVE WITH CLIPPING

        gradient_linear = B*OPD_actual;

        unconstrained_target = -(Q\gradient_linear);

        clipped_target = min( ...
            max(unconstrained_target,-stroke_limit_nm), ...
            stroke_limit_nm);

        clipped_change = ...
            (clipped_target-clipped_state)*(dt/actuator_tau);

        % Apply physical slew-rate limit.

        clipped_change = min( ...
            max(clipped_change,-maximum_actuator_change), ...
            maximum_actuator_change);

        % Track whether slew limitation is active.

        if any(abs(clipped_change) >= ...
                maximum_actuator_change-1e-10)

            clipped_limited_count = clipped_limited_count+1;

        end

        clipped_state = clipped_state+clipped_change;

        clipped_state = min( ...
            max(clipped_state,-stroke_limit_nm), ...
            stroke_limit_nm);

        current_clipped_slew = max(abs(clipped_change))/dt;

        maximum_clipped_slew = max( ...
            maximum_clipped_slew,current_clipped_slew);

        clipped_mirror = H*clipped_state;

        clipped_mirror = clipped_mirror- ...
            sum(weights.*clipped_mirror);

        clipped_residual = OPD_actual+clipped_mirror;

        clipped_residual = clipped_residual- ...
            sum(weights.*clipped_residual);

        clipped_RMS_history_nm(j,c) = ...
            sqrt(sum(weights.*clipped_residual.^2));

        %% STRATEGY 3: CONSTRAINED ADAPTIVE OPTIMISATION

        [constrained_target,iterations_used,converged, ...
            kkt_residual] = bounded_quadratic_active_set( ...
            Q, ...
            gradient_linear, ...
            previous_constrained_target, ...
            stroke_limit_nm, ...
            maximum_iterations, ...
            optimisation_tolerance);

        previous_constrained_target = constrained_target;

        % Optimisation statistics.

        iteration_sum = iteration_sum+iterations_used;

        maximum_iteration_count = max( ...
            maximum_iteration_count,iterations_used);

        if converged

            converged_count = converged_count+1;

        end

        kkt_residual_sum = kkt_residual_sum+kkt_residual;

        maximum_kkt_residual = max( ...
            maximum_kkt_residual,kkt_residual);

        %% ACTUATOR DYNAMICS

        constrained_change = ...
            (constrained_target-constrained_state)* ...
            (dt/actuator_tau);

        % Apply physical slew-rate limit.

        constrained_change = min( ...
            max(constrained_change,-maximum_actuator_change), ...
            maximum_actuator_change);

        if any(abs(constrained_change) >= ...
                maximum_actuator_change-1e-10)

            constrained_limited_count = ...
                constrained_limited_count+1;

        end

        constrained_state = ...
            constrained_state+constrained_change;

        constrained_state = min( ...
            max(constrained_state,-stroke_limit_nm), ...
            stroke_limit_nm);

        current_constrained_slew = ...
            max(abs(constrained_change))/dt;

        maximum_constrained_slew = max( ...
            maximum_constrained_slew,current_constrained_slew);

        %% CONSTRAINED MIRROR OPD

        constrained_mirror = H*constrained_state;

        constrained_mirror = constrained_mirror- ...
            sum(weights.*constrained_mirror);

        constrained_residual = ...
            OPD_actual+constrained_mirror;

        constrained_residual = constrained_residual- ...
            sum(weights.*constrained_residual);

        constrained_RMS_history_nm(j,c) = ...
            sqrt(sum(weights.*constrained_residual.^2));

        %% STORE FINAL PROFILES

        if j == Ntime

            fixed_residual_final = fixed_residual;

            clipped_residual_final = clipped_residual;

            constrained_residual_final = constrained_residual;

        end

        %% SAVE COMBINED UNCERTAINTY ACTUATOR HISTORY

        if c == 8

            combined_clipped_commands_nm(:,j) = clipped_state;

            combined_constrained_commands_nm(:,j) = ...
                constrained_state;

        end

    end

    %% 10H. FINAL RESIDUAL PROFILES

    fixed_final_profiles_nm(c,:) = fixed_residual_final';

    clipped_final_profiles_nm(c,:) = clipped_residual_final';

    constrained_final_profiles_nm(c,:) = ...
        constrained_residual_final';

    %% 10I. FINAL AND MAXIMUM RMS

    fixed_final_RMS_nm(c) = fixed_RMS_history_nm(end,c);

    clipped_final_RMS_nm(c) = clipped_RMS_history_nm(end,c);

    constrained_final_RMS_nm(c) = ...
        constrained_RMS_history_nm(end,c);

    fixed_max_RMS_nm(c) = max(fixed_RMS_history_nm(:,c));

    clipped_max_RMS_nm(c) = max(clipped_RMS_history_nm(:,c));

    constrained_max_RMS_nm(c) = ...
        max(constrained_RMS_history_nm(:,c));

    %% 10J. ORIGINAL FINAL OPD

    OPD_final_raw = optical_factor_nm* ...
        (T_history(end,:)'-Tamb);

    OPD_final_raw = OPD_final_raw- ...
        sum(weights.*OPD_final_raw);

    original_final_RMS = ...
        sqrt(sum(weights.*OPD_final_raw.^2));

    %% 10K. CORRECTION PERCENTAGES

    fixed_correction_percent(c) = ...
        (1-fixed_final_RMS_nm(c)/original_final_RMS)*100;

    clipped_correction_percent(c) = ...
        (1-clipped_final_RMS_nm(c)/original_final_RMS)*100;

    constrained_correction_percent(c) = ...
        (1-constrained_final_RMS_nm(c)/original_final_RMS)*100;

    %% 10L. ACTUATOR METRICS

    clipped_max_command_nm(c) = max(abs(clipped_state));

    constrained_max_command_nm(c) = ...
        max(abs(constrained_state));

    clipped_max_slew_nm_s(c) = maximum_clipped_slew;

    constrained_max_slew_nm_s(c) = maximum_constrained_slew;

    clipped_limited_samples(c) = clipped_limited_count;

    constrained_limited_samples(c) = constrained_limited_count;

    %% 10M. OPTIMISATION STATISTICS

    mean_optimisation_iterations(c) = iteration_sum/Ntime;

    maximum_optimisation_iterations(c) = maximum_iteration_count;

    optimisation_converged_fraction(c) = ...
        converged_count/Ntime*100;

    optimisation_mean_kkt_residual(c) = ...
        kkt_residual_sum/Ntime;

    optimisation_max_kkt_residual(c) = maximum_kkt_residual;

    %% 10N. PRINT CASE RESULTS

    fprintf('\n========== TEMPERATURE RESULTS ==========\n');

    fprintf('Maximum temperature = %.4f K\n', ...
        maximum_temperature_K(c));

    fprintf('Final centre temperature = %.4f K\n', ...
        final_centre_temperature_K(c));

    fprintf('Final mean temperature = %.4f K\n', ...
        final_mean_temperature_K(c));

    fprintf('Final edge temperature = %.4f K\n', ...
        final_edge_temperature_K(c));

    fprintf('\n========== FIXED COMPENSATION ==========\n');

    fprintf('Final RMS = %.6f nm\n',fixed_final_RMS_nm(c));

    fprintf('Correction = %.4f %%\n',fixed_correction_percent(c));

    fprintf('\n========== ADAPTIVE WITH CLIPPING ==========\n');

    fprintf('Final RMS = %.6f nm\n',clipped_final_RMS_nm(c));

    fprintf('Correction = %.4f %%\n',clipped_correction_percent(c));

    fprintf('Maximum command = %.4f nm\n', ...
        clipped_max_command_nm(c));

    fprintf('Maximum slew = %.4f nm/s\n', ...
        clipped_max_slew_nm_s(c));

    fprintf('\n========== CONSTRAINED ADAPTIVE ==========\n');

    fprintf('Final RMS = %.6f nm\n',constrained_final_RMS_nm(c));

    fprintf('Correction = %.4f %%\n', ...
        constrained_correction_percent(c));

    fprintf('Maximum command = %.4f nm\n', ...
        constrained_max_command_nm(c));

    fprintf('Maximum slew = %.4f nm/s\n', ...
        constrained_max_slew_nm_s(c));

    fprintf('Slew-limited samples = %d\n', ...
        constrained_limited_samples(c));

    fprintf('\n========== OPTIMISER DIAGNOSTICS ==========\n');

    fprintf('Mean iterations = %.2f\n', ...
        mean_optimisation_iterations(c));

    fprintf('Maximum iterations = %d\n', ...
        maximum_optimisation_iterations(c));

    fprintf('Converged samples = %.3f %%\n', ...
        optimisation_converged_fraction(c));

    fprintf('Mean KKT residual = %.6e\n', ...
        optimisation_mean_kkt_residual(c));

    fprintf('Maximum KKT residual = %.6e\n', ...
        optimisation_max_kkt_residual(c));

    fprintf('\nCase %d completed.\n',c);

    clear T_history;

end

%% 11. FINAL COMPARISON TABLE

Results = table( ...
    case_names, ...
    fixed_final_RMS_nm, ...
    clipped_final_RMS_nm, ...
    constrained_final_RMS_nm, ...
    fixed_max_RMS_nm, ...
    clipped_max_RMS_nm, ...
    constrained_max_RMS_nm, ...
    fixed_correction_percent, ...
    clipped_correction_percent, ...
    constrained_correction_percent, ...
    constrained_max_command_nm, ...
    constrained_max_slew_nm_s, ...
    mean_optimisation_iterations, ...
    optimisation_converged_fraction, ...
    'VariableNames',{ ...
    'Case', ...
    'FixedFinalRMS_nm', ...
    'ClippedFinalRMS_nm', ...
    'ConstrainedFinalRMS_nm', ...
    'FixedMaximumRMS_nm', ...
    'ClippedMaximumRMS_nm', ...
    'ConstrainedMaximumRMS_nm', ...
    'FixedCorrectionPercent', ...
    'ClippedCorrectionPercent', ...
    'ConstrainedCorrectionPercent', ...
    'ConstrainedMaximumCommand_nm', ...
    'ConstrainedMaximumSlew_nm_s', ...
    'MeanIterations', ...
    'ConvergedSamplesPercent'});

fprintf('\n========================================\n');

fprintf(' STAGE 8.13 FINAL COMPARISON\n');

fprintf('========================================\n');

disp(Results);

%% 12. CONSTRAINED OPTIMISER IMPROVEMENT

improvement_over_clipped_percent = ...
    (clipped_final_RMS_nm-constrained_final_RMS_nm)./ ...
    clipped_final_RMS_nm*100;

fprintf('\n========== IMPROVEMENT OVER CLIPPING ==========\n');

for c = 1:number_of_cases

    fprintf('%s: %.4f %%\n', ...
        case_names(c),improvement_over_clipped_percent(c));

end

%% 13. COMBINED UNCERTAINTY SUMMARY

fprintf('\n========== COMBINED UNCERTAINTY ==========\n');

fprintf('Fixed final RMS = %.6f nm\n',fixed_final_RMS_nm(8));

fprintf('Clipped adaptive final RMS = %.6f nm\n', ...
    clipped_final_RMS_nm(8));

fprintf('Constrained final RMS = %.6f nm\n', ...
    constrained_final_RMS_nm(8));

fprintf('Maximum actuator command = %.6f nm\n', ...
    constrained_max_command_nm(8));

fprintf('Maximum actuator slew = %.6f nm/s\n', ...
    constrained_max_slew_nm_s(8));

fprintf('Converged samples = %.4f %%\n', ...
    optimisation_converged_fraction(8));

%% 14. PHYSICAL LIMIT VERIFICATION

fprintf('\n========================================\n');

fprintf(' PHYSICAL CONSTRAINT VERIFICATION\n');

fprintf('========================================\n');

stroke_pass = all(constrained_max_command_nm <= ...
    stroke_limit_nm+1e-7);

slew_pass = all(constrained_max_slew_nm_s <= ...
    slew_rate_limit+1e-7);

fprintf('Stroke constraint: %s\n',pass_fail_text(stroke_pass));

fprintf('Slew-rate constraint: %s\n',pass_fail_text(slew_pass));

fprintf('Maximum stroke observed = %.6f nm\n', ...
    max(constrained_max_command_nm));

fprintf('Maximum slew observed = %.6f nm/s\n', ...
    max(constrained_max_slew_nm_s));

%% 15. OUTPUT FOLDER

output_folder = 'Stage8_13_Figures';

if ~exist(output_folder,'dir')
    mkdir(output_folder);
end

%% 16. FIGURE 1: FINAL RMS COMPARISON

fig1 = figure('Name','Stage 8.13 Final RMS Comparison');

bar([fixed_final_RMS_nm, ...
     clipped_final_RMS_nm, ...
     constrained_final_RMS_nm]);

grid on;

ylabel('Final residual RMS OPD (nm)');

xlabel('Uncertainty case');

title('Fixed, Clipped and Constrained Compensation');

xticks(1:number_of_cases);

xticklabels(case_names);

xtickangle(35);

legend('Fixed','Adaptive with clipping', ...
    'Constrained adaptive','Location','best');

save_stage813_figure(fig1,output_folder, ...
    'Stage8_13_Final_RMS_Comparison');

%% 17. FIGURE 2: COMBINED UNCERTAINTY RMS HISTORY

fig2 = figure('Name','Stage 8.13 Combined RMS History');

plot(time,fixed_RMS_history_nm(:,8),'LineWidth',1.2);

hold on;

plot(time,clipped_RMS_history_nm(:,8),'LineWidth',1.2);

plot(time,constrained_RMS_history_nm(:,8),'LineWidth',1.2);

grid on;

xlabel('Time (s)');

ylabel('Residual RMS OPD (nm)');

title('Combined Uncertainty: RMS Comparison');

legend('Fixed','Adaptive with clipping', ...
    'Constrained adaptive','Location','best');

save_stage813_figure(fig2,output_folder, ...
    'Stage8_13_Combined_RMS_History');

%% 18. FIGURE 3: FINAL OPD PROFILES

fig3 = figure('Name','Stage 8.13 Final OPD Profiles');

plot(r*1e3,fixed_final_profiles_nm(8,:), ...
    'LineWidth',1.2);

hold on;

plot(r*1e3,clipped_final_profiles_nm(8,:), ...
    'LineWidth',1.2);

plot(r*1e3,constrained_final_profiles_nm(8,:), ...
    'LineWidth',1.2);

grid on;

xlabel('Radial position (mm)');

ylabel('Residual OPD (nm)');

title('Combined Uncertainty: Final Residual OPD');

legend('Fixed','Adaptive with clipping', ...
    'Constrained adaptive','Location','best');

save_stage813_figure(fig3,output_folder, ...
    'Stage8_13_Final_OPD_Profiles');

%% 19. FIGURE 4: CONSTRAINED ACTUATOR COMMANDS

fig4 = figure('Name','Stage 8.13 Constrained Actuator Commands');

plot(time,combined_constrained_commands_nm', ...
    'LineWidth',1.0);

hold on;

yline(stroke_limit_nm,'--');

yline(-stroke_limit_nm,'--');

grid on;

xlabel('Time (s)');

ylabel('Actuator displacement (nm)');

title('Constrained Actuator Commands: Combined Uncertainty');

actuator_labels = arrayfun( ...
    @(x)sprintf('Actuator %d',x), ...
    1:Nactuators,'UniformOutput',false);

legend([actuator_labels, ...
    {'Upper stroke','Lower stroke'}], ...
    'Location','bestoutside');

save_stage813_figure(fig4,output_folder, ...
    'Stage8_13_Constrained_Actuator_Commands');

%% 20. FIGURE 5: IMPROVEMENT OVER CLIPPING

fig5 = figure('Name','Stage 8.13 Improvement');

bar(improvement_over_clipped_percent);

grid on;

ylabel('Final RMS improvement (%)');

xlabel('Uncertainty case');

title('Constrained Optimisation Improvement');

xticks(1:number_of_cases);

xticklabels(case_names);

xtickangle(35);

save_stage813_figure(fig5,output_folder, ...
    'Stage8_13_Improvement');

%% 21. FIGURE 6: OPTIMISER ITERATIONS

fig6 = figure('Name','Stage 8.13 Optimiser Iterations');

bar(mean_optimisation_iterations);

grid on;

ylabel('Mean iterations per sample');

xlabel('Uncertainty case');

title('Active-Set Optimiser Computational Effort');

xticks(1:number_of_cases);

xticklabels(case_names);

xtickangle(35);

save_stage813_figure(fig6,output_folder, ...
    'Stage8_13_Optimiser_Iterations');

%% 22. FIGURE 7: KKT RESIDUALS

fig7 = figure('Name','Stage 8.13 KKT Residuals');

bar(optimisation_max_kkt_residual);

grid on;

ylabel('Maximum projected KKT residual');

xlabel('Uncertainty case');

title('Active-Set Optimiser KKT Diagnostics');

xticks(1:number_of_cases);

xticklabels(case_names);

xtickangle(35);

save_stage813_figure(fig7,output_folder, ...
    'Stage8_13_KKT_Residuals');

%% 23. FIGURE 8: SLEW-RATE COMPARISON

fig8 = figure('Name','Stage 8.13 Slew Rate');

bar([clipped_max_slew_nm_s,constrained_max_slew_nm_s]);

hold on;

yline(slew_rate_limit,'--');

grid on;

ylabel('Maximum actuator slew rate (nm/s)');

xlabel('Uncertainty case');

title('Actuator Slew-Rate Verification');

xticks(1:number_of_cases);

xticklabels(case_names);

xtickangle(35);

legend('Clipped adaptive','Constrained adaptive', ...
    'Slew-rate limit','Location','best');

save_stage813_figure(fig8,output_folder, ...
    'Stage8_13_Slew_Rate_Comparison');

%% 24. SAVE RESULTS

save('photothermal_stage8_13_results.mat', ...
    'Results', ...
    'case_names', ...
    'time', ...
    'r', ...
    'area', ...
    'weights', ...
    'fixed_RMS_history_nm', ...
    'clipped_RMS_history_nm', ...
    'constrained_RMS_history_nm', ...
    'fixed_final_profiles_nm', ...
    'clipped_final_profiles_nm', ...
    'constrained_final_profiles_nm', ...
    'combined_clipped_commands_nm', ...
    'combined_constrained_commands_nm', ...
    'fixed_final_RMS_nm', ...
    'clipped_final_RMS_nm', ...
    'constrained_final_RMS_nm', ...
    'fixed_max_RMS_nm', ...
    'clipped_max_RMS_nm', ...
    'constrained_max_RMS_nm', ...
    'fixed_correction_percent', ...
    'clipped_correction_percent', ...
    'constrained_correction_percent', ...
    'constrained_max_command_nm', ...
    'clipped_max_slew_nm_s', ...
    'constrained_max_slew_nm_s', ...
    'clipped_limited_samples', ...
    'constrained_limited_samples', ...
    'mean_optimisation_iterations', ...
    'maximum_optimisation_iterations', ...
    'optimisation_converged_fraction', ...
    'optimisation_mean_kkt_residual', ...
    'optimisation_max_kkt_residual', ...
    'improvement_over_clipped_percent', ...
    'maximum_temperature_K', ...
    'final_centre_temperature_K', ...
    'final_mean_temperature_K', ...
    'final_edge_temperature_K', ...
    'stroke_limit_nm', ...
    'actuator_tau', ...
    'slew_rate_limit', ...
    'maximum_iterations', ...
    'optimisation_tolerance', ...
    'Q', ...
    'H');

%% 25. COMPLETION

fprintf('\n========================================\n');

fprintf(' STAGE 8.13 COMPLETED\n');

fprintf('========================================\n');

fprintf('Results file:\n');

fprintf('photothermal_stage8_13_results.mat\n');

fprintf('\nFigure folder:\n');

fprintf('%s\n',output_folder);

fprintf('\nAll figures saved as editable FIG and 300-DPI PNG.\n');

fprintf('\nPhysical stroke constraint: %s\n', ...
    pass_fail_text(stroke_pass));

fprintf('Physical slew constraint: %s\n', ...
    pass_fail_text(slew_pass));

fprintf('\n========================================\n');

%% ================================================================
% LOCAL FUNCTION 1: RADIAL THERMAL MODEL
%% ================================================================

function dTdt = radial_rhs_stage813(~,T,P)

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

    % Gaussian laser intensity

    intensity = (2*P.Pin/(pi*P.w^2))* ...
        exp(-2*P.r.^2/P.w^2);

    absorbed_heat_flux = P.absorption*intensity;

    Q_absorbed = absorbed_heat_flux.*P.area;

    % Heat loss through both faces

    Q_face_loss = ...
        2*P.h_face*(T-P.Tamb).*P.area;

    % Heat loss through outer cylindrical edge

    Q_edge_loss = zeros(N,1);

    Q_edge_loss(end) = ...
        P.h_edge*2*pi*P.R*P.L*(T(end)-P.Tamb);

    % Total thermal energy balance

    Q_net = Q_conduction+Q_absorbed ...
        -Q_face_loss-Q_edge_loss;

    dTdt = Q_net./P.cell_capacity;

end

%% ================================================================
% LOCAL FUNCTION 2: ACTIVE-SET BOX-CONSTRAINED OPTIMISER
%% ================================================================

function [x,iterations,converged,kkt_residual] = ...
    bounded_quadratic_active_set( ...
    Q,g,x0,stroke,max_iter,tolerance)

    % Objective:
    %
    % f(x) = 0.5*x'*Q*x + g'*x
    %
    % Constraints:
    %
    % -stroke <= x <= stroke
    %
    % Active-set method:
    %
    % 1. Solve reduced system for free variables.
    % 2. Move towards the candidate while maintaining feasibility.
    % 3. Activate a constraint when a bound is reached.
    % 4. Check KKT conditions for active variables.
    % 5. Release an active constraint if its KKT condition fails.
    % 6. Stop when all projected gradient conditions are satisfied.
    %
    % The Hessian Q is expected to be symmetric positive definite.

    n = numel(g);

    g = g(:);

    x = min(max(x0(:),-stroke),stroke);

    % Active status:
    %
    %  0 = free
    % -1 = lower bound
    % +1 = upper bound

    active = zeros(n,1);

    converged = false;

    % Numerical scales

    gradient_scale = max([ ...
        1, ...
        norm(g,inf), ...
        norm(Q*x,inf)]);

    kkt_tolerance = tolerance*gradient_scale;

    bound_tolerance = 1e-10*max(1,stroke);

    %% ACTIVE-SET ITERATIONS

    for iterations = 1:max_iter

        free = find(active == 0);

        fixed = find(active ~= 0);

        candidate = x;

        %% STEP 1: SOLVE REDUCED SYSTEM

        if ~isempty(free)

            if isempty(fixed)

                rhs = -g(free);

            else

                rhs = -(g(free)+Q(free,fixed)*x(fixed));

            end

            reduced_Q = Q(free,free);

            candidate(free) = reduced_Q\rhs;

        end

        %% STEP 2: DETERMINE WHETHER A BOUND IS CROSSED

        direction = candidate-x;

        alpha = 1;

        hit_variable = 0;

        hit_bound = 0;

        for j = free'

            if direction(j) > 0 && ...
                    candidate(j) > stroke+bound_tolerance

                alpha_j = (stroke-x(j))/direction(j);

                if alpha_j < alpha

                    alpha = alpha_j;

                    hit_variable = j;

                    hit_bound = stroke;

                end

            elseif direction(j) < 0 && ...
                    candidate(j) < -stroke-bound_tolerance

                alpha_j = (-stroke-x(j))/direction(j);

                if alpha_j < alpha

                    alpha = alpha_j;

                    hit_variable = j;

                    hit_bound = -stroke;

                end

            end

        end

        %% STEP 3: MOVE TO FIRST HIT BOUND

        if hit_variable ~= 0

            alpha = max(0,min(1,alpha));

            x = x+alpha*direction;

            x(hit_variable) = hit_bound;

            if hit_bound > 0

                active(hit_variable) = 1;

            else

                active(hit_variable) = -1;

            end

            continue;

        end

        %% STEP 4: ACCEPT FEASIBLE CANDIDATE

        x = candidate;

        x = min(max(x,-stroke),stroke);

        %% STEP 5: COMPUTE GRADIENT

        gradient = Q*x+g;

        %% STEP 6: CHECK ACTIVE-BOUND KKT CONDITIONS

        % At lower bound:
        % gradient >= 0
        %
        % At upper bound:
        % gradient <= 0
        %
        % A violation indicates that an active variable
        % should be released.

        release_variable = 0;

        largest_violation = kkt_tolerance;

        for j = 1:n

            if active(j) == -1

                violation = -gradient(j);

            elseif active(j) == 1

                violation = gradient(j);

            else

                continue;

            end

            if violation > largest_violation

                largest_violation = violation;

                release_variable = j;

            end

        end

        %% STEP 7: RELEASE THE MOST VIOLATED CONSTRAINT

        if release_variable ~= 0

            active(release_variable) = 0;

            continue;

        end

        %% STEP 8: CHECK FREE-VARIABLE STATIONARITY

        free = find(active == 0);

        if isempty(free)

            free_gradient = 0;

        else

            free_gradient = norm(gradient(free),inf);

        end

        %% STEP 9: CHECK PROJECTED KKT CONDITIONS

        if free_gradient <= kkt_tolerance

            converged = true;

            break;

        end

    end

    %% FINAL FEASIBILITY CHECK

    x = min(max(x,-stroke),stroke);

    %% FINAL PROJECTED GRADIENT RESIDUAL

    gradient = Q*x+g;

    projected_gradient = zeros(n,1);

    for j = 1:n

        if x(j) <= -stroke+bound_tolerance

            projected_gradient(j) = min(gradient(j),0);

        elseif x(j) >= stroke-bound_tolerance

            projected_gradient(j) = max(gradient(j),0);

        else

            projected_gradient(j) = gradient(j);

        end

    end

    kkt_residual = norm(projected_gradient,inf);

    % Final convergence verification

    if kkt_residual <= kkt_tolerance

        converged = true;

    else

        converged = false;

    end

end

%% ================================================================
% LOCAL FUNCTION 3: SAVE FIGURES
%% ================================================================

function save_stage813_figure(fig,folder,filename)

    fig_file = fullfile(folder,[filename '.fig']);

    png_file = fullfile(folder,[filename '.png']);

    savefig(fig,fig_file);

    exportgraphics(fig,png_file,'Resolution',300);

end

%% ================================================================
% LOCAL FUNCTION 4: PASS/FAIL TEXT
%% ================================================================

function result = pass_fail_text(condition)

    if condition

        result = 'PASS';

    else

        result = 'FAIL';

    end

end
