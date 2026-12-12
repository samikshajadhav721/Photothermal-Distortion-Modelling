
%% ================================================================
%  STAGE 8.14: SENSOR NOISE AND DELAY ROBUSTNESS
%
%  Project:
%  Photothermal Distortion Modelling and Adaptive Compensation
%  in Precision Optical Components
%
%  Purpose:
%  Evaluate the effect of sensor noise and measurement delay on:
%    1. Fixed nominal compensation
%    2. Clipped adaptive compensation
%    3. Constrained adaptive compensation
%
%  The constrained controller uses a box-constrained least-squares
%  active-set optimiser.
%
%  Important assumptions:
%    - Idealised OPD disturbance measurement.
%    - Sensor noise is added independently at each radial cell.
%    - Measurement delay is represented by integer sample delay.
%    - Perfect actuator telemetry is assumed when estimating the
%      thermal disturbance separately from mirror deformation.
%    - No experimental wavefront sensor is modelled.
%
%  Input:
%    photothermal_stage8_8_results.mat
%
%  Outputs:
%    photothermal_stage8_14_results.mat
%    Stage8_14_Figures/*.fig
%    Stage8_14_Figures/*.png
%
%  All figures are saved as editable FIG and 300-dpi PNG.
%% ================================================================

clc;
clear;
close all;

fprintf('\n');
fprintf('============================================================\n');
fprintf(' STAGE 8.14: SENSOR NOISE AND DELAY ROBUSTNESS\n');
fprintf('============================================================\n\n');

rng(42,'twister');

%% ================================================================
%  SECTION 1: LOAD STAGE 8.8 ACTUATOR DATA
%% ================================================================

input_file = 'photothermal_stage8_8_results.mat';

if ~isfile(input_file)
    error(['Required file not found: ',input_file, ...
        '\nPlace the Stage 8.8 MAT file in the current MATLAB folder.']);
end

loaded_data = load(input_file);

required_variables = {'F','actual_commands_nm','time'};

for q = 1:numel(required_variables)
    if ~isfield(loaded_data,required_variables{q})
        error('Variable "%s" is missing from the Stage 8.8 MAT file.', ...
            required_variables{q});
    end
end

F = loaded_data.F;
actual_commands_nm = loaded_data.actual_commands_nm;
time = loaded_data.time(:)';

clear loaded_data;

[N,number_of_actuators] = size(F);

dt = mean(diff(time));
number_of_samples = numel(time);

if abs(dt-0.025) > 1e-8
    warning('Time step is %.6f s rather than the expected 0.025 s.',dt);
end

if size(actual_commands_nm,1) ~= number_of_actuators
    error('Actuator command dimensions do not match the influence matrix.');
end

if size(actual_commands_nm,2) ~= number_of_samples
    error('Actuator command time dimension does not match time vector.');
end

% Stage 8.8 slew-rate cases were stored in this order:
% [0.5, 1, 2, 5, 10] nm/s.
selected_history = 4;

if ndims(actual_commands_nm) < 3 || ...
        size(actual_commands_nm,3) < selected_history
    error('The required 5 nm/s actuator history is unavailable.');
end

fixed_commands_nm = actual_commands_nm(:,:,selected_history);

fprintf('Stage 8.8 actuator data loaded.\n\n');

fprintf('========== MODEL DIMENSIONS ==========\n');
fprintf('Radial cells       = %d\n',N);
fprintf('Actuators          = %d\n',number_of_actuators);
fprintf('Time samples       = %d\n',number_of_samples);
fprintf('Time step          = %.4f seconds\n',dt);
fprintf('Total duration     = %.2f seconds\n',time(end));
fprintf('Selected slew rate = 5 nm/s\n\n');

%% ================================================================
%  SECTION 2: PHYSICAL PARAMETERS
%% ================================================================

% Optical window geometry

R = 0.025;                   % Radius (m)
L = 0.005;                   % Thickness (m)

% Fused silica properties

rho = 2200;                  % Density (kg/m^3)
cp = 703;                    % Specific heat (J/kg/K)
k_nominal = 1.38;            % Thermal conductivity (W/m/K)

alpha = 0.55e-6;             % Thermal expansion coefficient (1/K)
dn_dT_nominal = 1.0e-5;      % Thermo-optic coefficient (1/K)
n0 = 1.45;                   % Refractive index

% Environmental conditions

Tamb = 293.15;               % Ambient temperature (K)
h = 8;                       % Convection coefficient (W/m^2/K)
epsilon = 0.85;              % Emissivity
sigma = 5.670374e-8;         % Stefan-Boltzmann constant

hrad = 4*epsilon*sigma*Tamb^3;

h_face = h + hrad;
h_edge = h + hrad;

% Laser

Pin = 10;                    % Incident power (W)
beam_radius = 0.005;         % Gaussian beam radius (m)

% Absorption schedule

absorption_schedule = [0.001,0.005,0.010];

% Time intervals

schedule_edges = [0,500,1000,1500];

% Deformable mirror

stroke_limit_nm = 75;
actuator_tau = 1.0;
maximum_slew_nm_s = 5.0;

% Numerical settings

maximum_optimizer_iterations = 100;
optimizer_tolerance = 1e-7;

fprintf('========== PHYSICAL PARAMETERS ==========\n');
fprintf('Window radius             = %.3f mm\n',R*1000);
fprintf('Window thickness          = %.3f mm\n',L*1000);
fprintf('Laser power               = %.2f W\n',Pin);
fprintf('Gaussian beam radius      = %.2f mm\n',beam_radius*1000);
fprintf('Stroke limit              = +/- %.1f nm\n',stroke_limit_nm);
fprintf('Actuator time constant    = %.2f s\n',actuator_tau);
fprintf('Maximum slew rate         = %.2f nm/s\n',maximum_slew_nm_s);
fprintf('Face heat transfer        = %.4f W/m^2/K\n',h_face);
fprintf('Edge heat transfer        = %.4f W/m^2/K\n\n',h_edge);

%% ================================================================
%  SECTION 3: RADIAL FINITE-VOLUME GRID
%% ================================================================

dr = R/N;

radial_edges = linspace(0,R,N+1);

r = 0.5*(radial_edges(1:end-1) + ...
         radial_edges(2:end));

r = r(:);

area = pi*(radial_edges(2:end).^2 - ...
           radial_edges(1:end-1).^2);

area = area(:);

weights = area/sum(area);

% Gaussian laser intensity

I0 = 2*Pin/(pi*beam_radius^2);

laser_intensity = I0*exp(-2*r.^2/beam_radius^2);

% Interface radii

interface_radius = radial_edges(2:end-1);

fprintf('Radial grid prepared.\n');
fprintf('Total illuminated optical area = %.6e m^2\n',sum(area));
fprintf('Peak incident intensity        = %.4f W/m^2\n\n',I0);

%% ================================================================
%  SECTION 4: DEFORMABLE MIRROR MODEL
%% ================================================================

B = 2*F;

% Weighted least-squares objective:
%
% Minimise:
%
%   (OPD + B*u)' W (OPD + B*u)
%
% where:
%   OPD = thermal disturbance
%   B   = 2F, reflective mirror factor
%   u   = actuator commands
%   W   = radial area weighting

H = B'*(weights.*B);

H = 0.5*(H+H');

% Small numerical regularisation

H = H + 1e-12*eye(number_of_actuators);

fprintf('========== OPTIMISATION MODEL ==========\n');
fprintf('Influence matrix size = %d x %d\n',size(F,1),size(F,2));
fprintf('Control matrix size   = %d x %d\n',size(B,1),size(B,2));
fprintf('Condition number      = %.6f\n\n',cond(H));

%% ================================================================
%  SECTION 5: MODEL UNCERTAINTY CASES
%% ================================================================

case_names = {
    'Nominal'
    'Absorption -20%'
    'Absorption +20%'
    'Conductivity -20%'
    'Conductivity +20%'
    'Thermo-optic -20%'
    'Thermo-optic +20%'
    'Combined uncertainty'
    };

number_of_cases = numel(case_names);

absorption_scale = ones(number_of_cases,1);
conductivity_scale = ones(number_of_cases,1);
thermo_optic_scale = ones(number_of_cases,1);

absorption_scale(2) = 0.80;
absorption_scale(3) = 1.20;

conductivity_scale(4) = 0.80;
conductivity_scale(5) = 1.20;

thermo_optic_scale(6) = 0.80;
thermo_optic_scale(7) = 1.20;

absorption_scale(8) = 1.20;
conductivity_scale(8) = 0.80;
thermo_optic_scale(8) = 1.20;

%% ================================================================
%  SECTION 6: SENSOR CONFIGURATIONS
%% ================================================================

sensor_names = {
    'Ideal'
    'Low noise'
    'Moderate noise'
    'High noise'
    'Delay 0.10 s'
    'Delay 0.25 s'
    'Noise + delay'
    'Severe noise + delay'
    };

sensor_noise_levels = [
    0.0
    0.1
    0.5
    1.0
    0.0
    0.0
    0.5
    1.0
    ];

sensor_delays = [
    0.00
    0.00
    0.00
    0.00
    0.10
    0.25
    0.10
    0.25
    ];

number_of_sensor_cases = numel(sensor_names);

delay_samples = round(sensor_delays/dt);

if any(abs(delay_samples*dt-sensor_delays) > 1e-10)
    error('A sensor delay is not an integer multiple of the time step.');
end

fprintf('========== SENSOR CONFIGURATIONS ==========\n');

for s = 1:number_of_sensor_cases
    fprintf('%d. %-22s Noise = %.2f nm, Delay = %.2f s, Samples = %d\n', ...
        s,sensor_names{s},sensor_noise_levels(s), ...
        sensor_delays(s),delay_samples(s));
end

fprintf('\n');

%% ================================================================
%  SECTION 7: PREALLOCATE RESULTS
%% ================================================================

fixed_final_RMS_nm = zeros(number_of_cases,number_of_sensor_cases);
clipped_final_RMS_nm = zeros(number_of_cases,number_of_sensor_cases);
constrained_final_RMS_nm = zeros(number_of_cases,number_of_sensor_cases);

fixed_max_RMS_nm = zeros(number_of_cases,number_of_sensor_cases);
clipped_max_RMS_nm = zeros(number_of_cases,number_of_sensor_cases);
constrained_max_RMS_nm = zeros(number_of_cases,number_of_sensor_cases);

fixed_correction_percent = zeros(number_of_cases,number_of_sensor_cases);
clipped_correction_percent = zeros(number_of_cases,number_of_sensor_cases);
constrained_correction_percent = zeros(number_of_cases,number_of_sensor_cases);

clipped_max_command_nm = zeros(number_of_cases,number_of_sensor_cases);
constrained_max_command_nm = zeros(number_of_cases,number_of_sensor_cases);

clipped_max_slew_nm_s = zeros(number_of_cases,number_of_sensor_cases);
constrained_max_slew_nm_s = zeros(number_of_cases,number_of_sensor_cases);

clipped_slew_limited_samples = zeros(number_of_cases,number_of_sensor_cases);
constrained_slew_limited_samples = zeros(number_of_cases,number_of_sensor_cases);

constrained_mean_iterations = zeros(number_of_cases,number_of_sensor_cases);
constrained_max_iterations = zeros(number_of_cases,number_of_sensor_cases);

constrained_convergence_percent = zeros(number_of_cases,number_of_sensor_cases);
constrained_max_KKT_residual = zeros(number_of_cases,number_of_sensor_cases);

sensor_measurement_error_RMS_nm = zeros(number_of_cases,number_of_sensor_cases);

% Combined uncertainty time histories

combined_fixed_RMS_history = zeros(number_of_sensor_cases,number_of_samples);
combined_clipped_RMS_history = zeros(number_of_sensor_cases,number_of_samples);
combined_constrained_RMS_history = zeros(number_of_sensor_cases,number_of_samples);

combined_clipped_commands_nm = zeros(number_of_actuators,number_of_samples,number_of_sensor_cases);
combined_constrained_commands_nm = zeros(number_of_actuators,number_of_samples,number_of_sensor_cases);

combined_sensor_error_history = zeros(number_of_sensor_cases,number_of_samples);

combined_fixed_final_profile = zeros(N,number_of_sensor_cases);
combined_clipped_final_profile = zeros(N,number_of_sensor_cases);
combined_constrained_final_profile = zeros(N,number_of_sensor_cases);

% Optimiser diagnostics

total_optimizer_calls = zeros(number_of_cases,number_of_sensor_cases);
total_optimizer_failures = zeros(number_of_cases,number_of_sensor_cases);

%% ================================================================
%  SECTION 8: FIGURE OUTPUT FOLDER
%% ================================================================

figure_folder = 'Stage8_14_Figures';

if ~exist(figure_folder,'dir')
    mkdir(figure_folder);
end

%% ================================================================
%  SECTION 9: MAIN UNCERTAINTY AND SENSOR LOOPS
%% ================================================================

for c = 1:number_of_cases

    fprintf('\n');
    fprintf('============================================================\n');
    fprintf(' MODEL CASE %d/%d: %s\n',c,number_of_cases,case_names{c});
    fprintf('============================================================\n');

    %% ------------------------------------------------------------
    %  9.1 Actual physical parameters for this uncertainty case
    %% ------------------------------------------------------------

    k_actual = k_nominal*conductivity_scale(c);

    dn_dT_actual = dn_dT_nominal*thermo_optic_scale(c);

    absorption_actual = absorption_schedule*absorption_scale(c);

    fprintf('Conductivity       = %.5f W/m/K\n',k_actual);
    fprintf('Thermo-optic coeff = %.6e 1/K\n',dn_dT_actual);
    fprintf('Absorption schedule = %.4f, %.4f, %.4f\n', ...
        absorption_actual(1), ...
        absorption_actual(2), ...
        absorption_actual(3));

    %% ------------------------------------------------------------
    %  9.2 Calculate actual thermal history
    %% ------------------------------------------------------------

    fprintf('Calculating thermal history...\n');

    T_history = zeros(N,number_of_samples);

    T_initial = Tamb*ones(N,1);

    for segment = 1:3

        segment_start = schedule_edges(segment);
        segment_end = schedule_edges(segment+1);

        segment_indices = find( ...
            time >= segment_start-1e-10 & ...
            time <= segment_end+1e-10);

        if numel(segment_indices) < 2
            error('Insufficient samples in thermal schedule segment.');
        end

        segment_time = time(segment_indices);

        current_absorption = absorption_actual(segment);

        thermal_options = odeset( ...
            'RelTol',1e-7, ...
            'AbsTol',1e-9);

        [~,T_segment] = ode15s( ...
            @(t_local,T_local) radial_rhs_stage814( ...
                t_local,T_local, ...
                r,area,interface_radius, ...
                R,L,N,dr, ...
                rho,cp,k_actual, ...
                h_face,h_edge, ...
                Tamb, ...
                laser_intensity, ...
                current_absorption), ...
            segment_time, ...
            T_initial, ...
            thermal_options);

        if segment == 1
            T_history(:,segment_indices) = T_segment';
        else
            % Avoid overwriting the common segment boundary.
            T_history(:,segment_indices(2:end)) = ...
                T_segment(2:end,:)';
        end

        T_initial = T_segment(end,:)';

        fprintf('  Segment %d completed: %.0f to %.0f s\n', ...
            segment,segment_start,segment_end);

    end

    %% ------------------------------------------------------------
    %  9.3 Convert thermal history to piston-removed OPD
    %% ------------------------------------------------------------

    optical_coefficient = L*(dn_dT_actual+n0*alpha);

    raw_OPD_history = optical_coefficient*(T_history-Tamb);

    % Remove area-weighted piston at every time sample.

    piston_history = weights'*raw_OPD_history;

    OPD_history = raw_OPD_history - ...
        ones(N,1)*piston_history;

    OPD_history = OPD_history*1e9;

    clear T_history raw_OPD_history piston_history;

    % Actual thermal disturbance RMS

    actual_disturbance_RMS = sqrt( ...
        sum(weights.*OPD_history.^2,1));

    %% ------------------------------------------------------------
    %  9.4 Loop through sensor configurations
    %% ------------------------------------------------------------

    for s = 1:number_of_sensor_cases

        fprintf('\n  Sensor case %d/%d: %s\n', ...
            s,number_of_sensor_cases,sensor_names{s});

        noise_level = sensor_noise_levels(s);
        number_of_delay_samples = delay_samples(s);

        %% --------------------------------------------------------
        %  Controller state initialisation
        %% --------------------------------------------------------

        clipped_state = zeros(number_of_actuators,1);
        constrained_state = zeros(number_of_actuators,1);

        clipped_previous_target = zeros(number_of_actuators,1);
        constrained_previous_target = zeros(number_of_actuators,1);

        clipped_RMS_history = zeros(1,number_of_samples);
        constrained_RMS_history = zeros(1,number_of_samples);

        fixed_RMS_history = zeros(1,number_of_samples);

        sensor_error_squared_sum = 0;

        clipped_max_command = 0;
        constrained_max_command = 0;

        clipped_max_slew = 0;
        constrained_max_slew = 0;

        clipped_slew_count = 0;
        constrained_slew_count = 0;

        optimizer_iterations = zeros(1,number_of_samples);
        optimizer_KKT = zeros(1,number_of_samples);
        optimizer_converged = false(1,number_of_samples);

        optimizer_calls = 0;
        optimizer_failures = 0;

        clipped_final_profile = zeros(N,1);
        constrained_final_profile = zeros(N,1);

        %% --------------------------------------------------------
        %  9.5 Time-dependent compensation
        %% --------------------------------------------------------

        for j = 1:number_of_samples

            %% Actual current thermal disturbance

            OPD_actual = OPD_history(:,j);

            %% Delayed sensor measurement

            source_index = j-number_of_delay_samples;

            if source_index < 1
                OPD_delayed = zeros(N,1);
            else
                OPD_delayed = OPD_history(:,source_index);
            end

            %% Add sensor noise

            if noise_level > 0
                sensor_noise = noise_level*randn(N,1);
            else
                sensor_noise = zeros(N,1);
            end

            OPD_sensor = OPD_delayed + sensor_noise;

            % Remove measured piston.

            sensor_piston = sum(weights.*OPD_sensor);

            OPD_sensor = OPD_sensor-sensor_piston;

            %% Sensor measurement error

            measurement_error = OPD_sensor-OPD_actual;

            measurement_error_RMS = sqrt( ...
                sum(weights.*measurement_error.^2));

            sensor_error_squared_sum = ...
                sensor_error_squared_sum + measurement_error_RMS^2;

            %% Fixed nominal controller

            fixed_mirror_OPD = B*fixed_commands_nm(:,j);

            fixed_residual = OPD_actual+fixed_mirror_OPD;

            fixed_residual = fixed_residual- ...
                sum(weights.*fixed_residual);

            fixed_RMS_history(j) = sqrt( ...
                sum(weights.*fixed_residual.^2));

            %% Sensor-based least-squares gradient

            gradient_linear = B'*(weights.*OPD_sensor);

            %% ====================================================
            %  CLIPPED ADAPTIVE CONTROLLER
            %% ====================================================

            clipped_target = -(H\gradient_linear);

            clipped_target = min(max(clipped_target, ...
                -stroke_limit_nm),stroke_limit_nm);

            % First-order actuator response

            clipped_delta = (dt/actuator_tau)* ...
                (clipped_target-clipped_state);

            % Slew-rate limitation

            clipped_delta_unlimited = clipped_delta;

            maximum_delta = maximum_slew_nm_s*dt;

            clipped_delta = min(max(clipped_delta, ...
                -maximum_delta),maximum_delta);

            if any(abs(clipped_delta-clipped_delta_unlimited)>1e-12)
                clipped_slew_count = clipped_slew_count+1;
            end

            clipped_state = clipped_state+clipped_delta;

            clipped_slew_now = max(abs(clipped_delta))/dt;

            clipped_max_slew = max(clipped_max_slew, ...
                clipped_slew_now);

            clipped_max_command = max(clipped_max_command, ...
                max(abs(clipped_state)));

            clipped_previous_target = clipped_target;

            % True residual using actual thermal disturbance

            clipped_mirror_OPD = B*clipped_state;

            clipped_residual = OPD_actual+clipped_mirror_OPD;

            clipped_residual = clipped_residual- ...
                sum(weights.*clipped_residual);

            clipped_RMS_history(j) = sqrt( ...
                sum(weights.*clipped_residual.^2));

            %% ====================================================
            %  CONSTRAINED ADAPTIVE CONTROLLER
            %% ====================================================

            [constrained_target,iterations_now,kkt_now, ...
                converged_now] = bounded_quadratic_active_set( ...
                H,gradient_linear, ...
                -stroke_limit_nm,stroke_limit_nm, ...
                constrained_previous_target, ...
                maximum_optimizer_iterations, ...
                optimizer_tolerance);

            optimizer_calls = optimizer_calls+1;

            if ~converged_now
                optimizer_failures = optimizer_failures+1;
            end

            optimizer_iterations(j) = iterations_now;
            optimizer_KKT(j) = kkt_now;
            optimizer_converged(j) = converged_now;

            % First-order actuator response

            constrained_delta = (dt/actuator_tau)* ...
                (constrained_target-constrained_state);

            % Slew-rate limitation

            constrained_delta_unlimited = constrained_delta;

            constrained_delta = min(max(constrained_delta, ...
                -maximum_delta),maximum_delta);

            if any(abs(constrained_delta- ...
                    constrained_delta_unlimited)>1e-12)
                constrained_slew_count = ...
                    constrained_slew_count+1;
            end

            constrained_state = constrained_state+constrained_delta;

            constrained_slew_now = max(abs(constrained_delta))/dt;

            constrained_max_slew = max(constrained_max_slew, ...
                constrained_slew_now);

            constrained_max_command = max( ...
                constrained_max_command, ...
                max(abs(constrained_state)));

            constrained_previous_target = constrained_target;

            % True residual using actual thermal disturbance

            constrained_mirror_OPD = B*constrained_state;

            constrained_residual = OPD_actual+ ...
                constrained_mirror_OPD;

            constrained_residual = constrained_residual- ...
                sum(weights.*constrained_residual);

            constrained_RMS_history(j) = sqrt( ...
                sum(weights.*constrained_residual.^2));

            %% ----------------------------------------------------
            %  Store final residual profiles
            %% ----------------------------------------------------

            if j == number_of_samples

                clipped_final_profile = clipped_residual;

                constrained_final_profile = constrained_residual;

            end

            %% ----------------------------------------------------
            %  Store combined uncertainty time histories
            %
            %  IMPORTANT:
            %  Commands are stored after the actuator state update.
            %  This prevents zero-valued command plots.
            %% ----------------------------------------------------

            if c == 8

                combined_clipped_commands_nm(:,j,s) = clipped_state;

                combined_constrained_commands_nm(:,j,s) = ...
                    constrained_state;

                combined_sensor_error_history(s,j) = ...
                    measurement_error_RMS;

            end

        end

        %% ========================================================
        %  9.6 Calculate summary metrics
        %% ========================================================

        fixed_final = fixed_RMS_history(end);
        clipped_final = clipped_RMS_history(end);
        constrained_final = constrained_RMS_history(end);

        fixed_max = max(fixed_RMS_history);
        clipped_max = max(clipped_RMS_history);
        constrained_max = max(constrained_RMS_history);

        fixed_initial_RMS = actual_disturbance_RMS(1);

        if fixed_initial_RMS < 1e-12
            fixed_initial_RMS = actual_disturbance_RMS(end);
        end

        fixed_final_RMS_nm(c,s) = fixed_final;
        clipped_final_RMS_nm(c,s) = clipped_final;
        constrained_final_RMS_nm(c,s) = constrained_final;

        fixed_max_RMS_nm(c,s) = fixed_max;
        clipped_max_RMS_nm(c,s) = clipped_max;
        constrained_max_RMS_nm(c,s) = constrained_max;

        fixed_correction_percent(c,s) = ...
            100*(1-fixed_final/max(fixed_initial_RMS,eps));

        clipped_correction_percent(c,s) = ...
            100*(1-clipped_final/max(fixed_initial_RMS,eps));

        constrained_correction_percent(c,s) = ...
            100*(1-constrained_final/max(fixed_initial_RMS,eps));

        clipped_max_command_nm(c,s) = clipped_max_command;
        constrained_max_command_nm(c,s) = constrained_max_command;

        clipped_max_slew_nm_s(c,s) = clipped_max_slew;
        constrained_max_slew_nm_s(c,s) = constrained_max_slew;

        clipped_slew_limited_samples(c,s) = clipped_slew_count;
        constrained_slew_limited_samples(c,s) = ...
            constrained_slew_count;

        constrained_mean_iterations(c,s) = ...
            mean(optimizer_iterations);

        constrained_max_iterations(c,s) = ...
            max(optimizer_iterations);

        constrained_convergence_percent(c,s) = ...
            100*mean(optimizer_converged);

        constrained_max_KKT_residual(c,s) = ...
            max(optimizer_KKT);

        sensor_measurement_error_RMS_nm(c,s) = ...
            sqrt(sensor_error_squared_sum/number_of_samples);

        total_optimizer_calls(c,s) = optimizer_calls;
        total_optimizer_failures(c,s) = optimizer_failures;

        %% --------------------------------------------------------
        %  Store combined uncertainty histories and profiles
        %% --------------------------------------------------------

        if c == 8

            combined_fixed_RMS_history(s,:) = fixed_RMS_history;

            combined_clipped_RMS_history(s,:) = clipped_RMS_history;

            combined_constrained_RMS_history(s,:) = ...
                constrained_RMS_history;

            combined_clipped_final_profile(:,s) = ...
                clipped_final_profile;

            combined_constrained_final_profile(:,s) = ...
                constrained_final_profile;

            % Fixed final profile

            fixed_final_mirror = B*fixed_commands_nm(:,end);

            fixed_final_profile = OPD_history(:,end)+ ...
                fixed_final_mirror;

            fixed_final_profile = fixed_final_profile- ...
                sum(weights.*fixed_final_profile);

            combined_fixed_final_profile(:,s) = ...
                fixed_final_profile;

        end

        %% --------------------------------------------------------
        %  Print current sensor case
        %% --------------------------------------------------------

        fprintf('    Fixed final RMS       = %.6f nm\n',fixed_final);
        fprintf('    Clipped final RMS     = %.6f nm\n',clipped_final);
        fprintf('    Constrained final RMS = %.6f nm\n',constrained_final);

        fprintf('    Sensor error RMS      = %.6f nm\n', ...
            sensor_measurement_error_RMS_nm(c,s));

        fprintf('    Constrained max stroke = %.6f nm\n', ...
            constrained_max_command);

        fprintf('    Constrained max slew   = %.6f nm/s\n', ...
            constrained_max_slew);

        fprintf('    Optimiser convergence = %.2f %%\n', ...
            constrained_convergence_percent(c,s));

        fprintf('    Optimiser failures    = %d\n',optimizer_failures);

    end

    clear OPD_history OPD_delayed;
end

%% ================================================================
%  SECTION 10: VALIDATION OF IDEAL SENSOR CASE
%% ================================================================

fprintf('\n');
fprintf('============================================================\n');
fprintf(' IDEAL SENSOR VALIDATION\n');
fprintf('============================================================\n');

stage813_file = 'photothermal_stage8_13_results.mat';

if isfile(stage813_file)

    stage813_data = load(stage813_file);

    validation_names = {
        'fixed_final_RMS_nm'
        'clipped_final_RMS_nm'
        'constrained_final_RMS_nm'
        };

    validation_available = true;

    for q = 1:numel(validation_names)
        if ~isfield(stage813_data,validation_names{q})
            validation_available = false;
        end
    end

    if validation_available

        fprintf('Stage 8.13 comparison:\n\n');

        for c = 1:number_of_cases

            old_fixed = stage813_data.fixed_final_RMS_nm(c);
            old_clipped = stage813_data.clipped_final_RMS_nm(c);
            old_constrained = stage813_data.constrained_final_RMS_nm(c);

            new_fixed = fixed_final_RMS_nm(c,1);
            new_clipped = clipped_final_RMS_nm(c,1);
            new_constrained = constrained_final_RMS_nm(c,1);

            fprintf('%s\n',case_names{c});

            fprintf('  Fixed difference       = %.8f nm\n', ...
                abs(new_fixed-old_fixed));

            fprintf('  Clipped difference     = %.8f nm\n', ...
                abs(new_clipped-old_clipped));

            fprintf('  Constrained difference = %.8f nm\n\n', ...
                abs(new_constrained-old_constrained));

        end

    else

        fprintf(['Stage 8.13 MAT file found, but the expected ', ...
            'validation variables are unavailable.\n']);

    end

    clear stage813_data;

else

    fprintf(['Stage 8.13 MAT file not found. ', ...
        'Independent Stage 8.13 comparison skipped.\n']);

end

%% ================================================================
%  SECTION 11: RESULTS TABLES
%% ================================================================

fprintf('\n');
fprintf('============================================================\n');
fprintf(' STAGE 8.14 RESULTS SUMMARY\n');
fprintf('============================================================\n\n');

fprintf('COMBINED UNCERTAINTY CASE\n');
fprintf('------------------------------------------------------------\n');

fprintf('%-23s %12s %12s %12s\n', ...
    'Sensor','Fixed','Clipped','Constrained');

for s = 1:number_of_sensor_cases

    fprintf('%-23s %12.6f %12.6f %12.6f\n', ...
        sensor_names{s}, ...
        fixed_final_RMS_nm(8,s), ...
        clipped_final_RMS_nm(8,s), ...
        constrained_final_RMS_nm(8,s));

end

fprintf('\n');

fprintf('CONSTRAINED CONTROLLER DIAGNOSTICS: COMBINED UNCERTAINTY\n');
fprintf('------------------------------------------------------------\n');

fprintf('%-23s %12s %12s %12s %12s\n', ...
    'Sensor','Max stroke','Max slew','Convergence','Sensor error');

for s = 1:number_of_sensor_cases

    fprintf('%-23s %12.4f %12.4f %11.2f%% %12.4f\n', ...
        sensor_names{s}, ...
        constrained_max_command_nm(8,s), ...
        constrained_max_slew_nm_s(8,s), ...
        constrained_convergence_percent(8,s), ...
        sensor_measurement_error_RMS_nm(8,s));

end

fprintf('\n');

%% ================================================================
%  SECTION 12: FIGURE 1
%  COMBINED UNCERTAINTY FINAL RMS COMPARISON
%% ================================================================

fig = figure('Name','Stage 8.14 Final RMS Comparison', ...
    'Color','w');

bar([fixed_final_RMS_nm(8,:)', ...
     clipped_final_RMS_nm(8,:)', ...
     constrained_final_RMS_nm(8,:)']);

grid on;

ylabel('Final RMS OPD (nm)');
xlabel('Sensor configuration');

title('Combined Uncertainty: Final Residual RMS');

set(gca,'XTick',1:number_of_sensor_cases, ...
    'XTickLabel',sensor_names);

xtickangle(25);

legend('Fixed','Clipped adaptive','Constrained adaptive', ...
    'Location','northwest');

save_stage814_figure(fig,figure_folder, ...
    'Stage8_14_Fig01_Final_RMS_Comparison');

%% ================================================================
%  SECTION 13: FIGURE 2
%  COMBINED UNCERTAINTY RMS HISTORIES
%% ================================================================

severe_sensor_index = 8;

fig = figure('Name','Stage 8.14 Severe Sensor RMS History', ...
    'Color','w');

plot(time,combined_fixed_RMS_history(severe_sensor_index,:), ...
    'LineWidth',1.2);

hold on;

plot(time,combined_clipped_RMS_history(severe_sensor_index,:), ...
    'LineWidth',1.2);

plot(time,combined_constrained_RMS_history(severe_sensor_index,:), ...
    'LineWidth',1.2);

grid on;

xlabel('Time (s)');
ylabel('Residual RMS OPD (nm)');

title('Combined Uncertainty: Severe Noise and Delay');

legend('Fixed','Clipped adaptive','Constrained adaptive', ...
    'Location','best');

save_stage814_figure(fig,figure_folder, ...
    'Stage8_14_Fig02_Severe_Sensor_RMS_History');

%% ================================================================
%  SECTION 14: FIGURE 3
%  CONSTRAINED IMPROVEMENT OVER CLIPPED CONTROL
%% ================================================================

improvement_over_clipped = 100*( ...
    clipped_final_RMS_nm-constrained_final_RMS_nm)./ ...
    max(clipped_final_RMS_nm,eps);

fig = figure('Name','Stage 8.14 Improvement Heatmap', ...
    'Color','w');

imagesc(improvement_over_clipped);

colorbar;

xlabel('Sensor configuration');
ylabel('Model uncertainty case');

title('Constrained Controller Improvement over Clipped Controller');

set(gca,'XTick',1:number_of_sensor_cases, ...
    'XTickLabel',sensor_names);

set(gca,'YTick',1:number_of_cases, ...
    'YTickLabel',case_names);

xtickangle(30);

save_stage814_figure(fig,figure_folder, ...
    'Stage8_14_Fig03_Constrained_Improvement_Heatmap');

%% ================================================================
%  SECTION 15: FIGURE 4
%  SENSOR MEASUREMENT ERROR
%% ================================================================

fig = figure('Name','Stage 8.14 Sensor Measurement Error', ...
    'Color','w');

bar(sensor_measurement_error_RMS_nm(8,:));

grid on;

xlabel('Sensor configuration');
ylabel('Measurement error RMS (nm)');

title('Combined Uncertainty: Sensor Measurement Error');

set(gca,'XTick',1:number_of_sensor_cases, ...
    'XTickLabel',sensor_names);

xtickangle(25);

save_stage814_figure(fig,figure_folder, ...
    'Stage8_14_Fig04_Sensor_Measurement_Error');

%% ================================================================
%  SECTION 16: FIGURE 5
%  CONSTRAINED ACTUATOR COMMANDS
%% ================================================================

fig = figure('Name','Stage 8.14 Constrained Actuator Commands', ...
    'Color','w');

plot(time,combined_constrained_commands_nm(:,:,severe_sensor_index)', ...
    'LineWidth',0.8);

hold on;

yline(stroke_limit_nm,'--k','Stroke limit');
yline(-stroke_limit_nm,'--k');

grid on;

xlabel('Time (s)');
ylabel('Actuator command (nm)');

title('Constrained Actuator Commands: Severe Sensor Case');

legend(arrayfun(@(x)sprintf('Actuator %d',x), ...
    1:number_of_actuators,'UniformOutput',false), ...
    'Location','eastoutside');

save_stage814_figure(fig,figure_folder, ...
    'Stage8_14_Fig05_Constrained_Actuator_Commands');

%% ================================================================
%  SECTION 17: FIGURE 6
%  SLEW RATE COMPARISON
%% ================================================================

fig = figure('Name','Stage 8.14 Slew Rate Comparison', ...
    'Color','w');

bar([clipped_max_slew_nm_s(8,:)', ...
     constrained_max_slew_nm_s(8,:)']);

hold on;

yline(maximum_slew_nm_s,'--k','Maximum allowed slew');

grid on;

xlabel('Sensor configuration');
ylabel('Maximum actuator slew rate (nm/s)');

title('Combined Uncertainty: Actuator Slew Rate');

set(gca,'XTick',1:number_of_sensor_cases, ...
    'XTickLabel',sensor_names);

xtickangle(25);

legend('Clipped adaptive','Constrained adaptive', ...
    'Location','best');

save_stage814_figure(fig,figure_folder, ...
    'Stage8_14_Fig06_Slew_Rate_Comparison');

%% ================================================================
%  SECTION 18: FIGURE 7
%  CORRECTION PERCENTAGE
%% ================================================================

fig = figure('Name','Stage 8.14 Correction Percentage', ...
    'Color','w');

bar([fixed_correction_percent(8,:)', ...
     clipped_correction_percent(8,:)', ...
     constrained_correction_percent(8,:)']);

grid on;

xlabel('Sensor configuration');
ylabel('Correction (%)');

title('Combined Uncertainty: Compensation Performance');

set(gca,'XTick',1:number_of_sensor_cases, ...
    'XTickLabel',sensor_names);

xtickangle(25);

legend('Fixed','Clipped adaptive','Constrained adaptive', ...
    'Location','best');

save_stage814_figure(fig,figure_folder, ...
    'Stage8_14_Fig07_Correction_Percentage');

%% ================================================================
%  SECTION 19: FIGURE 8
%  ALL UNCERTAINTY CASES UNDER SEVERE SENSOR CONDITIONS
%% ================================================================

fig = figure('Name','Stage 8.14 Severe Sensor All Cases', ...
    'Color','w');

bar([fixed_final_RMS_nm(:,8), ...
     clipped_final_RMS_nm(:,8), ...
     constrained_final_RMS_nm(:,8)]);

grid on;

xlabel('Model uncertainty case');
ylabel('Final RMS OPD (nm)');

title('All Model Cases: Severe Noise and Delay');

set(gca,'XTick',1:number_of_cases, ...
    'XTickLabel',case_names);

xtickangle(30);

legend('Fixed','Clipped adaptive','Constrained adaptive', ...
    'Location','best');

save_stage814_figure(fig,figure_folder, ...
    'Stage8_14_Fig08_All_Cases_Severe_Sensor');

%% ================================================================
%  SECTION 20: FIGURE 9
%  COMBINED UNCERTAINTY FINAL OPD PROFILES
%% ================================================================

fig = figure('Name','Stage 8.14 Final OPD Profiles', ...
    'Color','w');

plot(r*1000,combined_fixed_final_profile(:,8), ...
    'LineWidth',1.4);

hold on;

plot(r*1000,combined_clipped_final_profile(:,8), ...
    'LineWidth',1.4);

plot(r*1000,combined_constrained_final_profile(:,8), ...
    'LineWidth',1.4);

grid on;

xlabel('Radial position (mm)');
ylabel('Residual OPD (nm)');

title('Combined Uncertainty: Final Residual OPD Profiles');

legend('Fixed','Clipped adaptive','Constrained adaptive', ...
    'Location','best');

save_stage814_figure(fig,figure_folder, ...
    'Stage8_14_Fig09_Final_OPD_Profiles');

%% ================================================================
%  SECTION 21: FIGURE 10
%  CONSTRAINED STROKE USAGE
%% ================================================================

fig = figure('Name','Stage 8.14 Stroke Usage', ...
    'Color','w');

bar(constrained_max_command_nm(8,:));

hold on;

yline(stroke_limit_nm,'--k','Stroke limit');

grid on;

xlabel('Sensor configuration');
ylabel('Maximum actuator displacement (nm)');

title('Combined Uncertainty: Constrained Stroke Usage');

set(gca,'XTick',1:number_of_sensor_cases, ...
    'XTickLabel',sensor_names);

xtickangle(25);

save_stage814_figure(fig,figure_folder, ...
    'Stage8_14_Fig10_Stroke_Usage');

%% ================================================================
%  SECTION 22: PASS / FAIL CHECKS
%% ================================================================

fprintf('\n');
fprintf('============================================================\n');
fprintf(' STAGE 8.14 CONSTRAINT CHECKS\n');
fprintf('============================================================\n');

stroke_pass = all(constrained_max_command_nm(:) <= ...
    stroke_limit_nm+1e-6);

slew_pass = all(constrained_max_slew_nm_s(:) <= ...
    maximum_slew_nm_s+1e-6);

optimizer_pass = all(total_optimizer_failures(:)==0);

fprintf('Stroke limit check:       %s\n', ...
    pass_fail_text(stroke_pass));

fprintf('Slew-rate limit check:    %s\n', ...
    pass_fail_text(slew_pass));

fprintf('Optimiser convergence:   %s\n', ...
    pass_fail_text(optimizer_pass));

fprintf('\n');

%% ================================================================
%  SECTION 23: SAVE RESULTS
%% ================================================================

results_file = 'photothermal_stage8_14_results.mat';

save(results_file, ...
    'time','dt','r','area','weights','F','B', ...
    'case_names','sensor_names', ...
    'sensor_noise_levels','sensor_delays','delay_samples', ...
    'absorption_scale','conductivity_scale','thermo_optic_scale', ...
    'fixed_final_RMS_nm','clipped_final_RMS_nm', ...
    'constrained_final_RMS_nm', ...
    'fixed_max_RMS_nm','clipped_max_RMS_nm', ...
    'constrained_max_RMS_nm', ...
    'fixed_correction_percent','clipped_correction_percent', ...
    'constrained_correction_percent', ...
    'clipped_max_command_nm','constrained_max_command_nm', ...
    'clipped_max_slew_nm_s','constrained_max_slew_nm_s', ...
    'clipped_slew_limited_samples', ...
    'constrained_slew_limited_samples', ...
    'constrained_mean_iterations','constrained_max_iterations', ...
    'constrained_convergence_percent', ...
    'constrained_max_KKT_residual', ...
    'sensor_measurement_error_RMS_nm', ...
    'total_optimizer_calls','total_optimizer_failures', ...
    'combined_fixed_RMS_history', ...
    'combined_clipped_RMS_history', ...
    'combined_constrained_RMS_history', ...
    'combined_clipped_commands_nm', ...
    'combined_constrained_commands_nm', ...
    'combined_sensor_error_history', ...
    'combined_fixed_final_profile', ...
    'combined_clipped_final_profile', ...
    'combined_constrained_final_profile', ...
    'improvement_over_clipped', ...
    'stroke_pass','slew_pass','optimizer_pass', ...
    '-v7.3');

fprintf('Results saved: %s\n',results_file);
fprintf('Figures saved in: %s\n',figure_folder);

fprintf('\n');
fprintf('============================================================\n');
fprintf(' STAGE 8.14 COMPLETED\n');
fprintf('============================================================\n');

%% ================================================================
%  LOCAL FUNCTION 1: RADIAL THERMAL MODEL
%% ================================================================

function dTdt = radial_rhs_stage814( ...
    t,T,r,area,interface_radius, ...
    R,L,N,dr,rho,cp,k, ...
    h_face,h_edge,Tamb, ...
    laser_intensity,absorption)

    %#ok<INUSD>

    T = T(:);

    % Thermal capacity per annular cell

    thermal_capacity = rho*cp*L*area;

    % Laser heat absorbed in each annular cell

    absorbed_power = absorption*laser_intensity.*area;

    % Face convection and radiation losses

    face_loss = 2*h_face*(T-Tamb).*area;

    % Radial conduction

    radial_conduction = zeros(N,1);

    for i = 1:N-1

        interface_area = 2*pi*interface_radius(i)*L;

        conductance = k*interface_area/dr;

        heat_flow = conductance*(T(i+1)-T(i));

        radial_conduction(i) = ...
            radial_conduction(i)+heat_flow;

        radial_conduction(i+1) = ...
            radial_conduction(i+1)-heat_flow;

    end

    % Outer cylindrical edge loss

    edge_area = 2*pi*R*L;

    edge_loss = h_edge*edge_area*(T(N)-Tamb);

    radial_conduction(N) = radial_conduction(N)-edge_loss;

    % Total energy balance

    net_power = absorbed_power-face_loss+radial_conduction;

    dTdt = net_power./thermal_capacity;

end

%% ================================================================
%  LOCAL FUNCTION 2: BOX-CONSTRAINED QUADRATIC ACTIVE-SET SOLVER
%% ================================================================

function [x,iterations,kkt_residual,converged] = ...
    bounded_quadratic_active_set( ...
    H,g,lower_bound,upper_bound,x_initial,max_iterations,tolerance)

    % Solves:
    %
    %   minimise 0.5*x'*H*x + g'*x
    %
    %   subject to lower_bound <= x <= upper_bound
    %
    % H must be symmetric positive definite.
    %
    % active(i) = -1 : lower bound active
    % active(i) =  0 : free variable
    % active(i) = +1 : upper bound active

    number_of_variables = numel(g);

    x = min(max(x_initial,lower_bound),upper_bound);

    active = zeros(number_of_variables,1);

    % Detect variables initially at a bound.

    active(abs(x-lower_bound)<=tolerance) = -1;

    active(abs(x-upper_bound)<=tolerance) = 1;

    converged = false;

    kkt_residual = inf;

    for iterations = 1:max_iterations

        free_indices = find(active==0);
        active_indices = find(active~=0);

        %% Solve free-variable subsystem

        if ~isempty(free_indices)

            if isempty(active_indices)

                reduced_rhs = -g(free_indices);

            else

                reduced_rhs = -g(free_indices)- ...
                    H(free_indices,active_indices)* ...
                    x(active_indices);

            end

            reduced_H = H(free_indices,free_indices);

            x_free = reduced_H\reduced_rhs;

            x(free_indices) = x_free;

        end

        %% Check bound violations among free variables

        lower_violation = lower_bound-x;
        upper_violation = x-upper_bound;

        lower_violation(active~=0) = -inf;
        upper_violation(active~=0) = -inf;

        [maximum_lower,index_lower] = max(lower_violation);
        [maximum_upper,index_upper] = max(upper_violation);

        if max(maximum_lower,maximum_upper)>tolerance

            if maximum_lower>=maximum_upper

                active(index_lower) = -1;
                x(index_lower) = lower_bound;

            else

                active(index_upper) = 1;
                x(index_upper) = upper_bound;

            end

            continue;

        end

        %% Calculate gradient and KKT conditions

        gradient = H*x+g;

        lower_KKT_violation = zeros(number_of_variables,1);
        upper_KKT_violation = zeros(number_of_variables,1);

        lower_indices = find(active==-1);
        upper_indices = find(active==1);

        free_indices = find(active==0);

        % At lower bound, gradient must be non-negative.

        lower_KKT_violation(lower_indices) = ...
            max(0,-gradient(lower_indices));

        % At upper bound, gradient must be non-positive.

        upper_KKT_violation(upper_indices) = ...
            max(0,gradient(upper_indices));

        % Free-variable gradients must be zero.

        free_KKT_violation = zeros(number_of_variables,1);

        free_KKT_violation(free_indices) = ...
            abs(gradient(free_indices));

        all_violations = [ ...
            lower_KKT_violation; ...
            upper_KKT_violation; ...
            free_KKT_violation];

        kkt_residual = max(all_violations);

        %% Release the most strongly violating active bound

        [worst_lower,index_lower] = max(lower_KKT_violation);

        [worst_upper,index_upper] = max(upper_KKT_violation);

        worst_violation = max(worst_lower,worst_upper);

        if worst_violation>tolerance

            if worst_lower>=worst_upper

                active(index_lower) = 0;

            else

                active(index_upper) = 0;

            end

            continue;

        end

        %% Check feasibility and convergence

        feasible = all(x>=lower_bound-tolerance) && ...
                   all(x<=upper_bound+tolerance);

        if feasible && kkt_residual<=tolerance

            converged = true;
            break;

        end

    end

    % Remove very small numerical excursions.

    x = min(max(x,lower_bound),upper_bound);

    % Recalculate final KKT residual.

    gradient = H*x+g;

    lower_active = abs(x-lower_bound)<=10*tolerance;
    upper_active = abs(x-upper_bound)<=10*tolerance;

    free_active = ~(lower_active|upper_active);

    violations = [];

    if any(lower_active)
        violations = [violations; ...
            max(0,-gradient(lower_active))];
    end

    if any(upper_active)
        violations = [violations; ...
            max(0,gradient(upper_active))];
    end

    if any(free_active)
        violations = [violations; ...
            abs(gradient(free_active))];
    end

    if isempty(violations)
        kkt_residual = 0;
    else
        kkt_residual = max(violations);
    end

    converged = converged && ...
        all(x>=lower_bound-10*tolerance) && ...
        all(x<=upper_bound+10*tolerance);

end

%% ================================================================
%  LOCAL FUNCTION 3: SAVE FIGURE AS FIG AND HIGH-RESOLUTION PNG
%% ================================================================

function save_stage814_figure(fig,folder,filename)

    fig_file = fullfile(folder,[filename,'.fig']);

    png_file = fullfile(folder,[filename,'.png']);

    savefig(fig,fig_file);

    exportgraphics(fig,png_file,'Resolution',300);

    fprintf('Figure saved: %s\n',filename);

end

%% ================================================================
%  LOCAL FUNCTION 4: PASS / FAIL TEXT
%% ================================================================

function output = pass_fail_text(condition)

    if condition
        output = 'PASS';
    else
        output = 'FAIL';
    end

end
