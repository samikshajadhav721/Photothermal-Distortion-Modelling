
%% ================================================================
% STAGE 8.15: SENSOR FILTERING AND ROBUSTNESS OPTIMISATION
%
% Project:
% Photothermal Distortion Modelling and Adaptive Compensation
% in Precision Optical Components
%
% OBJECTIVES:
% 1. Investigate sensor noise reduction using causal digital filters.
% 2. Compare moving-average and first-order low-pass filters.
% 3. Quantify the trade-off between noise suppression and filter lag.
% 4. Evaluate clipped and constrained adaptive controllers.
% 5. Examine actuator stroke and slew-rate requirements.
%
% TEST CASE:
% Combined model uncertainty:
%   Absorption       +20%
%   Conductivity     -20%
%   Thermo-optic     +20%
%
% SENSOR CONDITIONS:
%   A. Moderate noise: 0.5 nm, zero delay
%   B. Noise + delay:  0.5 nm, 0.10 s delay
%   C. Severe:         1.0 nm, 0.25 s delay
%
% FILTERS:
%   1. No filtering
%   2. Moving average, 5 samples
%   3. Moving average, 10 samples
%   4. Moving average, 20 samples
%   5. Low-pass, tau = 0.05 s
%   6. Low-pass, tau = 0.10 s
%   7. Low-pass, tau = 0.25 s
%
% INPUT:
%   photothermal_stage8_8_results.mat
%
% OUTPUT:
%   photothermal_stage8_15_results.mat
%   Stage8_15_Figures/*.fig
%   Stage8_15_Figures/*.png
%
% All figures are saved as editable FIG and 300-dpi PNG.
%
% MODELLING QUALIFICATION:
% The sensor measures an idealised thermal-disturbance OPD estimate.
% Perfect actuator telemetry is assumed. This is not a physical
% wavefront-sensor detector or reconstruction simulation.
%% ================================================================

clc;
clear;
close all;

rng(42,'twister');

fprintf('\n');
fprintf('============================================================\n');
fprintf(' STAGE 8.15: SENSOR FILTERING AND ROBUSTNESS OPTIMISATION\n');
fprintf('============================================================\n\n');

%% ================================================================
% SECTION 1: LOAD STAGE 8.8 ACTUATOR DATA
%% ================================================================

input_file = 'photothermal_stage8_8_results.mat';

if ~isfile(input_file)
    error('Required file not found: %s',input_file);
end

data = load(input_file);

required_variables = {'F','actual_commands_nm','time'};

for q = 1:numel(required_variables)
    if ~isfield(data,required_variables{q})
        error('Required variable missing: %s',required_variables{q});
    end
end

F = data.F;
actual_commands_nm = data.actual_commands_nm;
time = data.time(:)';

clear data;

[N,number_of_actuators] = size(F);

number_of_samples = numel(time);

dt = mean(diff(time));

selected_history = 4;  % 5 nm/s history

if ndims(actual_commands_nm)<3 || ...
        size(actual_commands_nm,3)<selected_history
    error('The selected Stage 8.8 actuator history is unavailable.');
end

fixed_commands_nm = actual_commands_nm(:,:,selected_history);

if size(fixed_commands_nm,2)~=number_of_samples
    error('Actuator history and time vector dimensions do not match.');
end

clear actual_commands_nm;

fprintf('Stage 8.8 actuator data loaded.\n\n');

fprintf('Radial cells       = %d\n',N);
fprintf('Actuators          = %d\n',number_of_actuators);
fprintf('Time samples       = %d\n',number_of_samples);
fprintf('Time step          = %.4f s\n',dt);
fprintf('Simulation time    = %.2f s\n\n',time(end));

%% ================================================================
% SECTION 2: PHYSICAL PARAMETERS
%% ================================================================

% Geometry

R = 0.025;
L = 0.005;

% Fused silica

rho = 2200;
cp = 703;

k_nominal = 1.38;

alpha = 0.55e-6;
dn_dT_nominal = 1.0e-5;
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
beam_radius = 0.005;

% Nominal absorption schedule

absorption_schedule = [0.001,0.005,0.010];

schedule_edges = [0,500,1000,1500];

% Combined uncertainty

absorption_actual = 1.20*absorption_schedule;
k_actual = 0.80*k_nominal;
dn_dT_actual = 1.20*dn_dT_nominal;

% Deformable mirror

stroke_limit_nm = 75;
actuator_tau = 1.0;
maximum_slew_nm_s = 5.0;

% Optimisation

maximum_optimizer_iterations = 100;
optimizer_tolerance = 1e-7;

fprintf('========== COMBINED UNCERTAINTY ==========\n');
fprintf('Absorption scale       = +20%%\n');
fprintf('Actual conductivity   = %.5f W/m/K\n',k_actual);
fprintf('Actual dn/dT          = %.6e 1/K\n',dn_dT_actual);
fprintf('Actuator stroke limit = +/- %.1f nm\n',stroke_limit_nm);
fprintf('Actuator time constant= %.2f s\n',actuator_tau);
fprintf('Maximum slew rate     = %.2f nm/s\n\n',maximum_slew_nm_s);

%% ================================================================
% SECTION 3: RADIAL FINITE-VOLUME GRID
%% ================================================================

radial_edges = linspace(0,R,N+1);

r = 0.5*(radial_edges(1:end-1)+radial_edges(2:end));
r = r(:);

area = pi*(radial_edges(2:end).^2-radial_edges(1:end-1).^2);
area = area(:);

weights = area/sum(area);

dr = R/N;

interface_radius = radial_edges(2:end-1);

% Gaussian beam intensity

I0 = 2*Pin/(pi*beam_radius^2);

laser_intensity = I0*exp(-2*r.^2/beam_radius^2);

fprintf('Radial grid prepared.\n');
fprintf('Radial cells = %d\n',N);
fprintf('Peak intensity = %.4f W/m^2\n\n',I0);

%% ================================================================
% SECTION 4: DEFORMABLE MIRROR CONTROL MATRIX
%% ================================================================

B = 2*F;

H = B'*(weights.*B);

H = 0.5*(H+H');

H = H+1e-12*eye(number_of_actuators);

fprintf('Control matrix condition number = %.6f\n\n',cond(H));

%% ================================================================
% SECTION 5: SENSOR CONDITIONS
%% ================================================================

sensor_names = {
    'Moderate noise'
    'Noise plus delay'
    'Severe noise plus delay'
    };

sensor_noise_levels = [
    0.5
    0.5
    1.0
    ];

sensor_delays = [
    0.00
    0.10
    0.25
    ];

number_of_sensor_cases = numel(sensor_names);

delay_samples = round(sensor_delays/dt);

if any(abs(delay_samples*dt-sensor_delays)>1e-10)
    error('Sensor delay is not an integer multiple of dt.');
end

fprintf('========== SENSOR CONDITIONS ==========\n');

for s = 1:number_of_sensor_cases

    fprintf('%d. %s: noise %.2f nm, delay %.2f s, %d samples\n', ...
        s,sensor_names{s},sensor_noise_levels(s), ...
        sensor_delays(s),delay_samples(s));

end

fprintf('\n');

%% ================================================================
% SECTION 6: FILTER CONFIGURATIONS
%% ================================================================

filter_names = {
    'No filtering'
    'Moving average 5'
    'Moving average 10'
    'Moving average 20'
    'Low-pass 0.05 s'
    'Low-pass 0.10 s'
    'Low-pass 0.25 s'
    };

filter_type = {
    'none'
    'moving'
    'moving'
    'moving'
    'lowpass'
    'lowpass'
    'lowpass'
    };

moving_average_samples = [
    1
    5
    10
    20
    1
    1
    1
    ];

lowpass_tau = [
    0
    0
    0
    0
    0.05
    0.10
    0.25
    ];

number_of_filters = numel(filter_names);

fprintf('========== FILTER CONFIGURATIONS ==========\n');

for f = 1:number_of_filters

    fprintf('%d. %s\n',f,filter_names{f});

end

fprintf('\n');

%% ================================================================
% SECTION 7: CALCULATE COMBINED-UNCERTAINTY THERMAL HISTORY
%% ================================================================

fprintf('Calculating combined-uncertainty thermal history...\n');

T_history = zeros(N,number_of_samples);

T_initial = Tamb*ones(N,1);

for segment = 1:3

    segment_start = schedule_edges(segment);
    segment_end = schedule_edges(segment+1);

    segment_indices = find( ...
        time>=segment_start-1e-10 & ...
        time<=segment_end+1e-10);

    if numel(segment_indices)<2
        error('Insufficient samples in thermal segment %d.',segment);
    end

    segment_time = time(segment_indices);

    thermal_options = odeset( ...
        'RelTol',1e-7, ...
        'AbsTol',1e-9);

    [~,T_segment] = ode15s( ...
        @(t_local,T_local) radial_rhs_stage815( ...
            t_local,T_local, ...
            r,area,interface_radius, ...
            R,L,N,dr, ...
            rho,cp,k_actual, ...
            h_face,h_edge,Tamb, ...
            laser_intensity, ...
            absorption_actual(segment)), ...
        segment_time,T_initial,thermal_options);

    if segment==1

        T_history(:,segment_indices)=T_segment';

    else

        T_history(:,segment_indices(2:end))= ...
            T_segment(2:end,:)';

    end

    T_initial=T_segment(end,:)';

    fprintf('  Thermal segment %d completed.\n',segment);

end

%% ================================================================
% SECTION 8: CALCULATE ACTUAL THERMAL OPD
%% ================================================================

optical_coefficient = L*(dn_dT_actual+n0*alpha);

raw_OPD_history = optical_coefficient*(T_history-Tamb);

thermal_piston = weights'*raw_OPD_history;

OPD_history = raw_OPD_history-ones(N,1)*thermal_piston;

OPD_history = OPD_history*1e9;

clear T_history raw_OPD_history thermal_piston;

actual_disturbance_RMS = sqrt(sum(weights.*OPD_history.^2,1));

reference_RMS_nm = actual_disturbance_RMS(end);

fprintf('\n========== THERMAL OPD ==========\n');
fprintf('Final uncorrected RMS OPD = %.6f nm\n',reference_RMS_nm);
fprintf('Maximum uncorrected RMS OPD = %.6f nm\n\n', ...
    max(actual_disturbance_RMS));

%% ================================================================
% SECTION 9: PREALLOCATE RESULT ARRAYS
%% ================================================================

fixed_final_RMS_nm = zeros(number_of_sensor_cases,number_of_filters);

clipped_final_RMS_nm = zeros(number_of_sensor_cases,number_of_filters);

constrained_final_RMS_nm = zeros(number_of_sensor_cases,number_of_filters);

fixed_max_RMS_nm = zeros(number_of_sensor_cases,number_of_filters);

clipped_max_RMS_nm = zeros(number_of_sensor_cases,number_of_filters);

constrained_max_RMS_nm = zeros(number_of_sensor_cases,number_of_filters);

clipped_correction_percent = zeros(number_of_sensor_cases,number_of_filters);

constrained_correction_percent = zeros(number_of_sensor_cases,number_of_filters);

measurement_error_RMS_nm = zeros(number_of_sensor_cases,number_of_filters);

clipped_max_command_nm = zeros(number_of_sensor_cases,number_of_filters);

constrained_max_command_nm = zeros(number_of_sensor_cases,number_of_filters);

clipped_max_slew_nm_s = zeros(number_of_sensor_cases,number_of_filters);

constrained_max_slew_nm_s = zeros(number_of_sensor_cases,number_of_filters);

clipped_slew_limited_samples = zeros(number_of_sensor_cases,number_of_filters);

constrained_slew_limited_samples = zeros(number_of_sensor_cases,number_of_filters);

optimizer_convergence_percent = zeros(number_of_sensor_cases,number_of_filters);

optimizer_max_KKT = zeros(number_of_sensor_cases,number_of_filters);

optimizer_failures = zeros(number_of_sensor_cases,number_of_filters);

% Store time histories for severe sensor condition.

severe_sensor_index = 3;

severe_clipped_RMS_history = zeros(number_of_filters,number_of_samples);

severe_constrained_RMS_history = zeros(number_of_filters,number_of_samples);

severe_measurement_error_history = zeros(number_of_filters,number_of_samples);

severe_constrained_commands_nm = zeros( ...
    number_of_actuators,number_of_samples,number_of_filters);

% Store filtered sensor profiles for final sample.

severe_filtered_final_OPD = zeros(N,number_of_filters);

%% ================================================================
% SECTION 10: FIGURE OUTPUT FOLDER
%% ================================================================

figure_folder = 'Stage8_15_Figures';

if ~exist(figure_folder,'dir')
    mkdir(figure_folder);
end

%% ================================================================
% SECTION 11: MAIN SENSOR AND FILTER LOOPS
%% ================================================================

for s = 1:number_of_sensor_cases

    fprintf('\n');
    fprintf('============================================================\n');
    fprintf(' SENSOR CONDITION %d/%d: %s\n', ...
        s,number_of_sensor_cases,sensor_names{s});
    fprintf('============================================================\n');

    noise_level = sensor_noise_levels(s);
    number_of_delay_samples = delay_samples(s);

    %% ------------------------------------------------------------
    % Create delayed thermal disturbance
    %% ------------------------------------------------------------

    delayed_OPD = zeros(N,number_of_samples);

    if number_of_delay_samples==0

        delayed_OPD=OPD_history;

    else

        delayed_OPD(:,number_of_delay_samples+1:end)= ...
            OPD_history(:,1:end-number_of_delay_samples);

    end

    %% ------------------------------------------------------------
    % Generate one noise realisation for this sensor condition.
    % The same noise sequence is reused for every filter.
    %% ------------------------------------------------------------

    sensor_noise = noise_level*randn(N,number_of_samples);

    raw_sensor_measurement = delayed_OPD+sensor_noise;

    clear sensor_noise delayed_OPD;

    %% ------------------------------------------------------------
    % Remove piston from raw sensor measurement
    %% ------------------------------------------------------------

    raw_sensor_piston = weights'*raw_sensor_measurement;

    raw_sensor_measurement = raw_sensor_measurement- ...
        ones(N,1)*raw_sensor_piston;

    clear raw_sensor_piston;

    %% ------------------------------------------------------------
    % Loop through filters
    %% ------------------------------------------------------------

    for f = 1:number_of_filters

        fprintf('\nFilter %d/%d: %s\n', ...
            f,number_of_filters,filter_names{f});

        %% ========================================================
        % FILTER THE SENSOR MEASUREMENT
        %% ========================================================

        if strcmp(filter_type{f},'none')

            filtered_sensor = raw_sensor_measurement;

        elseif strcmp(filter_type{f},'moving')

            M = moving_average_samples(f);

            filter_coefficients = ones(1,M)/M;

            filtered_sensor = filter( ...
                filter_coefficients,1, ...
                raw_sensor_measurement,[],2);

        elseif strcmp(filter_type{f},'lowpass')

            tau_filter = lowpass_tau(f);

            filter_alpha = dt/(tau_filter+dt);

            % Discrete first-order causal low-pass:
            %
            % y(k) = alpha*x(k) + (1-alpha)*y(k-1)

            numerator = filter_alpha;

            denominator = [1,-(1-filter_alpha)];

            filtered_sensor = filter( ...
                numerator,denominator, ...
                raw_sensor_measurement,[],2);

        else

            error('Unknown filter type.');

        end

        %% --------------------------------------------------------
        % Remove piston after filtering
        %% --------------------------------------------------------

        filtered_piston = weights'*filtered_sensor;

        filtered_sensor = filtered_sensor- ...
            ones(N,1)*filtered_piston;

        clear filtered_piston;

        %% --------------------------------------------------------
        % Measurement error relative to actual current OPD
        %% --------------------------------------------------------

        measurement_error = filtered_sensor-OPD_history;

        measurement_error_each_sample = sqrt( ...
            sum(weights.*measurement_error.^2,1));

        measurement_error_RMS_nm(s,f) = sqrt( ...
            mean(measurement_error_each_sample.^2));

        %% ========================================================
        % INITIALISE CONTROLLERS
        %% ========================================================

        clipped_state = zeros(number_of_actuators,1);

        constrained_state = zeros(number_of_actuators,1);

        constrained_previous_target = zeros(number_of_actuators,1);

        clipped_RMS_history = zeros(1,number_of_samples);

        constrained_RMS_history = zeros(1,number_of_samples);
        constrained_command_history = zeros( ...
            number_of_actuators,number_of_samples);

        fixed_RMS_history = zeros(1,number_of_samples);

        clipped_max_command = 0;
        constrained_max_command = 0;

        clipped_max_slew = 0;
        constrained_max_slew = 0;

        clipped_slew_count = 0;
        constrained_slew_count = 0;

        iteration_history = zeros(1,number_of_samples);

        KKT_history = zeros(1,number_of_samples);

        converged_history = false(1,number_of_samples);

        failures = 0;

        %% ========================================================
        % TIME-DEPENDENT CONTROL LOOP
        %% ========================================================

        for j = 1:number_of_samples

            OPD_actual = OPD_history(:,j);

            OPD_measured = filtered_sensor(:,j);

            %% ----------------------------------------------------
            % FIXED NOMINAL COMPENSATION
            %% ----------------------------------------------------

            fixed_mirror_OPD = B*fixed_commands_nm(:,j);

            fixed_residual = OPD_actual+fixed_mirror_OPD;

            fixed_residual = fixed_residual- ...
                sum(weights.*fixed_residual);

            fixed_RMS_history(j) = sqrt( ...
                sum(weights.*fixed_residual.^2));

            %% ----------------------------------------------------
            % SENSOR-BASED CONTROL GRADIENT
            %% ----------------------------------------------------

            gradient_linear = B'*(weights.*OPD_measured);

            %% ====================================================
            % CLIPPED ADAPTIVE CONTROL
            %% ====================================================

            clipped_target = -(H\gradient_linear);

            clipped_target = min(max(clipped_target, ...
                -stroke_limit_nm),stroke_limit_nm);

            clipped_delta_unlimited = (dt/actuator_tau)* ...
                (clipped_target-clipped_state);

            maximum_delta = maximum_slew_nm_s*dt;

            clipped_delta = min(max(clipped_delta_unlimited, ...
                -maximum_delta),maximum_delta);

            if any(abs(clipped_delta-clipped_delta_unlimited)>1e-12)
                clipped_slew_count=clipped_slew_count+1;
            end

            clipped_state=clipped_state+clipped_delta;

            clipped_max_slew=max(clipped_max_slew, ...
                max(abs(clipped_delta))/dt);

            clipped_max_command=max(clipped_max_command, ...
                max(abs(clipped_state)));

            clipped_mirror_OPD=B*clipped_state;

            clipped_residual=OPD_actual+clipped_mirror_OPD;

            clipped_residual=clipped_residual- ...
                sum(weights.*clipped_residual);

            clipped_RMS_history(j)=sqrt( ...
                sum(weights.*clipped_residual.^2));

            %% ====================================================
            % CONSTRAINED ADAPTIVE CONTROL
            %% ====================================================

            [constrained_target,iterations_now,kkt_now, ...
                converged_now]=bounded_quadratic_active_set815( ...
                H,gradient_linear, ...
                -stroke_limit_nm,stroke_limit_nm, ...
                constrained_previous_target, ...
                maximum_optimizer_iterations, ...
                optimizer_tolerance);

            iteration_history(j)=iterations_now;
            KKT_history(j)=kkt_now;
            converged_history(j)=converged_now;

            if ~converged_now
                failures=failures+1;
            end

            constrained_delta_unlimited=(dt/actuator_tau)* ...
                (constrained_target-constrained_state);

            constrained_delta=min(max(constrained_delta_unlimited, ...
                -maximum_delta),maximum_delta);

            if any(abs(constrained_delta- ...
                    constrained_delta_unlimited)>1e-12)
                constrained_slew_count= ...
                    constrained_slew_count+1;
            end

            constrained_state=constrained_state+constrained_delta;
            constrained_command_history(:,j)=constrained_state;

            constrained_max_slew=max(constrained_max_slew, ...
                max(abs(constrained_delta))/dt);

            constrained_max_command=max( ...
                constrained_max_command, ...
                max(abs(constrained_state)));

            constrained_previous_target=constrained_target;

            constrained_mirror_OPD=B*constrained_state;

            constrained_residual=OPD_actual+constrained_mirror_OPD;

            constrained_residual=constrained_residual- ...
                sum(weights.*constrained_residual);

            constrained_RMS_history(j)=sqrt( ...
                sum(weights.*constrained_residual.^2));

        end

        %% ========================================================
        % CALCULATE SUMMARY METRICS
        %% ========================================================

        fixed_final_RMS_nm(s,f)=fixed_RMS_history(end);

        clipped_final_RMS_nm(s,f)=clipped_RMS_history(end);

        constrained_final_RMS_nm(s,f)= ...
            constrained_RMS_history(end);

        fixed_max_RMS_nm(s,f)=max(fixed_RMS_history);

        clipped_max_RMS_nm(s,f)=max(clipped_RMS_history);

        constrained_max_RMS_nm(s,f)=max(constrained_RMS_history);

        clipped_correction_percent(s,f)=100*( ...
            1-clipped_final_RMS_nm(s,f)/reference_RMS_nm);

        constrained_correction_percent(s,f)=100*( ...
            1-constrained_final_RMS_nm(s,f)/reference_RMS_nm);

        clipped_max_command_nm(s,f)=clipped_max_command;

        constrained_max_command_nm(s,f)=constrained_max_command;

        clipped_max_slew_nm_s(s,f)=clipped_max_slew;

        constrained_max_slew_nm_s(s,f)=constrained_max_slew;

        clipped_slew_limited_samples(s,f)=clipped_slew_count;

        constrained_slew_limited_samples(s,f)= ...
            constrained_slew_count;

        optimizer_convergence_percent(s,f)= ...
            100*mean(converged_history);

        optimizer_max_KKT(s,f)=max(KKT_history);

        optimizer_failures(s,f)=failures;

        %% --------------------------------------------------------
        % Save severe sensor histories for plotting
        %% --------------------------------------------------------

        if s==severe_sensor_index

            severe_clipped_RMS_history(f,:)=clipped_RMS_history;

            severe_constrained_RMS_history(f,:)= ...
                constrained_RMS_history;

            severe_measurement_error_history(f,:)= ...
                measurement_error_each_sample;

            severe_constrained_commands_nm(:,:,f)= ...
                constrained_command_history;

            severe_filtered_final_OPD(:,f)=filtered_sensor(:,end);

        end

        fprintf('  Measurement error RMS = %.6f nm\n', ...
            measurement_error_RMS_nm(s,f));

        fprintf('  Fixed final RMS       = %.6f nm\n', ...
            fixed_final_RMS_nm(s,f));

        fprintf('  Clipped final RMS     = %.6f nm\n', ...
            clipped_final_RMS_nm(s,f));

        fprintf('  Constrained final RMS = %.6f nm\n', ...
            constrained_final_RMS_nm(s,f));

        fprintf('  Constrained max stroke= %.6f nm\n', ...
            constrained_max_command_nm(s,f));

        fprintf('  Constrained max slew  = %.6f nm/s\n', ...
            constrained_max_slew_nm_s(s,f));

        fprintf('  Optimiser convergence= %.2f %%\n', ...
            optimizer_convergence_percent(s,f));

        fprintf('  Optimiser failures   = %d\n',failures);

        clear filtered_sensor measurement_error ...
            measurement_error_each_sample;

    end

    clear raw_sensor_measurement;

end

%% ================================================================
% SECTION 13: FILTER PERFORMANCE TABLE
%% ================================================================

fprintf('\n');
fprintf('============================================================\n');
fprintf(' STAGE 8.15 FILTER PERFORMANCE SUMMARY\n');
fprintf('============================================================\n');

for s=1:number_of_sensor_cases

    fprintf('\n%s\n',sensor_names{s});

    fprintf('%-22s %12s %12s %12s %12s\n', ...
        'Filter','Error RMS','Final RMS','Max RMS','Max slew');

    for f=1:number_of_filters

        fprintf('%-22s %12.5f %12.5f %12.5f %12.5f\n', ...
            filter_names{f}, ...
            measurement_error_RMS_nm(s,f), ...
            constrained_final_RMS_nm(s,f), ...
            constrained_max_RMS_nm(s,f), ...
            constrained_max_slew_nm_s(s,f));

    end

end

%% ================================================================
% SECTION 14: FIGURE 1 - SENSOR ERROR
%% ================================================================

fig=figure('Name','Stage 8.15 Sensor Error','Color','w');

bar(measurement_error_RMS_nm');

grid on;

xlabel('Filter configuration');
ylabel('Measurement error RMS (nm)');

title('Sensor Measurement Error for Different Filters');

set(gca,'XTick',1:number_of_filters, ...
    'XTickLabel',filter_names);

xtickangle(25);

legend(sensor_names,'Location','best');

save_stage815_figure(fig,figure_folder, ...
    'Stage8_15_Fig01_Sensor_Error');

%% ================================================================
% SECTION 15: FIGURE 2 - FINAL RESIDUAL RMS
%% ================================================================

fig=figure('Name','Stage 8.15 Final Residual','Color','w');

bar(constrained_final_RMS_nm');

grid on;

xlabel('Filter configuration');
ylabel('Final residual RMS OPD (nm)');

title('Constrained Adaptive Controller: Final Residual');

set(gca,'XTick',1:number_of_filters, ...
    'XTickLabel',filter_names);

xtickangle(25);

legend(sensor_names,'Location','best');

save_stage815_figure(fig,figure_folder, ...
    'Stage8_15_Fig02_Final_Residual_RMS');

%% ================================================================
% SECTION 16: FIGURE 3 - MAXIMUM TRANSIENT RMS
%% ================================================================

fig=figure('Name','Stage 8.15 Maximum Transient RMS','Color','w');

bar(constrained_max_RMS_nm');

grid on;

xlabel('Filter configuration');
ylabel('Maximum transient RMS OPD (nm)');

title('Maximum Transient Residual under Sensor Filtering');

set(gca,'XTick',1:number_of_filters, ...
    'XTickLabel',filter_names);

xtickangle(25);

legend(sensor_names,'Location','best');

save_stage815_figure(fig,figure_folder, ...
    'Stage8_15_Fig03_Maximum_Transient_RMS');

%% ================================================================
% SECTION 17: FIGURE 4 - SEVERE SENSOR RMS HISTORIES
%% ================================================================

fig=figure('Name','Stage 8.15 Severe Sensor RMS Histories', ...
    'Color','w');

plot(time,severe_constrained_RMS_history', ...
    'LineWidth',1.1);

grid on;

xlabel('Time (s)');
ylabel('Residual RMS OPD (nm)');

title('Severe Sensor Condition: Filtered Controller Response');

legend(filter_names,'Location','best');

save_stage815_figure(fig,figure_folder, ...
    'Stage8_15_Fig04_Severe_RMS_Histories');

%% ================================================================
% SECTION 18: FIGURE 5 - SEVERE SENSOR MEASUREMENT ERROR
%% ================================================================

fig=figure('Name','Stage 8.15 Severe Measurement Error', ...
    'Color','w');

plot(time,severe_measurement_error_history', ...
    'LineWidth',1.1);

grid on;

xlabel('Time (s)');
ylabel('Measurement error RMS (nm)');

title('Severe Sensor Condition: Filtered Measurement Error');

legend(filter_names,'Location','best');

save_stage815_figure(fig,figure_folder, ...
    'Stage8_15_Fig05_Severe_Measurement_Error');

%% ================================================================
% SECTION 19: FIGURE 6 - SEVERE SENSOR ACTUATOR COMMANDS
%% ================================================================

fig=figure('Name','Stage 8.15 Severe Actuator Commands', ...
    'Color','w');

for actuator=1:number_of_actuators

    subplot(3,3,actuator);

    plot(time,squeeze(severe_constrained_commands_nm(actuator,:,:)), ...
        'LineWidth',0.9);

    grid on;

    xlabel('Time (s)');
    ylabel('Command (nm)');

    title(sprintf('Actuator %d',actuator));

end

sgtitle('Severe Sensor Condition: Constrained Actuator Commands');

save_stage815_figure(fig,figure_folder, ...
    'Stage8_15_Fig06_Severe_Actuator_Commands');

%% ================================================================
% SECTION 20: FIGURE 7 - MAXIMUM SLEW RATE
%% ================================================================

fig=figure('Name','Stage 8.15 Maximum Slew Rate','Color','w');

bar(constrained_max_slew_nm_s');

hold on;

yline(maximum_slew_nm_s,'--k','Slew limit');

grid on;

xlabel('Filter configuration');
ylabel('Maximum actuator slew rate (nm/s)');

title('Effect of Filtering on Actuator Slew Rate');

set(gca,'XTick',1:number_of_filters, ...
    'XTickLabel',filter_names);

xtickangle(25);

legend(sensor_names,'Location','best');

save_stage815_figure(fig,figure_folder, ...
    'Stage8_15_Fig07_Maximum_Slew_Rate');

%% ================================================================
% SECTION 21: FIGURE 8 - STROKE USAGE
%% ================================================================

fig=figure('Name','Stage 8.15 Stroke Usage','Color','w');

bar(constrained_max_command_nm');

hold on;

yline(stroke_limit_nm,'--k','Stroke limit');

grid on;

xlabel('Filter configuration');
ylabel('Maximum actuator displacement (nm)');

title('Effect of Filtering on Actuator Stroke');

set(gca,'XTick',1:number_of_filters, ...
    'XTickLabel',filter_names);

xtickangle(25);

legend(sensor_names,'Location','best');

save_stage815_figure(fig,figure_folder, ...
    'Stage8_15_Fig08_Stroke_Usage');

%% ================================================================
% SECTION 22: FIGURE 9 - CLIPPED VERSUS CONSTRAINED
%% ================================================================

fig=figure('Name','Stage 8.15 Controller Comparison','Color','w');

plot_values=[ ...
    constrained_final_RMS_nm(severe_sensor_index,:)', ...
    clipped_final_RMS_nm(severe_sensor_index,:)'];

bar(plot_values);

grid on;

xlabel('Filter configuration');
ylabel('Final residual RMS OPD (nm)');

title('Severe Sensor Condition: Controller Comparison');

set(gca,'XTick',1:number_of_filters, ...
    'XTickLabel',filter_names);

xtickangle(25);

legend('Constrained adaptive','Clipped adaptive', ...
    'Location','best');

save_stage815_figure(fig,figure_folder, ...
    'Stage8_15_Fig09_Controller_Comparison');

%% ================================================================
% SECTION 23: FIGURE 10 - FINAL FILTERED SENSOR PROFILES
%% ================================================================

fig=figure('Name','Stage 8.15 Filtered Sensor Profiles','Color','w');

plot(r*1000,severe_filtered_final_OPD,'LineWidth',1.1);

grid on;

xlabel('Radial position (mm)');
ylabel('Measured OPD (nm)');

title('Severe Sensor Condition: Final Filtered OPD');

legend(filter_names,'Location','best');

save_stage815_figure(fig,figure_folder, ...
    'Stage8_15_Fig10_Filtered_OPD_Profiles');

%% ================================================================
% SECTION 24: CONSTRAINT AND OPTIMISER CHECKS
%% ================================================================

fprintf('\n');
fprintf('============================================================\n');
fprintf(' STAGE 8.15 CONSTRAINT CHECKS\n');
fprintf('============================================================\n');

stroke_pass=all(constrained_max_command_nm(:)<= ...
    stroke_limit_nm+1e-6);

slew_pass=all(constrained_max_slew_nm_s(:)<= ...
    maximum_slew_nm_s+1e-6);

optimizer_pass=all(optimizer_failures(:)==0);

fprintf('Stroke limit check:     %s\n', ...
    pass_fail_text815(stroke_pass));

fprintf('Slew-rate limit check:  %s\n', ...
    pass_fail_text815(slew_pass));

fprintf('Optimiser convergence:  %s\n', ...
    pass_fail_text815(optimizer_pass));

%% ================================================================
% SECTION 25: SELECT BEST FILTER
%
% The best filter is selected by minimum final constrained RMS
% for the severe sensor condition.
%
% Also report its measurement error and maximum transient RMS.
%% ================================================================

[best_final_RMS,best_filter_index]= ...
    min(constrained_final_RMS_nm(severe_sensor_index,:));

fprintf('\n');
fprintf('============================================================\n');
fprintf(' SEVERE SENSOR FILTER SELECTION\n');
fprintf('============================================================\n');

fprintf('Best filter by final residual = %s\n', ...
    filter_names{best_filter_index});

fprintf('Final residual RMS            = %.6f nm\n',best_final_RMS);

fprintf('Measurement error RMS         = %.6f nm\n', ...
    measurement_error_RMS_nm(severe_sensor_index,best_filter_index));

fprintf('Maximum transient RMS         = %.6f nm\n', ...
    constrained_max_RMS_nm(severe_sensor_index,best_filter_index));

fprintf('Maximum slew rate             = %.6f nm/s\n', ...
    constrained_max_slew_nm_s(severe_sensor_index,best_filter_index));

%% ================================================================
% SECTION 26: SAVE RESULTS
%% ================================================================

results_file='photothermal_stage8_15_results.mat';

save(results_file, ...
    'time','dt','r','area','weights','F','B', ...
    'sensor_names','sensor_noise_levels','sensor_delays', ...
    'delay_samples','filter_names','filter_type', ...
    'moving_average_samples','lowpass_tau', ...
    'fixed_final_RMS_nm','clipped_final_RMS_nm', ...
    'constrained_final_RMS_nm', ...
    'fixed_max_RMS_nm','clipped_max_RMS_nm', ...
    'constrained_max_RMS_nm', ...
    'clipped_correction_percent','constrained_correction_percent', ...
    'measurement_error_RMS_nm', ...
    'clipped_max_command_nm','constrained_max_command_nm', ...
    'clipped_max_slew_nm_s','constrained_max_slew_nm_s', ...
    'clipped_slew_limited_samples', ...
    'constrained_slew_limited_samples', ...
    'optimizer_convergence_percent','optimizer_max_KKT', ...
    'optimizer_failures', ...
    'severe_clipped_RMS_history', ...
    'severe_constrained_RMS_history', ...
    'severe_measurement_error_history', ...
    'severe_constrained_commands_nm', ...
    'severe_filtered_final_OPD', ...
    'reference_RMS_nm','best_filter_index','best_final_RMS', ...
    'stroke_pass','slew_pass','optimizer_pass', ...
    '-v7.3');

fprintf('\nResults saved: %s\n',results_file);
fprintf('Figures saved in: %s\n',figure_folder);

fprintf('\n');
fprintf('============================================================\n');
fprintf(' STAGE 8.15 COMPLETED\n');
fprintf('============================================================\n');

%% ================================================================
% LOCAL FUNCTION 1: RADIAL THERMAL MODEL
%% ================================================================

function dTdt=radial_rhs_stage815( ...
    t,T,r,area,interface_radius, ...
    R,L,N,dr,rho,cp,k, ...
    h_face,h_edge,Tamb, ...
    laser_intensity,absorption)

    %#ok<INUSD>

    T=T(:);

    thermal_capacity=rho*cp*L*area;

    absorbed_power=absorption*laser_intensity.*area;

    face_loss=2*h_face*(T-Tamb).*area;

    radial_conduction=zeros(N,1);

    for i=1:N-1

        interface_area=2*pi*interface_radius(i)*L;

        conductance=k*interface_area/dr;

        heat_flow=conductance*(T(i+1)-T(i));

        radial_conduction(i)=radial_conduction(i)+heat_flow;

        radial_conduction(i+1)= ...
            radial_conduction(i+1)-heat_flow;

    end

    edge_area=2*pi*R*L;

    edge_loss=h_edge*edge_area*(T(N)-Tamb);

    radial_conduction(N)=radial_conduction(N)-edge_loss;

    net_power=absorbed_power-face_loss+radial_conduction;

    dTdt=net_power./thermal_capacity;

end

%% ================================================================
% LOCAL FUNCTION 2: BOX-CONSTRAINED ACTIVE-SET OPTIMISER
%% ================================================================

function [x,iterations,kkt_residual,converged]= ...
    bounded_quadratic_active_set815( ...
    H,g,lower_bound,upper_bound,x_initial, ...
    max_iterations,tolerance)

    % Minimise:
    %   0.5*x'*H*x + g'*x
    %
    % Subject to:
    %   lower_bound <= x <= upper_bound

    n=numel(g);

    x=min(max(x_initial,lower_bound),upper_bound);

    active=zeros(n,1);

    active(abs(x-lower_bound)<=tolerance)=-1;

    active(abs(x-upper_bound)<=tolerance)=1;

    converged=false;

    kkt_residual=inf;

    for iterations=1:max_iterations

        free_indices=find(active==0);

        active_indices=find(active~=0);

        %% Solve free-variable subsystem

        if ~isempty(free_indices)

            if isempty(active_indices)

                rhs=-g(free_indices);

            else

                rhs=-g(free_indices)- ...
                    H(free_indices,active_indices)*x(active_indices);

            end

            reduced_H=H(free_indices,free_indices);

            x(free_indices)=reduced_H\rhs;

        end

        %% Check free-variable bound violations

        lower_violation=lower_bound-x;

        upper_violation=x-upper_bound;

        lower_violation(active~=0)=-inf;

        upper_violation(active~=0)=-inf;

        [max_lower,index_lower]=max(lower_violation);

        [max_upper,index_upper]=max(upper_violation);

        if max(max_lower,max_upper)>tolerance

            if max_lower>=max_upper

                active(index_lower)=-1;

                x(index_lower)=lower_bound;

            else

                active(index_upper)=1;

                x(index_upper)=upper_bound;

            end

            continue;

        end

        %% KKT conditions

        gradient=H*x+g;

        lower_indices=find(active==-1);

        upper_indices=find(active==1);

        free_indices=find(active==0);

        lower_violation_KKT=zeros(n,1);

        upper_violation_KKT=zeros(n,1);

        free_violation_KKT=zeros(n,1);

        lower_violation_KKT(lower_indices)= ...
            max(0,-gradient(lower_indices));

        upper_violation_KKT(upper_indices)= ...
            max(0,gradient(upper_indices));

        free_violation_KKT(free_indices)= ...
            abs(gradient(free_indices));

        all_violations=[ ...
            lower_violation_KKT; ...
            upper_violation_KKT; ...
            free_violation_KKT];

        kkt_residual=max(all_violations);

        %% Release violating active bound

        [worst_lower,index_lower]=max(lower_violation_KKT);

        [worst_upper,index_upper]=max(upper_violation_KKT);

        if max(worst_lower,worst_upper)>tolerance

            if worst_lower>=worst_upper

                active(index_lower)=0;

            else

                active(index_upper)=0;

            end

            continue;

        end

        %% Convergence

        feasible=all(x>=lower_bound-tolerance) && ...
                 all(x<=upper_bound+tolerance);

        if feasible && kkt_residual<=tolerance

            converged=true;

            break;

        end

    end

    x=min(max(x,lower_bound),upper_bound);

    gradient=H*x+g;

    lower_active=abs(x-lower_bound)<=10*tolerance;

    upper_active=abs(x-upper_bound)<=10*tolerance;

    free_active=~(lower_active|upper_active);

    violations=[];

    if any(lower_active)

        violations=[violations; ...
            max(0,-gradient(lower_active))];

    end

    if any(upper_active)

        violations=[violations; ...
            max(0,gradient(upper_active))];

    end

    if any(free_active)

        violations=[violations; ...
            abs(gradient(free_active))];

    end

    if isempty(violations)

        kkt_residual=0;

    else

        kkt_residual=max(violations);

    end

    converged=converged && ...
        all(x>=lower_bound-10*tolerance) && ...
        all(x<=upper_bound+10*tolerance);

end

%% ================================================================
% LOCAL FUNCTION 3: SAVE FIGURES
%% ================================================================

function save_stage815_figure(fig,folder,filename)

    savefig(fig,fullfile(folder,[filename,'.fig']));

    exportgraphics(fig, ...
        fullfile(folder,[filename,'.png']), ...
        'Resolution',300);

    fprintf('Figure saved: %s\n',filename);

end

%% ================================================================
% LOCAL FUNCTION 4: PASS / FAIL
%% ================================================================

function output=pass_fail_text815(condition)

    if condition
        output='PASS';
    else
        output='FAIL';
    end

end
