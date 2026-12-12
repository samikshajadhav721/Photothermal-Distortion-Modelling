
clc;
clear;
close all;

%% =========================================================
% STAGE 8.10: WAVEFRONT SENSOR FILTERING
%
% Comparison:
% 1. No filtering
% 2. Moving average: 5, 10, 20 samples
% 3. First-order low-pass: 0.05, 0.10, 0.25 seconds
%
% Includes:
% - Sensor noise
% - Sensor measurement delay
% - Closed-loop feedback
% - Actuator response dynamics
% - Stroke and slew-rate constraints
% - Figure saving (.fig and 300-DPI .png)
%
% ==========================================================

fprintf('\n========================================\n');
fprintf(' STAGE 8.10: SENSOR FILTERING\n');
fprintf('========================================\n');

%% 1. LOAD PREVIOUS RESULTS

load('photothermal_stage8_8_results.mat', ...
    'time','dt','OPD_nm','F','area');

fprintf('\nStage 8.8 model data loaded successfully.\n');

%% 2. BASIC MODEL PARAMETERS

N = length(area);

M = size(F,2);

Nt = length(time);

weights = area(:)/sum(area);

sqrt_weights = sqrt(weights);

%% 3. SENSOR PARAMETERS

sensor_noise_sigma = 0.5;    % nm RMS

sensor_delay = 0.10;         % seconds

delay_samples = round(sensor_delay/dt);

%% 4. ACTUATOR PARAMETERS

stroke_limit = 75;           % nm

actuator_tau = 1.0;           % seconds

maximum_slew_rate = 5.0;     % nm/s

controller_gain = 0.5;

%% 5. FILTER CONFIGURATIONS

filter_names = {
    'No filtering'
    'Moving average 5'
    'Moving average 10'
    'Moving average 20'
    'Low pass 0.05 s'
    'Low pass 0.10 s'
    'Low pass 0.25 s'
};

filter_types = {
    'none'
    'moving'
    'moving'
    'moving'
    'lowpass'
    'lowpass'
    'lowpass'
};

filter_parameters = [
    0
    5
    10
    20
    0.05
    0.10
    0.25
];

number_of_filters = length(filter_names);

%% 6. OPTIMIZATION SETTINGS

C = 2*F.*sqrt_weights;

lower_stroke = -stroke_limit*ones(M,1);

upper_stroke = stroke_limit*ones(M,1);

options = optimoptions('lsqlin', ...
    'Display','off', ...
    'OptimalityTolerance',1e-10, ...
    'StepTolerance',1e-12);

%% 7. PRINT MODEL PARAMETERS

fprintf('\n========== MODEL PARAMETERS ==========\n');

fprintf('Radial cells = %d\n',N);

fprintf('Actuators = %d\n',M);

fprintf('Time samples = %d\n',Nt);

fprintf('Simulation duration = %.2f seconds\n',time(end));

fprintf('Sampling interval = %.3f seconds\n',dt);

fprintf('Sensor noise = %.3f nm RMS\n',sensor_noise_sigma);

fprintf('Sensor delay = %.3f seconds\n',sensor_delay);

fprintf('Delay samples = %d\n',delay_samples);

fprintf('Actuator response time = %.2f seconds\n',actuator_tau);

fprintf('Maximum slew rate = %.2f nm/s\n',maximum_slew_rate);

fprintf('Stroke limit = +/- %.1f nm\n',stroke_limit);

fprintf('Feedback gain = %.2f\n',controller_gain);

%% 8. ORIGINAL DISTORTION

RMS_before_nm = zeros(Nt,1);

for j = 1:Nt

    current_OPD = OPD_nm(j,:)';

    RMS_before_nm(j) = sqrt(...
        sum(weights.*current_OPD.^2));

end

original_final_RMS = RMS_before_nm(end);

%% 9. PREALLOCATE OUTPUTS

RMS_after_nm = zeros(Nt,number_of_filters);

measured_RMS_nm = zeros(Nt,number_of_filters);

measurement_error_RMS_nm = zeros(Nt,number_of_filters);

actuator_commands_nm = zeros(M,Nt,number_of_filters);

maximum_RMS_nm = zeros(number_of_filters,1);

final_RMS_nm = zeros(number_of_filters,1);

final_correction_percent = zeros(number_of_filters,1);

maximum_measurement_error_nm = zeros(number_of_filters,1);

mean_measurement_error_nm = zeros(number_of_filters,1);

maximum_displacement_nm = zeros(number_of_filters,1);

maximum_slew_nm_s = zeros(number_of_filters,1);

%% 10. RUN FILTERING EXPERIMENTS

fprintf('\n========================================\n');
fprintf(' STARTING FILTERING SIMULATIONS\n');
fprintf('========================================\n');

for c = 1:number_of_filters

    fprintf('\n----------------------------------------\n');

    fprintf('FILTER CASE %d: %s\n',c,filter_names{c});

    actual = zeros(M,1);

    actuator_commands_nm(:,1,c) = actual;

    % Reinitialize noise generator for every case.
    % This ensures identical noise sequences are used
    % in all seven filtering experiments.

    rng(890);

    % Sensor-delay circular buffer
    delay_buffer = zeros(N,delay_samples+1);

    % Initialize the buffer with the initial distortion
    initial_OPD = OPD_nm(1,:)';

    %delay_buffer(:,:) = initial_OPD;
    delay_buffer = repmat(initial_OPD, 1, delay_samples + 1);
    fprintf('Delay buffer dimensions = %d x %d\n', ...
        size(delay_buffer,1), size(delay_buffer,2));

    assert(size(delay_buffer,1) == 201, ...
        'Incorrect number of radial cells in delay buffer.');

    assert(size(delay_buffer,2) == delay_samples + 1, ...
        'Incorrect number of delay buffer columns.');
    
    % Moving-average filter storage
    if strcmp(filter_types{c},'moving')

        window_length = filter_parameters(c);

        raw_buffer = zeros(N,window_length);

        running_sum = zeros(N,1);

    end

    % Low-pass filter storage
    if strcmp(filter_types{c},'lowpass')

        filter_tau = filter_parameters(c);

        filter_alpha = exp(-dt/filter_tau);

        previous_filtered = [];

    end

    %% TIME LOOP

    for j = 1:Nt

        %% A. TRUE CURRENT RESIDUAL

        current_OPD = OPD_nm(j,:)';

        current_mirror = F*actual;

        current_residual = current_OPD+2*current_mirror;

        RMS_after_nm(j,c) = sqrt(...
            sum(weights.*current_residual.^2));

        %% B. STORE CURRENT RESIDUAL IN DELAY BUFFER

        buffer_index = mod(j-1,delay_samples+1)+1;

        delay_buffer(:,buffer_index) = current_residual;

        %% C. GET DELAYED WAVEFRONT

        if j > delay_samples

            delayed_index = mod(j-delay_samples-1,...
                delay_samples+1)+1;

            delayed_residual = delay_buffer(:,delayed_index);

        else

            delayed_residual = initial_OPD;

        end

        %% D. ADD SENSOR NOISE

        noise = sensor_noise_sigma*randn(N,1);

        raw_measurement = delayed_residual+noise;

        %% E. APPLY SELECTED FILTER

        if strcmp(filter_types{c},'none')

            filtered_measurement = raw_measurement;

        elseif strcmp(filter_types{c},'moving')

            % Update moving-average circular buffer

            moving_index = mod(j-1,window_length)+1;

            if j > window_length

                running_sum = running_sum-...
                    raw_buffer(:,moving_index);

            end

            raw_buffer(:,moving_index) = raw_measurement;

            running_sum = running_sum+raw_measurement;

            number_in_window = min(j,window_length);

            filtered_measurement = ...
                running_sum/number_in_window;

        elseif strcmp(filter_types{c},'lowpass')

            if isempty(previous_filtered)

                filtered_measurement = raw_measurement;

            else

                filtered_measurement = ...
                    filter_alpha*previous_filtered+...
                    (1-filter_alpha)*raw_measurement;

            end

            previous_filtered = filtered_measurement;

        end

        %% F. SENSOR PERFORMANCE

        measured_RMS_nm(j,c) = sqrt(...
            sum(weights.*filtered_measurement.^2));

        measurement_error = ...
            filtered_measurement-current_residual;

        measurement_error_RMS_nm(j,c) = sqrt(...
            sum(weights.*measurement_error.^2));

        %% G. CALCULATE INCREMENTAL ACTUATOR CORRECTION

        lower_increment = lower_stroke-actual;

        upper_increment = upper_stroke-actual;

        target_rhs = -sqrt_weights.*filtered_measurement;

        [increment,~,~,exitflag] = lsqlin(...
            C,target_rhs,[],[],[],[],...
            lower_increment,upper_increment,[],options);

        if exitflag <= 0

            warning('Optimization issue at sample %d, case %d.',...
                j,c);

        end

        %% H. APPLY FEEDBACK GAIN

        target = actual+controller_gain*increment;

        target = max(min(target,upper_stroke),lower_stroke);

        %% I. FIRST-ORDER ACTUATOR RESPONSE

        if j < Nt

            response_factor = 1-exp(-dt/actuator_tau);

            unconstrained = actual+...
                response_factor*(target-actual);

            %% J. SLEW-RATE LIMIT

            maximum_step = maximum_slew_rate*dt;

            requested_change = unconstrained-actual;

            limited_change = max(...
                min(requested_change,maximum_step),...
                -maximum_step);

            actual = actual+limited_change;

            %% K. STROKE LIMIT

            actual = max(min(actual,upper_stroke),lower_stroke);

            actuator_commands_nm(:,j+1,c) = actual;

        end

    end

    %% 11. CASE PERFORMANCE

    maximum_RMS_nm(c) = max(RMS_after_nm(:,c));

    final_RMS_nm(c) = RMS_after_nm(end,c);

    final_correction_percent(c) = ...
        (1-final_RMS_nm(c)/original_final_RMS)*100;

    maximum_measurement_error_nm(c) = ...
        max(measurement_error_RMS_nm(:,c));

    mean_measurement_error_nm(c) = ...
        mean(measurement_error_RMS_nm(:,c));

    maximum_displacement_nm(c) = ...
        max(abs(actuator_commands_nm(:,:,c)),[],'all');

    actual_slew = diff(actuator_commands_nm(:,:,c),1,2)/dt;

    maximum_slew_nm_s(c) = max(abs(actual_slew),[],'all');

    %% 12. PRINT RESULTS

    fprintf('\n========== FILTER RESULTS ==========\n');

    fprintf('Maximum true residual RMS = %.6f nm\n',...
        maximum_RMS_nm(c));

    fprintf('Final true residual RMS = %.6f nm\n',...
        final_RMS_nm(c));

    fprintf('Mean measurement error RMS = %.6f nm\n',...
        mean_measurement_error_nm(c));

    fprintf('Maximum measurement error RMS = %.6f nm\n',...
        maximum_measurement_error_nm(c));

    fprintf('Final correction = %.4f %%\n',...
        final_correction_percent(c));

    fprintf('Maximum actuator displacement = %.6f nm\n',...
        maximum_displacement_nm(c));

    fprintf('Maximum actuator slew rate = %.6f nm/s\n',...
        maximum_slew_nm_s(c));

end

%% 13. FINAL COMPARISON TABLE

fprintf('\n========================================\n');
fprintf(' STAGE 8.10 FINAL COMPARISON\n');
fprintf('========================================\n');

fprintf(['Filter                  Maximum RMS   Final RMS' ...
    '   Mean Error   Correction\n']);

for c = 1:number_of_filters

    fprintf('%-22s %9.5f   %9.5f   %9.5f   %8.4f %%\n',...
        filter_names{c},...
        maximum_RMS_nm(c),...
        final_RMS_nm(c),...
        mean_measurement_error_nm(c),...
        final_correction_percent(c));

end

%% 14. FIGURE 1: DYNAMIC TRUE RESIDUAL RMS

fig1 = figure('Name','Stage8_10_Dynamic_RMS');

hold on;

for c = 1:number_of_filters

    plot(time,RMS_after_nm(:,c),'LineWidth',1.1);

end

xlabel('Time (s)');

ylabel('True residual RMS OPD (nm)');

title('Effect of Sensor Filtering on Residual RMS OPD');

legend(filter_names,'Location','best');

grid on;

hold off;

%% 15. FIGURE 2: MEASUREMENT ERROR

fig2 = figure('Name','Stage8_10_Measurement_Error');

hold on;

for c = 1:number_of_filters

    plot(time,measurement_error_RMS_nm(:,c),...
        'LineWidth',1.1);

end

xlabel('Time (s)');

ylabel('Wavefront measurement error RMS (nm)');

title('Sensor Measurement Error with Different Filters');

legend(filter_names,'Location','best');

grid on;

hold off;

%% 16. FIGURE 3: MAXIMUM RESIDUAL RMS

fig3 = figure('Name','Stage8_10_Maximum_RMS');

bar(maximum_RMS_nm);

xticks(1:number_of_filters);

xticklabels(filter_names);

xtickangle(30);

ylabel('Maximum true residual RMS OPD (nm)');

title('Maximum Residual RMS Comparison');

grid on;

%% 17. FIGURE 4: FINAL RESIDUAL RMS

fig4 = figure('Name','Stage8_10_Final_RMS');

bar(final_RMS_nm);

xticks(1:number_of_filters);

xticklabels(filter_names);

xtickangle(30);

ylabel('Final true residual RMS OPD (nm)');

title('Final Residual RMS Comparison');

grid on;

%% 18. FIGURE 5: MEAN MEASUREMENT ERROR

fig5 = figure('Name','Stage8_10_Mean_Measurement_Error');

bar(mean_measurement_error_nm);

xticks(1:number_of_filters);

xticklabels(filter_names);

xtickangle(30);

ylabel('Mean measurement error RMS (nm)');

title('Mean Sensor Measurement Error');

grid on;

%% 19. FIGURE 6: ACTUATOR RESPONSE

fig6 = figure('Name','Stage8_10_Actuator_Response');

hold on;

selected_cases = [1 2 4 5 6 7];

for c = selected_cases

    plot(time,actuator_commands_nm(1,:,c),...
        'LineWidth',1.1);

end

xlabel('Time (s)');

ylabel('Actuator 1 displacement (nm)');

title('Actuator Response under Different Filtering Methods');

legend(filter_names(selected_cases),'Location','best');

grid on;

hold off;

%% 20. FIGURE 7: MAXIMUM ACTUATOR SLEW RATE

fig7 = figure('Name','Stage8_10_Actuator_Slew');

bar(maximum_slew_nm_s);

hold on;

yline(maximum_slew_rate,'k--','Maximum allowed slew rate');

xticks(1:number_of_filters);

xticklabels(filter_names);

xtickangle(30);

ylabel('Maximum actuator slew rate (nm/s)');

title('Actuator Slew-Rate Comparison');

grid on;

hold off;

%% 21. SAVE FIGURES

figureFolder = fullfile(pwd,'Stage8_10_Figures');

if ~exist(figureFolder,'dir')

    mkdir(figureFolder);

end

figureHandles = [fig1 fig2 fig3 fig4 fig5 fig6 fig7];

figureNames = {
    'Stage8_10_Dynamic_RMS'
    'Stage8_10_Measurement_Error'
    'Stage8_10_Maximum_RMS'
    'Stage8_10_Final_RMS'
    'Stage8_10_Mean_Measurement_Error'
    'Stage8_10_Actuator_Response'
    'Stage8_10_Actuator_Slew'
};

for j = 1:length(figureHandles)

    savefig(figureHandles(j),...
        fullfile(figureFolder,[figureNames{j},'.fig']));

    exportgraphics(figureHandles(j),...
        fullfile(figureFolder,[figureNames{j},'.png']),...
        'Resolution',300);

    fprintf('Saved figure: %s\n',figureNames{j});

end

%% 22. SAVE RESULTS

save('photothermal_stage8_10_results.mat',...
    'time','dt','filter_names','filter_types',...
    'filter_parameters','sensor_noise_sigma',...
    'sensor_delay','delay_samples','stroke_limit',...
    'actuator_tau','maximum_slew_rate',...
    'controller_gain','RMS_before_nm','RMS_after_nm',...
    'measured_RMS_nm','measurement_error_RMS_nm',...
    'actuator_commands_nm','maximum_RMS_nm',...
    'final_RMS_nm','final_correction_percent',...
    'maximum_measurement_error_nm',...
    'mean_measurement_error_nm',...
    'maximum_displacement_nm','maximum_slew_nm_s',...
    'OPD_nm','F','area','weights');

fprintf('\nStage 8.10 results saved successfully.\n');

fprintf('Figures saved in Stage8_10_Figures.\n');

fprintf('========================================\n');
