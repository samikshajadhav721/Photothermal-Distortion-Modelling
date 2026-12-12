
clc;
clear;
close all;

%% =========================================================
% STAGE 8.9: WAVEFRONT SENSOR NOISE AND MEASUREMENT DELAY
%
% Includes:
% 1. Residual wavefront measurement
% 2. Sensor measurement noise
% 3. Sensor measurement delay
% 4. Feedback-based actuator correction
% 5. First-order actuator response
% 6. Actuator slew-rate limitation
% 7. Actuator stroke limitation
% 8. Figure saving as FIG and PNG
%
% ==========================================================

fprintf('\n========================================\n');
fprintf(' STAGE 8.9: SENSOR NOISE AND DELAY\n');
fprintf('========================================\n');

%% 1. LOAD STAGE 8.8 RESULTS

load('photothermal_stage8_8_results.mat', ...
    'time','dt','OPD_nm','F','area');

fprintf('\nStage 8.8 results loaded successfully.\n');

%% 2. MODEL PARAMETERS

N = length(area);
M = size(F,2);

weights = area(:)/sum(area);
sqrt_weights = sqrt(weights);

number_of_times = length(time);

stroke_limit_nm = 75;

actuator_tau = 1.0;

maximum_slew_rate = 5.0;

controller_gain = 0.5;

%% 3. SENSOR TEST CASES

% Noise RMS is expressed in nm of radial OPD measurement noise.

noise_levels = [0 0.1 0.5 0 0 0.1];

sensor_delays = [0 0 0 0.10 0.25 0.10];

case_names = {
    'Ideal sensor'
    'Low noise'
    'Higher noise'
    '0.10 s delay'
    '0.25 s delay'
    'Noise + delay'
};

number_of_cases = length(noise_levels);

%% 4. ACTUATOR CONSTRAINTS

lower_stroke = -stroke_limit_nm*ones(M,1);
upper_stroke = stroke_limit_nm*ones(M,1);

% The mirror surface displacement produces twice the
% optical path change, as in the preceding stages.

C = (2*F).*sqrt_weights;

options = optimoptions('lsqlin', ...
    'Display','off', ...
    'OptimalityTolerance',1e-10, ...
    'StepTolerance',1e-12);

%% 5. PRINT MODEL PARAMETERS

fprintf('\n========== MODEL PARAMETERS ==========\n');

fprintf('Radial points = %d\n',N);

fprintf('Actuators = %d\n',M);

fprintf('Time samples = %d\n',number_of_times);

fprintf('Duration = %.2f seconds\n',time(end));

fprintf('Sampling interval = %.3f seconds\n',dt);

fprintf('Actuator response time = %.2f seconds\n',actuator_tau);

fprintf('Maximum actuator slew rate = %.2f nm/s\n',...
    maximum_slew_rate);

fprintf('Actuator stroke = +/- %.1f nm\n',stroke_limit_nm);

fprintf('Feedback gain = %.2f\n',controller_gain);

%% 6. PREALLOCATE RESULTS

actual_commands_nm = zeros(M,number_of_times,number_of_cases);

true_residual_nm = zeros(number_of_times,N,number_of_cases);

measured_residual_nm = zeros(number_of_times,N,number_of_cases);

RMS_before_nm = zeros(number_of_times,1);

RMS_after_nm = zeros(number_of_times,number_of_cases);

measured_RMS_nm = zeros(number_of_times,number_of_cases);

correction_percentage = zeros(number_of_times,number_of_cases);

maximum_RMS_nm = zeros(number_of_cases,1);

final_RMS_nm = zeros(number_of_cases,1);

final_correction = zeros(number_of_cases,1);

maximum_displacement_nm = zeros(number_of_cases,1);

maximum_actual_slew_nm_s = zeros(number_of_cases,1);

%% 7. ORIGINAL THERMAL DISTORTION

for j = 1:number_of_times

    current_OPD = OPD_nm(j,:)';

    RMS_before_nm(j) = sqrt(...
        sum(weights.*current_OPD.^2));

end

original_final_RMS = RMS_before_nm(end);

%% 8. FEEDBACK SIMULATION

fprintf('\n========================================\n');
fprintf(' STARTING SENSOR FEEDBACK SIMULATION\n');
fprintf('========================================\n');

for c = 1:number_of_cases

    noise_sigma = noise_levels(c);

    sensor_delay = sensor_delays(c);

    delay_samples = round(sensor_delay/dt);

    fprintf('\n----------------------------------------\n');

    fprintf('CASE %d: %s\n',c,case_names{c});

    fprintf('Noise RMS = %.3f nm\n',noise_sigma);

    fprintf('Sensor delay = %.3f seconds\n',sensor_delay);

    fprintf('Delay samples = %d\n',delay_samples);

    % Repeatable random noise for each case
    rng(100+c);

    % Actuators begin at zero displacement
    actual = zeros(M,1);

    actual_commands_nm(:,1,c) = actual;

    % Residual history stores the true residual wavefront
    % before sensor noise and delay are applied.

    residual_history = zeros(number_of_times,N);

    for j = 1:number_of_times

        %% A. CALCULATE TRUE RESIDUAL

        current_OPD = OPD_nm(j,:)';

        current_mirror_shape = F*actual;

        current_residual = current_OPD + ...
            2*current_mirror_shape;

        residual_history(j,:) = current_residual';

        true_residual_nm(j,:,c) = current_residual';

        RMS_after_nm(j,c) = sqrt(...
            sum(weights.*current_residual.^2));

        %% B. SENSOR MEASUREMENT DELAY

        delayed_index = max(1,j-delay_samples);

        delayed_residual = ...
            residual_history(delayed_index,:)';

        %% C. ADD MEASUREMENT NOISE

        noise = noise_sigma*randn(N,1);

        measurement = delayed_residual+noise;

        measured_residual_nm(j,:,c) = measurement';

        measured_RMS_nm(j,c) = sqrt(...
            sum(weights.*measurement.^2));

        %% D. CALCULATE INCREMENTAL CORRECTION

        % The controller calculates a correction relative
        % to the current actuator displacement.

        lower_increment = lower_stroke-actual;

        upper_increment = upper_stroke-actual;

        target_rhs = -sqrt_weights.*measurement;

        [increment,~,~,exitflag] = lsqlin(...
            C,target_rhs,[],[],[],[],...
            lower_increment,upper_increment,[],options);

        if exitflag <= 0

            warning('Optimization issue at sample %d, case %d.',...
                j,c);

        end

        %% E. APPLY FEEDBACK GAIN

        target = actual+controller_gain*increment;

        % Enforce absolute actuator stroke limits
        target = max(min(target,upper_stroke),lower_stroke);

        %% F. ACTUATOR FIRST-ORDER RESPONSE

        if j < number_of_times

            response_factor = 1-exp(-dt/actuator_tau);

            unconstrained = actual + ...
                (target-actual)*response_factor;

            %% G. APPLY SLEW-RATE LIMIT

            maximum_step = maximum_slew_rate*dt;

            requested_change = unconstrained-actual;

            limited_change = max(...
                min(requested_change,maximum_step),...
                -maximum_step);

            actual = actual+limited_change;

            %% H. ENFORCE STROKE LIMIT

            actual = max(min(actual,upper_stroke),lower_stroke);

            actual_commands_nm(:,j+1,c) = actual;

        end

    end

    %% 9. CASE PERFORMANCE

    maximum_RMS_nm(c) = max(RMS_after_nm(:,c));

    final_RMS_nm(c) = RMS_after_nm(end,c);

    final_correction(c) = ...
        (1-final_RMS_nm(c)/original_final_RMS)*100;

    maximum_displacement_nm(c) = ...
        max(abs(actual_commands_nm(:,:,c)),[],'all');

    actual_slew = diff(actual_commands_nm(:,:,c),1,2)/dt;

    maximum_actual_slew_nm_s(c) = ...
        max(abs(actual_slew),[],'all');

    fprintf('\n========== CASE RESULTS ==========\n');

    fprintf('Maximum true residual RMS = %.6f nm\n',...
        maximum_RMS_nm(c));

    fprintf('Final true residual RMS = %.6f nm\n',...
        final_RMS_nm(c));

    fprintf('Maximum measured RMS = %.6f nm\n',...
        max(measured_RMS_nm(:,c)));

    fprintf('Final correction = %.4f %%\n',...
        final_correction(c));

    fprintf('Maximum actuator displacement = %.6f nm\n',...
        maximum_displacement_nm(c));

    fprintf('Maximum actual slew rate = %.6f nm/s\n',...
        maximum_actual_slew_nm_s(c));

end

%% 10. FINAL COMPARISON

fprintf('\n========================================\n');
fprintf(' STAGE 8.9 FINAL COMPARISON\n');
fprintf('========================================\n');

fprintf(['Case              Noise     Delay     Maximum RMS' ...
    '     Final RMS     Correction\n']);

for c = 1:number_of_cases

    fprintf('%-17s %6.2f    %6.2f     %9.5f    %9.5f    %8.4f %%\n',...
        case_names{c},...
        noise_levels(c),...
        sensor_delays(c),...
        maximum_RMS_nm(c),...
        final_RMS_nm(c),...
        final_correction(c));

end

%% 11. FIGURE 1: TRUE RESIDUAL RMS OPD

fig1 = figure('Name','Stage8_9_Residual_RMS');

hold on;

for c = 1:number_of_cases

    plot(time,RMS_after_nm(:,c),'LineWidth',1.3);

end

xlabel('Time (s)');
ylabel('True residual RMS OPD (nm)');

title('Residual RMS OPD with Sensor Noise and Delay');

legend(case_names,'Location','best');

grid on;
hold off;

%% 12. FIGURE 2: MAXIMUM RMS COMPARISON

fig2 = figure('Name','Stage8_9_Maximum_RMS');

bar(maximum_RMS_nm);

xticks(1:number_of_cases);

xticklabels(case_names);

xtickangle(25);

ylabel('Maximum true residual RMS OPD (nm)');

title('Maximum RMS OPD for Sensor Conditions');

grid on;

%% 13. FIGURE 3: FINAL RMS COMPARISON

fig3 = figure('Name','Stage8_9_Final_RMS');

bar(final_RMS_nm);

xticks(1:number_of_cases);

xticklabels(case_names);

xtickangle(25);

ylabel('Final true residual RMS OPD (nm)');

title('Final RMS OPD for Sensor Conditions');

grid on;

%% 14. FIGURE 4: TRUE AND MEASURED RESIDUAL

% Use combined noise and delay case.

selected_case = 6;

fig4 = figure('Name','Stage8_9_True_vs_Measured');

plot(time,RMS_after_nm(:,selected_case),...
    'LineWidth',1.5);

hold on;

plot(time,measured_RMS_nm(:,selected_case),...
    'LineWidth',1.1);

xlabel('Time (s)');

ylabel('RMS OPD (nm)');

title('True and Measured Residual RMS');

legend('True residual','Measured residual',...
    'Location','best');

grid on;
hold off;

%% 15. FIGURE 5: FIRST ACTUATOR RESPONSE

fig5 = figure('Name','Stage8_9_Actuator_Response');

hold on;

for c = [1 3 5 6]

    plot(time,actual_commands_nm(1,:,c),...
        'LineWidth',1.3);

end

xlabel('Time (s)');

ylabel('Actuator 1 displacement (nm)');

title('Actuator Response under Sensor Conditions');

legend(case_names([1 3 5 6]),'Location','best');

grid on;
hold off;

%% 16. FIGURE 6: SENSOR MEASUREMENT ERROR

fig6 = figure('Name','Stage8_9_Measurement_Error');

hold on;

for c = [1 3 5 6]

    measurement_error = ...
        measured_RMS_nm(:,c)-RMS_after_nm(:,c);

    plot(time,measurement_error,'LineWidth',1.2);

end

xlabel('Time (s)');

ylabel('Measured RMS - True RMS (nm)');

title('Difference between Measured and True RMS');

legend(case_names([1 3 5 6]),'Location','best');

grid on;
hold off;

%% 17. FIGURE 7: ACTUAL ACTUATOR SLEW RATE

fig7 = figure('Name','Stage8_9_Actuator_Slew_Rate');

hold on;

for c = [1 3 5 6]

    actuator_slew = ...
        diff(actual_commands_nm(1,:,c))/dt;

    plot(time(2:end),actuator_slew,...
        'LineWidth',1.2);

end

yline(maximum_slew_rate,'k--','Upper limit');

yline(-maximum_slew_rate,'k--','Lower limit');

xlabel('Time (s)');

ylabel('Actuator 1 slew rate (nm/s)');

title('Actuator Slew Rate with Sensor Imperfections');

legend([case_names([1 3 5 6]); ...
    {'Upper limit';'Lower limit'}],...
    'Location','best');

grid on;
hold off;

%% 18. SAVE FIGURES

figureFolder = fullfile(pwd,'Stage8_9_Figures');

if ~exist(figureFolder,'dir')

    mkdir(figureFolder);

end

figureHandles = [fig1 fig2 fig3 fig4 fig5 fig6 fig7];

figureNames = {
    'Stage8_9_Residual_RMS'
    'Stage8_9_Maximum_RMS'
    'Stage8_9_Final_RMS'
    'Stage8_9_True_vs_Measured'
    'Stage8_9_Actuator_Response'
    'Stage8_9_Measurement_Error'
    'Stage8_9_Actuator_Slew_Rate'
};

for j = 1:length(figureHandles)

    savefig(figureHandles(j),...
        fullfile(figureFolder,[figureNames{j},'.fig']));

    exportgraphics(figureHandles(j),...
        fullfile(figureFolder,[figureNames{j},'.png']),...
        'Resolution',300);

    fprintf('Saved figure: %s\n',figureNames{j});

end

%% 19. SAVE RESULTS

save('photothermal_stage8_9_results.mat',...
    'time',...
    'dt',...
    'noise_levels',...
    'sensor_delays',...
    'case_names',...
    'controller_gain',...
    'actuator_tau',...
    'maximum_slew_rate',...
    'stroke_limit_nm',...
    'actual_commands_nm',...
    'true_residual_nm',...
    'measured_residual_nm',...
    'RMS_before_nm',...
    'RMS_after_nm',...
    'measured_RMS_nm',...
    'correction_percentage',...
    'maximum_RMS_nm',...
    'final_RMS_nm',...
    'final_correction',...
    'maximum_displacement_nm',...
    'maximum_actual_slew_nm_s',...
    'F','area','weights','OPD_nm');

fprintf('\nStage 8.9 results saved successfully.\n');

fprintf('========================================\n');
