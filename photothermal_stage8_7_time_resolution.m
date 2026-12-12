
clc;
clear;
close all;

%% =========================================================
% STAGE 8.7
% TIME-RESOLUTION AND NUMERICAL SENSITIVITY
%
% Compare 5 s, 1 s and 0.5 s sampling.
% Finer data are interpolated from the original Stage 7 data.
% This is NOT a new thermal simulation.
% ==========================================================

fprintf('\n========================================\n');
fprintf(' STAGE 8.7: TIME-RESOLUTION STUDY\n');
fprintf('========================================\n');

%% 1. LOAD STAGE 8.5 RESULTS

load('photothermal_stage8_5_results.mat');

fprintf('\nStage 8.5 results loaded successfully.\n');

%% 2. PREPARE DATA

time_original = time(:);

OPD_original_nm = OPD_window_nm;

command_original_nm = actuator_commands_nm;

load('photothermal_stage8_2_results.mat');

r = r(:);
area = area(:);

[N,M] = size(F);

weights = area/sum(area);

if size(OPD_original_nm,1) ~= length(time_original)
    error('OPD time dimension mismatch.');
end

if size(OPD_original_nm,2) ~= N
    error('OPD radial dimension mismatch.');
end

if size(command_original_nm,1) ~= M
    error('Actuator dimension mismatch.');
end

%% 3. DEFINE TEST PARAMETERS

sampling_intervals = [5 1 0.5];

tau = 1;                  % Actuator response time in seconds
stroke_limit_nm = 75;

number_of_cases = length(sampling_intervals);

fprintf('\n========== MODEL PARAMETERS ==========\n');

fprintf('Original sampling interval = %.2f s\n',...
    median(diff(time_original)));

fprintf('Actuator response time = %.2f s\n',tau);

fprintf('Stroke limit = +/- %.1f nm\n',stroke_limit_nm);

%% 4. PREALLOCATE RESULTS

time_cases = cell(number_of_cases,1);

RMS_before_cases = cell(number_of_cases,1);

RMS_after_cases = cell(number_of_cases,1);

actual_commands_cases = cell(number_of_cases,1);

maximum_RMS_nm = zeros(number_of_cases,1);

final_RMS_nm = zeros(number_of_cases,1);

maximum_command_nm = zeros(number_of_cases,1);

%% 5. RUN EACH SAMPLING CASE

fprintf('\n========== TIME-RESOLUTION COMPARISON ==========\n');

for j = 1:number_of_cases

    dt = sampling_intervals(j);

    % Construct new time vector
    t_new = (time_original(1):dt:time_original(end)).';

    % Ensure final time is included
    if t_new(end) < time_original(end)
        t_new = [t_new; time_original(end)];
    end

    nt = length(t_new);

    % Interpolate original OPD profiles in time
    OPD_new_nm = interp1( ...
        time_original,OPD_original_nm,...
        t_new,'pchip');

    % Interpolate ideal actuator commands in time
    command_new_nm = interp1( ...
        time_original,command_original_nm.',...
        t_new,'pchip').';

    % Keep interpolated commands within physical limits
    command_new_nm = min(max(command_new_nm,...
        -stroke_limit_nm),stroke_limit_nm);

    % Calculate original RMS OPD
    RMS_before = sqrt( ...
        sum(OPD_new_nm.^2.*weights.',2));

    % Initialise actual actuator positions
    actual_nm = zeros(M,nt);

    actual_nm(:,1) = command_new_nm(:,1);

    % First-order actuator response
    for k = 2:nt

        delta_t = t_new(k)-t_new(k-1);

        response_factor = 1-exp(-delta_t/tau);

        actual_nm(:,k) = actual_nm(:,k-1) + ...
            (command_new_nm(:,k-1)-actual_nm(:,k-1)) ...
            * response_factor;

    end

    % Calculate residual RMS OPD
    RMS_after = zeros(nt,1);

    for k = 1:nt

        mirror_shape_nm = F*actual_nm(:,k);

        residual_nm = OPD_new_nm(k,:).' + ...
            2*mirror_shape_nm;

        RMS_after(k) = sqrt( ...
            sum(weights.*residual_nm.^2));

    end

    % Store results
    time_cases{j} = t_new;

    RMS_before_cases{j} = RMS_before;

    RMS_after_cases{j} = RMS_after;

    actual_commands_cases{j} = actual_nm;

    maximum_RMS_nm(j) = max(RMS_after);

    final_RMS_nm(j) = RMS_after(end);

    maximum_command_nm(j) = max(abs(actual_nm(:)));

    fprintf('\nSampling interval = %.2f seconds\n',dt);

    fprintf('Number of samples = %d\n',nt);

    fprintf('Maximum residual RMS OPD = %.6f nm\n',...
        maximum_RMS_nm(j));

    fprintf('Final residual RMS OPD = %.6f nm\n',...
        final_RMS_nm(j));

    fprintf('Maximum actuator displacement = %.6f nm\n',...
        maximum_command_nm(j));

end

%% 6. COMPARE MAXIMUM RMS OPD

fprintf('\n========== SUMMARY ==========\n');

fprintf('Sampling(s)   Maximum RMS(nm)   Final RMS(nm)\n');

for j = 1:number_of_cases

    fprintf('%8.2f      %12.6f    %12.6f\n',...
        sampling_intervals(j),...
        maximum_RMS_nm(j),...
        final_RMS_nm(j));

end

%% 7. CALCULATE DIFFERENCE RELATIVE TO 0.5 s CASE

reference_RMS = maximum_RMS_nm(end);

fprintf('\nDifference relative to 0.5 s case:\n');

for j = 1:number_of_cases

    difference = abs(maximum_RMS_nm(j)-reference_RMS);

    percentage_difference = ...
        difference/max(reference_RMS,eps)*100;

    fprintf('dt = %.2f s: Difference = %.6f nm (%.4f%%)\n',...
        sampling_intervals(j),...
        difference,...
        percentage_difference);

end

%% 8. FIGURE 1: RMS OPD COMPARISON

fig1 = figure('Name','Stage8_7_RMS_Comparison');

hold on;

for j = 1:number_of_cases

    plot(time_cases{j},RMS_after_cases{j},...
        'LineWidth',1.5);

end

xlabel('Time (s)');

ylabel('Residual RMS OPD (nm)');

title('Actuator Tracking at Different Sampling Intervals');

legend('5 seconds','1 second','0.5 seconds',...
    'Location','best');

grid on;
hold off;

%% 9. FIGURE 2: MAXIMUM RMS OPD

fig2 = figure('Name','Stage8_7_Maximum_RMS');

plot(sampling_intervals,maximum_RMS_nm,...
    '-o','LineWidth',2,'MarkerSize',8);

xlabel('Sampling interval (s)');

ylabel('Maximum residual RMS OPD (nm)');

title('Sampling Interval Sensitivity');

set(gca,'XDir','reverse');

grid on;

%% 10. FIGURE 3: FINAL RMS OPD

fig3 = figure('Name','Stage8_7_Final_RMS');

plot(sampling_intervals,final_RMS_nm,...
    '-s','LineWidth',2,'MarkerSize',8);

xlabel('Sampling interval (s)');

ylabel('Final residual RMS OPD (nm)');

title('Final RMS OPD vs Sampling Interval');

set(gca,'XDir','reverse');

grid on;

%% 11. FIGURE 4: ACTUATOR RESPONSE COMPARISON

fig4 = figure('Name','Stage8_7_Actuator_Response');

hold on;

for j = 1:number_of_cases

    t_current = time_cases{j};

    actual_current = actual_commands_cases{j};

    plot(t_current,actual_current(1,:),...
        'LineWidth',1.5);

end

xlabel('Time (s)');

ylabel('Actuator 1 displacement (nm)');

title('Actuator Response at Different Sampling Intervals');

legend('5 seconds','1 second','0.5 seconds',...
    'Location','best');

grid on;
hold off;

%% 12. SAVE FIGURES

figureFolder = fullfile(pwd,'Stage8_7_Figures');

if ~exist(figureFolder,'dir')
    mkdir(figureFolder);
end

figureHandles = [fig1 fig2 fig3 fig4];

figureNames = {
    'Stage8_7_RMS_Comparison'
    'Stage8_7_Maximum_RMS'
    'Stage8_7_Final_RMS'
    'Stage8_7_Actuator_Response'
};

for i = 1:length(figureHandles)

    savefig(figureHandles(i),...
        fullfile(figureFolder,[figureNames{i},'.fig']));

    exportgraphics(figureHandles(i),...
        fullfile(figureFolder,[figureNames{i},'.png']),...
        'Resolution',300);

    fprintf('Saved figure: %s\n',figureNames{i});

end

%% 13. SAVE RESULTS

save('photothermal_stage8_7_results.mat',...
    'sampling_intervals',...
    'tau',...
    'stroke_limit_nm',...
    'maximum_RMS_nm',...
    'final_RMS_nm',...
    'maximum_command_nm',...
    'time_cases',...
    'RMS_before_cases',...
    'RMS_after_cases',...
    'actual_commands_cases');

fprintf('\nStage 8.7 results saved successfully.\n');

fprintf('========================================\n');
