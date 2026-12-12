
clc;
clear;
close all;

%% =========================================================
% STAGE 8.6
% DYNAMIC COMPENSATION WITH ACTUATOR RESPONSE TIME
%
% First-order actuator model:
% tau * da_actual/dt + a_actual = a_command
%
% ==========================================================

fprintf('\n========================================\n');
fprintf(' STAGE 8.6: ACTUATOR DYNAMIC RESPONSE\n');
fprintf('========================================\n');

%% 1. LOAD PREVIOUS RESULTS

load('photothermal_stage8_5_results.mat');

load('photothermal_stage8_2_results.mat');

fprintf('\nStage 8.5 and Stage 8.2 results loaded.\n');

%% 2. EXTRACT MODEL DATA

time = time(:);
r = r(:);
area = area(:);

[N,M] = size(F);

number_of_times = length(time);

% Ideal actuator commands from Stage 8.5
command_nm = actuator_commands_nm;

% Original time-dependent optical distortion
OPD_nm = OPD_window_nm;

if size(command_nm,1) ~= M || size(command_nm,2) ~= number_of_times
    error('Actuator command dimensions do not match.');
end

if size(OPD_nm,1) ~= number_of_times || size(OPD_nm,2) ~= N
    error('OPD dimensions do not match.');
end

weights = area/sum(area);

%% 3. DEFINE ACTUATOR RESPONSE TIMES

tau_values = [1 5 10 20];

number_of_cases = length(tau_values);

stroke_limit_nm = 75;

fprintf('\n========== MODEL PARAMETERS ==========\n');

fprintf('Number of actuators = %d\n',M);

fprintf('Number of radial points = %d\n',N);

fprintf('Number of time steps = %d\n',number_of_times);

fprintf('Simulation duration = %.1f seconds\n',...
    time(end)-time(1));

fprintf('Stroke limit = +/- %.1f nm\n',stroke_limit_nm);

fprintf('\nActuator response times:\n');

disp(tau_values);

%% 4. PREALLOCATE ARRAYS

actual_commands_nm = zeros(M,number_of_times,number_of_cases);

mirror_surface_nm = zeros(number_of_times,N,number_of_cases);

OPD_residual_nm = zeros(number_of_times,N,number_of_cases);

RMS_before_nm = zeros(number_of_times,1);

RMS_after_nm = zeros(number_of_times,number_of_cases);

correction_percentage = zeros(number_of_times,number_of_cases);

maximum_actual_command_nm = zeros(number_of_cases,1);

%% 5. ORIGINAL RMS OPD

for k = 1:number_of_times

    current_OPD = OPD_nm(k,:).';

    RMS_before_nm(k) = sqrt( ...
        sum(weights.*current_OPD.^2));

end

%% 6. SIMULATE ACTUATOR DYNAMICS

fprintf('\nSimulating actuator response...\n');

for j = 1:number_of_cases

    tau = tau_values(j);

    fprintf('\nResponse time constant = %.1f seconds\n',tau);

    % Start with the mirror at its initial command.
    actual_commands_nm(:,1) = ...
        command_nm(:,1);

    for k = 2:number_of_times

        dt = time(k)-time(k-1);

        % Exact first-order response for a held command
        response_factor = 1-exp(-dt/tau);

        actual_commands_nm(:,k,j) = ...
            actual_commands_nm(:,k-1,j) + ...
            (command_nm(:,k-1)-actual_commands_nm(:,k-1,j)) ...
            * response_factor;

    end

    % Calculate actual mirror shape and residual OPD
    for k = 1:number_of_times

        actual_command = actual_commands_nm(:,k,j);

        mirror_shape = F*actual_command;

        residual = OPD_nm(k,:).' + 2*mirror_shape;

        mirror_surface_nm(k,:,j) = mirror_shape.';

        OPD_residual_nm(k,:,j) = residual.';

        RMS_after_nm(k,j) = sqrt( ...
            sum(weights.*residual.^2));

        if RMS_before_nm(k) > 1e-12

            correction_percentage(k,j) = ...
                (1-RMS_after_nm(k,j)/RMS_before_nm(k))*100;

        else

            correction_percentage(k,j) = 0;

        end

    end

    maximum_actual_command_nm(j) = ...
        max(abs(actual_commands_nm(:,:,j)),[],'all');

    fprintf('Maximum actual actuator displacement = %.4f nm\n',...
        maximum_actual_command_nm(j));

    fprintf('Final residual RMS OPD = %.6f nm\n',...
        RMS_after_nm(end,j));

    fprintf('Final correction = %.4f %%\n',...
        correction_percentage(end,j));

end

%% 7. DISPLAY FINAL COMPARISON

fprintf('\n========== FINAL COMPARISON ==========\n');

fprintf('Response time   Final RMS OPD   Correction\n');

for j = 1:number_of_cases

    fprintf('%8.1f s      %10.6f nm    %9.4f %%\n',...
        tau_values(j),...
        RMS_after_nm(end,j),...
        correction_percentage(end,j));

end

fprintf('\nMaximum residual RMS OPD during simulation:\n');

for j = 1:number_of_cases

    fprintf('Tau = %g s : %.6f nm\n',...
        tau_values(j),max(RMS_after_nm(:,j)));

end

%% 8. FIGURE 1: RMS OPD COMPARISON

fig1 = figure('Name','Stage8_6_RMS_OPD');

plot(time,RMS_before_nm,...
    'k--','LineWidth',2);

hold on;

for j = 1:number_of_cases

    plot(time,RMS_after_nm(:,j),...
        'LineWidth',1.6);

end

xlabel('Time (s)');

ylabel('RMS OPD (nm)');

title('Effect of Actuator Response Time on RMS OPD');

legend('Without compensation',...
    '1 s','5 s','10 s','20 s',...
    'Location','best');

grid on;
hold off;

%% 9. FIGURE 2: CORRECTION PERCENTAGE

fig2 = figure('Name','Stage8_6_Correction_Percentage');

hold on;

for j = 1:number_of_cases

    plot(time,correction_percentage(:,j),...
        'LineWidth',1.6);

end

xlabel('Time (s)');

ylabel('Correction achieved (%)');

title('Dynamic Compensation with Actuator Response Time');

legend('1 s','5 s','10 s','20 s',...
    'Location','best');

grid on;
hold off;

%% 10. FIGURE 3: COMMAND VS ACTUAL DISPLACEMENT

% Display the first actuator for the slowest response case

slow_case = number_of_cases;

fig3 = figure('Name','Stage8_6_Command_vs_Actual');

plot(time,command_nm(1,:),...
    '--','LineWidth',2);

hold on;

plot(time,actual_commands_nm(1,:,slow_case),...
    'LineWidth',2);

xlabel('Time (s)');

ylabel('Actuator 1 displacement (nm)');

title('Commanded and Actual Actuator Displacement');

legend('Commanded displacement','Actual displacement',...
    'Location','best');

grid on;
hold off;

%% 11. FIGURE 4: ALL ACTUATOR RESPONSES

fig4 = figure('Name','Stage8_6_Actuator_Responses');

for j = 1:number_of_cases

    subplot(2,2,j);

    plot(time,command_nm(1,:),...
        'k--','LineWidth',1.5);

    hold on;

    plot(time,actual_commands_nm(1,:,j),...
        'LineWidth',1.5);

    xlabel('Time (s)');

    ylabel('Displacement (nm)');

    title(sprintf('Response time = %g s',tau_values(j)));

    legend('Command','Actual','Location','best');

    grid on;
    hold off;

end

%% 12. FIGURE 5: RESIDUAL OPD PROFILES

selected_times = [0 500 1000 1500];

fig5 = figure('Name','Stage8_6_Residual_OPD');

hold on;

for j = 1:length(selected_times)

    [~,idx] = min(abs(time-selected_times(j)));

    plot(r*1000,OPD_residual_nm(idx,:,end),...
        'LineWidth',1.8);

end

xlabel('Radial distance (mm)');

ylabel('Residual OPD (nm)');

title('Residual OPD for 20 Second Actuator Response');

legend('0 s','500 s','1000 s','1500 s',...
    'Location','best');

grid on;
hold off;

%% 13. FIGURE 6: RESPONSE TIME COMPARISON

fig6 = figure('Name','Stage8_6_Response_Time_Comparison');

plot(tau_values,RMS_after_nm(end,:),...
    '-o','LineWidth',2,'MarkerSize',8);

xlabel('Actuator response time constant (s)');

ylabel('Final residual RMS OPD (nm)');

title('Final Optical Correction vs Actuator Response Time');

grid on;

%% 14. SAVE ALL FIGURES

figureFolder = fullfile(pwd,'Stage8_6_Figures');

if ~exist(figureFolder,'dir')

    mkdir(figureFolder);

end

figureHandles = [fig1 fig2 fig3 fig4 fig5 fig6];

figureNames = {
    'Stage8_6_RMS_OPD'
    'Stage8_6_Correction_Percentage'
    'Stage8_6_Command_vs_Actual'
    'Stage8_6_Actuator_Responses'
    'Stage8_6_Residual_OPD'
    'Stage8_6_Response_Time_Comparison'
};

for i = 1:length(figureHandles)

    savefig(figureHandles(i),...
        fullfile(figureFolder,...
        [figureNames{i},'.fig']));

    exportgraphics(figureHandles(i),...
        fullfile(figureFolder,...
        [figureNames{i},'.png']),...
        'Resolution',300);

    fprintf('Saved figure: %s\n',figureNames{i});

end

%% 15. SAVE STAGE 8.6 RESULTS

save('photothermal_stage8_6_results.mat',...
    'time',...
    'tau_values',...
    'command_nm',...
    'actual_commands_nm',...
    'mirror_surface_nm',...
    'OPD_residual_nm',...
    'RMS_before_nm',...
    'RMS_after_nm',...
    'correction_percentage',...
    'maximum_actual_command_nm',...
    'stroke_limit_nm',...
    'r','area','weights');

fprintf('\nStage 8.6 results saved successfully.\n');

fprintf('========================================\n');
