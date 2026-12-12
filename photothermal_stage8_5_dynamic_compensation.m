
clc;
clear;
close all;

%% =========================================================
% STAGE 8.5
% DYNAMIC DEFORMABLE MIRROR COMPENSATION
% Ideal instantaneous actuator response
% ==========================================================

fprintf('\n========================================\n');
fprintf(' STAGE 8.5: DYNAMIC COMPENSATION\n');
fprintf('========================================\n');

%% 1. LOAD STAGE 7 THERMAL AND OPTICAL RESULTS

load('photothermal_stage7_results.mat');

% Time-dependent piston-removed OPD
OPD_window_nm = OPD_corrected * 1e9;

time = t_all(:);

fprintf('\nStage 7 results loaded successfully.\n');

%% 2. LOAD DEFORMABLE MIRROR MODEL

load('photothermal_stage8_2_results.mat');

fprintf('Deformable mirror model loaded successfully.\n');

%% 3. DEFINE MODEL PARAMETERS

r = r(:);
area = area(:);

[N,M] = size(F);

number_of_times = length(time);

% Check dimensions
if size(OPD_window_nm,1) ~= number_of_times
    error('Time dimension mismatch in Stage 7 results.');
end

if size(OPD_window_nm,2) ~= N
    error('Radial dimension mismatch between OPD and mirror model.');
end

if length(area) ~= N
    error('Area vector dimension mismatch.');
end

% Stroke limit selected from Stage 8.4
stroke_limit_nm = 75;

fprintf('\n========== MODEL PARAMETERS ==========\n');

fprintf('Number of radial points = %d\n',N);

fprintf('Number of actuators = %d\n',M);

fprintf('Number of time steps = %d\n',number_of_times);

fprintf('Simulation duration = %.1f seconds\n',...
    time(end)-time(1));

fprintf('Actuator stroke limit = +/- %.1f nm\n',...
    stroke_limit_nm);

%% 4. NORMALISE AREA WEIGHTS

weights = area/sum(area);

sqrt_weights = sqrt(weights);

%% 5. CONSTRUCT OPTIMIZATION MATRIX

% The reflected optical path change is twice
% the deformable mirror surface displacement.

C = (2*F).*sqrt_weights;

lower_bound = -stroke_limit_nm*ones(M,1);

upper_bound = stroke_limit_nm*ones(M,1);

options = optimoptions('lsqlin',...
    'Display','off',...
    'OptimalityTolerance',1e-10,...
    'StepTolerance',1e-12);

%% 6. PREALLOCATE RESULTS

actuator_commands_nm = zeros(M,number_of_times);

mirror_surface_nm = zeros(number_of_times,N);

OPD_residual_nm = zeros(number_of_times,N);

RMS_before_nm = zeros(number_of_times,1);

RMS_after_nm = zeros(number_of_times,1);

correction_percentage = zeros(number_of_times,1);

exit_flags = zeros(number_of_times,1);

%% 7. DYNAMIC COMPENSATION LOOP

fprintf('\nCalculating actuator commands at each time step...\n');

for k = 1:number_of_times

    % Current thermal OPD profile
    current_OPD = OPD_window_nm(k,:).';

    % Original RMS OPD
    RMS_before_nm(k) = sqrt( ...
        sum(weights.*current_OPD.^2));

    % Weighted least-squares target
    d = -sqrt_weights.*current_OPD;

    % Calculate constrained actuator commands
    [commands,~,~,exitflag] = lsqlin( ...
        C,d,[],[],[],[],...
        lower_bound,upper_bound,[],options);

    % Mirror surface displacement
    mirror_shape = F*commands;

    % Residual optical path distortion
    residual = current_OPD + 2*mirror_shape;

    % Corrected RMS OPD
    RMS_after_nm(k) = sqrt( ...
        sum(weights.*residual.^2));

    % Correction percentage
    if RMS_before_nm(k) > 1e-12

        correction_percentage(k) = ...
            (1-RMS_after_nm(k)/RMS_before_nm(k))*100;

    else

        correction_percentage(k) = 0;

    end

    % Store results
    actuator_commands_nm(:,k) = commands;

    mirror_surface_nm(k,:) = mirror_shape.';

    OPD_residual_nm(k,:) = residual.';

    exit_flags(k) = exitflag;

end

fprintf('Dynamic compensation calculation completed.\n');

%% 8. DISPLAY FINAL RESULTS

fprintf('\n========== FINAL DYNAMIC RESULTS ==========\n');

fprintf('Final original RMS OPD = %.6f nm\n',...
    RMS_before_nm(end));

fprintf('Final corrected RMS OPD = %.6f nm\n',...
    RMS_after_nm(end));

fprintf('Final correction = %.4f %%\n',...
    correction_percentage(end));

fprintf('Maximum RMS OPD before compensation = %.6f nm\n',...
    max(RMS_before_nm));

fprintf('Maximum RMS OPD after compensation = %.6f nm\n',...
    max(RMS_after_nm));

fprintf('Maximum actuator command during simulation = %.6f nm\n',...
    max(abs(actuator_commands_nm(:))));

fprintf('Minimum optimization exit flag = %d\n',...
    min(exit_flags));

%% 9. PLOT RMS OPD BEFORE AND AFTER COMPENSATION

fig1 = figure('Name','Stage8_5_Dynamic_RMS_OPD');

plot(time,RMS_before_nm,...
    'LineWidth',2);

hold on;

plot(time,RMS_after_nm,...
    'LineWidth',2);

xlabel('Time (s)');

ylabel('RMS OPD (nm)');

title('Dynamic Optical Distortion Before and After Compensation');

legend('Before compensation','After compensation',...
    'Location','best');

grid on;

hold off;

%% 10. PLOT CORRECTION PERCENTAGE

fig2 = figure('Name','Stage8_5_Correction_Percentage');

plot(time,correction_percentage,...
    'LineWidth',2);

xlabel('Time (s)');

ylabel('Correction achieved (%)');

title('Dynamic Compensation Performance');

grid on;

ylim([-5 105]);

%% 11. PLOT ACTUATOR COMMANDS OVER TIME

fig3 = figure('Name','Stage8_5_Actuator_Commands');

plot(time,actuator_commands_nm.','LineWidth',1.3);

hold on;

yline(stroke_limit_nm,'--','Upper stroke limit');

yline(-stroke_limit_nm,'--','Lower stroke limit');

xlabel('Time (s)');

ylabel('Actuator command (nm)');

title('Dynamic Deformable Mirror Actuator Commands');

legendStrings = cell(M+2,1);

for j = 1:M

    legendStrings{j} = sprintf('Actuator %d',j);

end

legendStrings{M+1} = 'Upper limit';

legendStrings{M+2} = 'Lower limit';

legend(legendStrings,'Location','eastoutside');

grid on;

hold off;

%% 12. PLOT RESIDUAL OPD AT SELECTED TIMES

selected_times = [0 500 1000 1500];

fig4 = figure('Name','Stage8_5_Residual_OPD_Profiles');

hold on;

for j = 1:length(selected_times)

    [~,idx] = min(abs(time-selected_times(j)));

    plot(r*1000,OPD_window_nm(idx,:),...
        '--','LineWidth',1.5);

    plot(r*1000,OPD_residual_nm(idx,:),...
        'LineWidth',1.8);

end

xlabel('Radial distance (mm)');

ylabel('Piston-removed OPD (nm)');

title('Dynamic OPD Profiles Before and After Compensation');

legend( ...
    'Before 0 s','After 0 s',...
    'Before 500 s','After 500 s',...
    'Before 1000 s','After 1000 s',...
    'Before 1500 s','After 1500 s',...
    'Location','best');

grid on;

hold off;

%% 13. PLOT MIRROR SURFACE DISPLACEMENT AT SELECTED TIMES

fig5 = figure('Name','Stage8_5_Mirror_Surface_Profiles');

hold on;

for j = 1:length(selected_times)

    [~,idx] = min(abs(time-selected_times(j)));

    plot(r*1000,mirror_surface_nm(idx,:),...
        'LineWidth',1.8);

end

xlabel('Radial distance (mm)');

ylabel('Mirror surface displacement (nm)');

title('Required Mirror Surface Shape Over Time');

legend('0 s','500 s','1000 s','1500 s',...
    'Location','best');

grid on;

hold off;

%% 14. SAVE ALL FIGURES

figureFolder = fullfile(pwd,'Stage8_5_Figures');

if ~exist(figureFolder,'dir')

    mkdir(figureFolder);

end

figureHandles = [fig1 fig2 fig3 fig4 fig5];

figureNames = {
    'Stage8_5_Dynamic_RMS_OPD'
    'Stage8_5_Correction_Percentage'
    'Stage8_5_Actuator_Commands'
    'Stage8_5_Residual_OPD_Profiles'
    'Stage8_5_Mirror_Surface_Profiles'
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

%% 15. SAVE STAGE 8.5 RESULTS

save('photothermal_stage8_5_results.mat',...
    'time',...
    'actuator_commands_nm',...
    'mirror_surface_nm',...
    'OPD_window_nm',...
    'OPD_residual_nm',...
    'RMS_before_nm',...
    'RMS_after_nm',...
    'correction_percentage',...
    'stroke_limit_nm',...
    'exit_flags',...
    'r','area','weights');

fprintf('\nStage 8.5 results saved successfully.\n');

fprintf('========================================\n');
