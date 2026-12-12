
clc;
clear;
close all;

%% =========================================================
%  STAGE 8.3
%  OPTIMAL DEFORMABLE MIRROR COMPENSATION
%  =========================================================

fprintf('\n========================================\n');
fprintf(' STAGE 8.3: OPTIMAL OPD COMPENSATION\n');
fprintf('========================================\n');

%% 1. LOAD PREVIOUS RESULTS

load('photothermal_stage7_results.mat');

stage7_OPD = OPD_corrected(end,:);

load('photothermal_stage8_2_results.mat');

fprintf('\nStage 7 and Stage 8.2 results loaded.\n');

%% 2. PREPARE ARRAYS

r = r(:);
area = area(:);
OPD_before = stage7_OPD(:);

[N,M] = size(F);

if length(OPD_before) ~= N || length(area) ~= N
    error('Mismatch between OPD, area and influence matrix dimensions.');
end

%% 3. CALCULATE ORIGINAL RMS OPD

RMS_before = sqrt( ...
    sum(area.*OPD_before.^2)/sum(area));

fprintf('\n========== ORIGINAL DISTORTION ==========\n');

fprintf('Original RMS OPD = %.4f nm\n',...
    RMS_before*1e9);

%% 4. CONSTRUCT WEIGHTED LEAST-SQUARES SYSTEM

% Reflection doubles the optical path change
% produced by mirror surface displacement.

% Area weighting
sqrt_area = sqrt(area);

% Weighted system:
% A_matrix * actuator_commands = b_vector

A_matrix = bsxfun(@times,2*F,sqrt_area);

b_vector = -sqrt_area.*OPD_before;

%% 5. CALCULATE OPTIMAL ACTUATOR COMMANDS

actuator_commands = A_matrix\b_vector;

fprintf('\n========== ACTUATOR COMMANDS ==========\n');

for j = 1:M

    fprintf('Actuator %d = %+.6f nm\n',...
        j,actuator_commands(j)*1e9);

end

%% 6. CALCULATE MIRROR SURFACE DISPLACEMENT

mirror_displacement = F*actuator_commands;

%% 7. CALCULATE CORRECTED OPD

OPD_after = OPD_before + 2*mirror_displacement;

%% 8. CALCULATE CORRECTED RMS OPD

RMS_after = sqrt( ...
    sum(area.*OPD_after.^2)/sum(area));

correction_percentage = ...
    (1-RMS_after/RMS_before)*100;

fprintf('\n========== COMPENSATION RESULTS ==========\n');

fprintf('Original RMS OPD = %.4f nm\n',...
    RMS_before*1e9);

fprintf('Corrected RMS OPD = %.4f nm\n',...
    RMS_after*1e9);

fprintf('Correction achieved = %.4f %%\n',...
    correction_percentage);

fprintf('Maximum absolute actuator displacement = %.4f nm\n',...
    max(abs(actuator_commands))*1e9);

fprintf('Maximum absolute mirror surface displacement = %.4f nm\n',...
    max(abs(mirror_displacement))*1e9);

fprintf('Mirror surface peak-to-peak displacement = %.4f nm\n',...
    (max(mirror_displacement)-min(mirror_displacement))*1e9);

%% 9. CALCULATE CONDITION NUMBER OF WEIGHTED SYSTEM

weighted_condition = cond(A_matrix);

fprintf('\nWeighted system condition number = %.4f\n',...
    weighted_condition);

%% 10. PLOT ORIGINAL AND CORRECTED OPD

fig1 = figure('Name','Stage8_3_OPD_Comparison');

plot(r*1000,OPD_before*1e9,...
    'LineWidth',2);

hold on;

plot(r*1000,OPD_after*1e9,...
    'LineWidth',2);

xlabel('Radial distance (mm)');
ylabel('Piston-removed OPD (nm)');

title('Original and Corrected Optical Path Distortion');

legend('Before compensation','After compensation',...
    'Location','best');

grid on;

hold off;

%% 11. PLOT ACTUATOR COMMANDS

fig2 = figure('Name','Stage8_3_Actuator_Commands');

bar(1:M,actuator_commands*1e9);

xlabel('Actuator number');
ylabel('Surface displacement command (nm)');

title('Optimal Deformable Mirror Actuator Commands');

grid on;

%% 12. PLOT MIRROR SURFACE DISPLACEMENT

fig3 = figure('Name','Stage8_3_Mirror_Surface');

plot(r*1000,mirror_displacement*1e9,...
    'LineWidth',2);

xlabel('Radial distance (mm)');
ylabel('Mirror surface displacement (nm)');

title('Optimised Deformable Mirror Surface Shape');

grid on;

%% 13. SAVE FIGURES

figureFolder = fullfile(pwd,'Stage8_3_Figures');

if ~exist(figureFolder,'dir')
    mkdir(figureFolder);
end

figureHandles = [fig1 fig2 fig3];

figureNames = {
    'Stage8_3_OPD_Comparison'
    'Stage8_3_Actuator_Commands'
    'Stage8_3_Mirror_Surface'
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

%% 14. SAVE STAGE 8.3 RESULTS

save('photothermal_stage8_3_results.mat',...
    'actuator_commands',...
    'mirror_displacement',...
    'OPD_before',...
    'OPD_after',...
    'RMS_before',...
    'RMS_after',...
    'correction_percentage',...
    'weighted_condition',...
    'r',...
    'area');

fprintf('\nStage 8.3 results saved successfully.\n');

fprintf('========================================\n');
