
clc;
clear;
close all;

%% =========================================================
%  STAGE 8.2
%  DEFORMABLE MIRROR ACTUATOR INFLUENCE FUNCTIONS
%  =========================================================

fprintf('\n========================================\n');
fprintf(' STAGE 8.2: DEFORMABLE MIRROR MODEL\n');
fprintf('========================================\n');

%% 1. LOAD STAGE 7 RESULTS

load('photothermal_stage7_results.mat');

fprintf('\nStage 7 thermal results loaded successfully.\n');

% Use final thermal OPD profile for reference
OPD_final = OPD_corrected(end,:);

%% 2. DEFINE DEFORMABLE MIRROR PARAMETERS

R = 0.025;                  % Mirror radius (m)

M = 9;                      % Number of radial actuators

% Radial actuator positions
actuator_positions = linspace(0,R,M);

% Distance between neighbouring actuators
actuator_spacing = R/(M-1);

% Gaussian influence width
influence_width = actuator_spacing;

fprintf('\n========== MIRROR PARAMETERS ==========\n');

fprintf('Mirror radius = %.2f mm\n',R*1000);

fprintf('Number of actuators = %d\n',M);

fprintf('Actuator spacing = %.3f mm\n',...
    actuator_spacing*1000);

fprintf('Influence width = %.3f mm\n',...
    influence_width*1000);

%% 3. CONSTRUCT ACTUATOR INFLUENCE FUNCTIONS

% Convert radial coordinate into a column vector
r = r(:);

N = length(r);

% Influence matrix
% Rows represent radial points
% Columns represent individual actuators

F = zeros(N,M);

for j = 1:M

    rj = actuator_positions(j);

    F(:,j) = exp( ...
        -(r-rj).^2/(2*influence_width^2));

end

fprintf('\nInfluence matrix created.\n');

fprintf('Matrix dimensions = %d x %d\n',...
    size(F,1),size(F,2));

%% 4. DISPLAY ACTUATOR POSITIONS

fprintf('\n========== ACTUATOR LOCATIONS ==========\n');

for j = 1:M

    fprintf('Actuator %d: %.3f mm\n',...
        j,actuator_positions(j)*1000);

end

%% 5. PLOT INDIVIDUAL INFLUENCE FUNCTIONS

fig1 = figure('Name',...
    'Stage8_2_Individual_Influence_Functions');

hold on;

for j = 1:M

    plot(r*1000,F(:,j),'LineWidth',1.5);

end

xlabel('Radial distance (mm)');

ylabel('Normalised influence');

title('Deformable Mirror Actuator Influence Functions');

legendStrings = cell(M,1);

for j = 1:M

    legendStrings{j} = sprintf(...
        'Actuator %d',j);

end

legend(legendStrings,'Location','eastoutside');

grid on;

xlim([0 R*1000]);

ylim([0 1.05]);

hold off;

%% 6. VISUALISE THE COMPLETE INFLUENCE MATRIX

fig2 = figure('Name',...
    'Stage8_2_Influence_Matrix');

imagesc(r*1000,1:M,F');

set(gca,'YDir','normal');

xlabel('Radial distance (mm)');

ylabel('Actuator number');

title('Deformable Mirror Influence Matrix');

colorbar;

colormap parula;

%% 7. CHECK MATRIX RANK AND CONDITION

matrix_rank = rank(F);

matrix_condition = cond(F);

fprintf('\n========== MATRIX CHECK ==========\n');

fprintf('Matrix rank = %d\n',matrix_rank);

fprintf('Number of actuators = %d\n',M);

fprintf('Condition number = %.4f\n',...
    matrix_condition);

%% 8. SAVE FIGURES

figureFolder = fullfile(pwd,...
    'Stage8_2_Figures');

if ~exist(figureFolder,'dir')

    mkdir(figureFolder);

end

figureHandles = [fig1 fig2];

figureNames = {
    'Stage8_2_Individual_Influence_Functions'
    'Stage8_2_Influence_Matrix'
};

for i = 1:length(figureHandles)

    savefig(figureHandles(i),...
        fullfile(figureFolder,...
        [figureNames{i},'.fig']));

    exportgraphics(figureHandles(i),...
        fullfile(figureFolder,...
        [figureNames{i},'.png']),...
        'Resolution',300);

    fprintf('Saved figure: %s\n',...
        figureNames{i});

end

%% 9. SAVE STAGE 8.2 DATA

save('photothermal_stage8_2_results.mat',...
    'F',...
    'r',...
    'actuator_positions',...
    'actuator_spacing',...
    'influence_width',...
    'OPD_final',...
    'matrix_rank',...
    'matrix_condition');

fprintf('\nStage 8.2 results saved successfully.\n');

fprintf('========================================\n');
