
clc;
clear;
close all;

%% =========================================================
% STAGE 8.4
% DEFORMABLE MIRROR WITH ACTUATOR STROKE LIMITS
% Corrected numerical scaling: all optimisation in nm
% ==========================================================

fprintf('\n========================================\n');
fprintf(' STAGE 8.4: ACTUATOR STROKE LIMITS\n');
fprintf('========================================\n');

%% 1. LOAD PREVIOUS RESULTS

load('photothermal_stage7_results.mat');
OPD_before_nm = OPD_corrected(end,:).' * 1e9;

load('photothermal_stage8_2_results.mat');

fprintf('\nPrevious stage results loaded successfully.\n');

%% 2. CHECK OPTIMIZATION TOOLBOX

if exist('lsqlin','file') ~= 2
    error('Optimization Toolbox with lsqlin is required.');
end

%% 3. PREPARE ARRAYS

r = r(:);
area = area(:);

[N,M] = size(F);

if length(OPD_before_nm) ~= N || length(area) ~= N
    error('Input dimensions do not match.');
end

% Normalised radial area weights
weights = area/sum(area);

sqrt_weights = sqrt(weights);

% Weighted least-squares system in nanometres
C = (2*F).*sqrt_weights;

d = -OPD_before_nm.*sqrt_weights;

%% 4. ORIGINAL RMS OPD

RMS_before_nm = sqrt( ...
    sum(weights.*OPD_before_nm.^2));

fprintf('\nOriginal RMS OPD = %.4f nm\n',...
    RMS_before_nm);

%% 5. STROKE LIMITS

stroke_limits_nm = [25 50 75 100];

number_of_cases = length(stroke_limits_nm);

all_commands_nm = zeros(M,number_of_cases);

all_mirror_shapes_nm = zeros(N,number_of_cases);

all_residual_OPD_nm = zeros(N,number_of_cases);

RMS_after_nm = zeros(number_of_cases,1);

correction_percentage = zeros(number_of_cases,1);

maximum_command_nm = zeros(number_of_cases,1);

exit_flags = zeros(number_of_cases,1);

options = optimoptions('lsqlin',...
    'Display','off',...
    'OptimalityTolerance',1e-10,...
    'StepTolerance',1e-12);

%% 6. BOUNDED LEAST-SQUARES OPTIMIZATION

fprintf('\n========== STROKE LIMIT RESULTS ==========\n');

for j = 1:number_of_cases

    stroke = stroke_limits_nm(j);

    lower_bound = -stroke*ones(M,1);
    upper_bound =  stroke*ones(M,1);

    [commands,~,~,exitflag] = lsqlin( ...
        C,d,[],[],[],[],...
        lower_bound,upper_bound,[],options);

    if exitflag <= 0
        warning('Optimization did not converge for %g nm.',stroke);
    end

    mirror_shape = F*commands;

    residual_OPD = OPD_before_nm + 2*mirror_shape;

    rms_value = sqrt( ...
        sum(weights.*residual_OPD.^2));

    correction = ...
        (1-rms_value/RMS_before_nm)*100;

    all_commands_nm(:,j) = commands;

    all_mirror_shapes_nm(:,j) = mirror_shape;

    all_residual_OPD_nm(:,j) = residual_OPD;

    RMS_after_nm(j) = rms_value;

    correction_percentage(j) = correction;

    maximum_command_nm(j) = max(abs(commands));

    exit_flags(j) = exitflag;

    fprintf('\nStroke limit = +/- %.1f nm\n',stroke);

    fprintf('Corrected RMS OPD = %.6f nm\n',rms_value);

    fprintf('Correction = %.4f %%\n',correction);

    fprintf('Maximum actuator command = %.4f nm\n',...
        maximum_command_nm(j));

    fprintf('Exit flag = %d\n',exitflag);

    fprintf('Actuator commands (nm):\n');

    disp(commands.');

end

%% 7. UNCONSTRAINED REFERENCE

% Recalculate unconstrained solution using the same
% correctly scaled system.

unconstrained_commands_nm = C\d;

unconstrained_residual_nm = ...
    OPD_before_nm + 2*F*unconstrained_commands_nm;

unconstrained_RMS_nm = sqrt( ...
    sum(weights.*unconstrained_residual_nm.^2));

fprintf('\n========== UNCONSTRAINED REFERENCE ==========\n');

fprintf('Unconstrained RMS OPD = %.6f nm\n',...
    unconstrained_RMS_nm);

fprintf('Maximum actuator command = %.4f nm\n',...
    max(abs(unconstrained_commands_nm)));

%% 8. COMPARISON TABLE

fprintf('\n========== FINAL COMPARISON ==========\n');

fprintf('Stroke(nm)   RMS OPD(nm)   Correction(%%)\n');

for j = 1:number_of_cases

    fprintf('%8.1f   %11.6f   %12.4f\n',...
        stroke_limits_nm(j),...
        RMS_after_nm(j),...
        correction_percentage(j));

end

%% 9. PLOT RMS OPD VS STROKE

fig1 = figure('Name','Stage8_4_RMS_vs_Stroke');

plot(stroke_limits_nm,RMS_after_nm,...
    '-o','LineWidth',2,'MarkerSize',8);

hold on;

yline(RMS_before_nm,'--','Uncorrected OPD');

yline(unconstrained_RMS_nm,':','Unconstrained optimum');

xlabel('Maximum actuator stroke (nm)');
ylabel('Residual RMS OPD (nm)');

title('Effect of Actuator Stroke Limit on Correction');

grid on;
hold off;

%% 10. PLOT CORRECTION PERCENTAGE

fig2 = figure('Name','Stage8_4_Correction_Percentage');

plot(stroke_limits_nm,correction_percentage,...
    '-s','LineWidth',2,'MarkerSize',8);

xlabel('Maximum actuator stroke (nm)');
ylabel('Correction achieved (%)');

title('Compensation Performance vs Actuator Stroke');

grid on;

%% 11. PLOT RESIDUAL OPD

fig3 = figure('Name','Stage8_4_Residual_OPD');

plot(r*1000,OPD_before_nm,...
    'k--','LineWidth',2);

hold on;

for j = 1:number_of_cases

    plot(r*1000,all_residual_OPD_nm(:,j),...
        'LineWidth',1.5);

end

xlabel('Radial distance (mm)');
ylabel('Piston-removed OPD (nm)');

title('Residual OPD Under Different Stroke Limits');

legend('Before compensation',...
    '+/- 25 nm','+/- 50 nm',...
    '+/- 75 nm','+/- 100 nm',...
    'Location','best');

grid on;
hold off;

%% 12. PLOT ACTUATOR COMMANDS

fig4 = figure('Name','Stage8_4_Actuator_Commands');

bar(1:M,all_commands_nm);

xlabel('Actuator number');
ylabel('Actuator command (nm)');

title('Actuator Commands Under Different Stroke Limits');

legend('+/- 25 nm','+/- 50 nm',...
    '+/- 75 nm','+/- 100 nm',...
    'Location','best');

grid on;

%% 13. SAVE FIGURES

figureFolder = fullfile(pwd,'Stage8_4_Figures');

if ~exist(figureFolder,'dir')
    mkdir(figureFolder);
end

figureHandles = [fig1 fig2 fig3 fig4];

figureNames = {
    'Stage8_4_RMS_vs_Stroke'
    'Stage8_4_Correction_Percentage'
    'Stage8_4_Residual_OPD'
    'Stage8_4_Actuator_Commands'
};

for i = 1:length(figureHandles)

    savefig(figureHandles(i),...
        fullfile(figureFolder,[figureNames{i},'.fig']));

    exportgraphics(figureHandles(i),...
        fullfile(figureFolder,[figureNames{i},'.png']),...
        'Resolution',300);

    fprintf('Saved figure: %s\n',figureNames{i});

end

%% 14. SAVE DATA

save('photothermal_stage8_4_results.mat',...
    'stroke_limits_nm',...
    'all_commands_nm',...
    'all_mirror_shapes_nm',...
    'all_residual_OPD_nm',...
    'RMS_before_nm',...
    'RMS_after_nm',...
    'correction_percentage',...
    'maximum_command_nm',...
    'unconstrained_commands_nm',...
    'unconstrained_RMS_nm',...
    'exit_flags',...
    'r','area','weights');

fprintf('\nStage 8.4 corrected results saved successfully.\n');

fprintf('========================================\n');
