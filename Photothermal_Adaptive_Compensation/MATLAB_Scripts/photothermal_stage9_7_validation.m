
%% ================================================================
% STAGE 9.7: INDEPENDENT VALIDATION
%
% Project:
% Photothermal Distortion Modelling and Adaptive Compensation
% in Precision Optical Components
%
% PURPOSE:
% Independently validate the results obtained in:
% Stage 9.5 - Simulink thermal OPD analysis
% Stage 9.6 - Dynamic adaptive compensation
%
% VALIDATION TESTS:
% 1. Thermal OPD consistency
% 2. Independent reconstruction of compensated OPD
% 3. Area-weighted RMS OPD verification
% 4. Actuator stroke constraint
% 5. Actuator slew-rate constraint
% 6. Optimisation convergence and KKT residual
% 7. Influence matrix consistency with Stage 8.13
%
% OUTPUT:
% - Validation report
% - Validation MAT file
% - Five figures in FIG and 300-DPI PNG formats
%
% ================================================================

clc;
close all;

fprintf('\n');
fprintf('====================================================\n');
fprintf('       STAGE 9.7: INDEPENDENT VALIDATION\n');
fprintf('====================================================\n\n');

%% 1. CREATE OUTPUT FOLDER

figure_folder = fullfile('Figures','Stage9_7');

if ~exist(figure_folder,'dir')
    mkdir(figure_folder);
end

%% 2. LOAD PREVIOUS STAGE RESULTS

file95 = 'photothermal_stage9_5_results.mat';
file96 = 'photothermal_stage9_6_results.mat';
file813 = 'photothermal_stage8_13_results.mat';

assert(isfile(file95), ...
    'Stage 9.5 results file is missing.');

assert(isfile(file96), ...
    'Stage 9.6 results file is missing.');

assert(isfile(file813), ...
    'Stage 8.13 results file is missing.');

S95 = load(file95);
S96 = load(file96);
S813 = load(file813);

fprintf('All three result files loaded successfully.\n');

%% 3. EXTRACT REQUIRED VARIABLES

% Stage 9.5
time95 = S95.time(:);
OPD95 = S95.OPD_nm;

% Stage 9.6
time = S96.time(:);
OPD_thermal = S96.OPD_thermal_nm;
OPD_residual_saved = S96.residual_OPD_nm;

H = S96.H;
command_history = S96.command_history;

area = S96.area(:);

KKT_residual = S96.KKT_residual(:);
optimisation_converged = S96.optimisation_converged(:);

stroke_limit = S96.stroke_limit_nm;
slew_limit = S96.slew_rate_limit;

% Stage 8.13
H_813 = S813.H;

%% 4. CHECK DATA DIMENSIONS

[Ntime,Nradial] = size(OPD_thermal);

Nactuator = size(H,2);

fprintf('\n========== MODEL DIMENSIONS ==========\n');

fprintf('Time samples = %d\n',Ntime);
fprintf('Radial cells = %d\n',Nradial);
fprintf('Actuators = %d\n',Nactuator);

assert(size(OPD95,1)==Ntime && size(OPD95,2)==Nradial, ...
    'Stage 9.5 and Stage 9.6 OPD dimensions do not match.');

assert(size(command_history,1)==Nactuator && ...
    size(command_history,2)==Ntime, ...
    'Actuator command dimensions are incorrect.');

assert(length(area)==Nradial, ...
    'Area vector dimensions are incorrect.');

assert(length(time)==Ntime, ...
    'Time vector dimensions are incorrect.');

assert(all(diff(time)>0), ...
    'Time vector must be strictly increasing.');

%% 5. CALCULATE AREA WEIGHTS

weights = area/sum(area);

%% 6. TEST 1: THERMAL OPD CONSISTENCY

fprintf('\n========== TEST 1: THERMAL OPD ==========\n');

thermal_OPD_difference = OPD_thermal - OPD95;

maximum_thermal_OPD_difference = ...
    max(abs(thermal_OPD_difference),[],'all');

thermal_OPD_tolerance = 1e-8;

thermal_OPD_pass = ...
    maximum_thermal_OPD_difference < thermal_OPD_tolerance;

fprintf('Maximum thermal OPD difference = %.12g nm\n', ...
    maximum_thermal_OPD_difference);

fprintf('Thermal OPD consistency: %s\n', ...
    pass_text(thermal_OPD_pass));

%% 7. TEST 2: INDEPENDENT COMPENSATED OPD RECONSTRUCTION

fprintf('\n========== TEST 2: OPD RECONSTRUCTION ==========\n');

% Mirror OPD contribution:
%
% OPD_mirror = H*u
%
% Total residual:
%
% OPD_residual = OPD_thermal + H*u

mirror_correction = H*command_history;

mirror_correction = mirror_correction.';

OPD_residual_reconstructed = ...
    OPD_thermal + mirror_correction;

reconstruction_error = ...
    OPD_residual_reconstructed - OPD_residual_saved;

maximum_reconstruction_error = ...
    max(abs(reconstruction_error),[],'all');

reconstruction_tolerance = 2e-3;

reconstruction_pass = ...
    maximum_reconstruction_error < reconstruction_tolerance;

fprintf('Maximum reconstruction error = %.12g nm\n', ...
    maximum_reconstruction_error);

fprintf('Independent OPD reconstruction: %s\n', ...
    pass_text(reconstruction_pass));

%% 8. TEST 3: INDEPENDENT RMS OPD CALCULATION

fprintf('\n========== TEST 3: RMS OPD ==========\n');

thermal_RMS_recalculated = sqrt( ...
    sum((OPD_thermal.^2).*weights.',2));

compensated_RMS_recalculated = sqrt( ...
    sum((OPD_residual_reconstructed.^2).*weights.',2));

thermal_RMS_difference = ...
    thermal_RMS_recalculated - S96.thermal_RMS_nm(:);

compensated_RMS_difference = ...
    compensated_RMS_recalculated - S96.compensated_RMS_nm(:);

maximum_thermal_RMS_error = ...
    max(abs(thermal_RMS_difference));

maximum_compensated_RMS_error = ...
    max(abs(compensated_RMS_difference));

RMS_tolerance = 1e-5;

RMS_pass = ...
    maximum_thermal_RMS_error < RMS_tolerance && ...
    maximum_compensated_RMS_error < RMS_tolerance;

fprintf('Final thermal RMS OPD = %.9f nm\n', ...
    thermal_RMS_recalculated(end));

fprintf('Final compensated RMS OPD = %.9f nm\n', ...
    compensated_RMS_recalculated(end));

fprintf('Maximum thermal RMS calculation error = %.12g nm\n', ...
    maximum_thermal_RMS_error);

fprintf('Maximum compensated RMS calculation error = %.12g nm\n', ...
    maximum_compensated_RMS_error);

fprintf('Independent RMS calculation: %s\n', ...
    pass_text(RMS_pass));

%% 9. TEST 4: ACTUATOR STROKE CONSTRAINT

fprintf('\n========== TEST 4: ACTUATOR STROKE ==========\n');

maximum_actuator_command = ...
    max(abs(command_history),[],'all');

stroke_excess = maximum_actuator_command - stroke_limit;

stroke_tolerance = 1e-8;

stroke_pass = ...
    maximum_actuator_command <= stroke_limit + stroke_tolerance;

fprintf('Stroke limit = %.6f nm\n',stroke_limit);

fprintf('Maximum actuator command = %.6f nm\n', ...
    maximum_actuator_command);

fprintf('Stroke excess = %.12g nm\n',max(0,stroke_excess));

fprintf('Stroke constraint: %s\n', ...
    pass_text(stroke_pass));

%% 10. TEST 5: ACTUATOR SLEW-RATE CONSTRAINT

fprintf('\n========== TEST 5: SLEW RATE ==========\n');

% IMPORTANT:
% Simulink uses a variable-step solver.
% Therefore, use the actual time difference between samples.

dt = diff(time).';

command_difference = diff(command_history,1,2);

slew_history_recalculated = ...
    abs(command_difference)./dt;

maximum_slew_rate = ...
    max(slew_history_recalculated,[],'all');

slew_tolerance = 1e-8;

slew_pass = ...
    maximum_slew_rate <= slew_limit + slew_tolerance;

fprintf('Slew-rate limit = %.6f nm/s\n',slew_limit);

fprintf('Maximum recalculated slew rate = %.6f nm/s\n', ...
    maximum_slew_rate);

fprintf('Slew-rate constraint: %s\n', ...
    pass_text(slew_pass));

%% 11. TEST 6: OPTIMISATION CONVERGENCE

fprintf('\n========== TEST 6: OPTIMISATION ==========\n');

converged_samples = sum(optimisation_converged);

converged_percent = ...
    100*converged_samples/Ntime;

maximum_KKT_residual = max(abs(KKT_residual));

KKT_tolerance = 1e-7;

convergence_pass = ...
    all(optimisation_converged) && ...
    maximum_KKT_residual < KKT_tolerance;

fprintf('Converged samples = %d / %d\n', ...
    converged_samples,Ntime);

fprintf('Convergence percentage = %.4f %%\n', ...
    converged_percent);

fprintf('Maximum KKT residual = %.12g\n', ...
    maximum_KKT_residual);

fprintf('Optimisation convergence: %s\n', ...
    pass_text(convergence_pass));

%% 12. TEST 7: INFLUENCE MATRIX CONSISTENCY

fprintf('\n========== TEST 7: INFLUENCE MATRIX ==========\n');

assert(isequal(size(H),size(H_813)), ...
    'Influence matrix dimensions differ from Stage 8.13.');

influence_matrix_difference = H-H_813;

maximum_H_difference = ...
    max(abs(influence_matrix_difference),[],'all');

H_tolerance = 1e-12;

influence_matrix_pass = ...
    maximum_H_difference < H_tolerance;

fprintf('Influence matrix dimensions = %d x %d\n', ...
    size(H,1),size(H,2));

fprintf('Maximum influence matrix difference = %.12g\n', ...
    maximum_H_difference);

fprintf('Influence matrix consistency: %s\n', ...
    pass_text(influence_matrix_pass));

%% 13. FINAL PERFORMANCE

fprintf('\n========== FINAL PERFORMANCE ==========\n');

initial_thermal_RMS = thermal_RMS_recalculated(1);

final_thermal_RMS = thermal_RMS_recalculated(end);

final_compensated_RMS = ...
    compensated_RMS_recalculated(end);

maximum_compensated_RMS = ...
    max(compensated_RMS_recalculated);

if final_thermal_RMS > 0
    correction_percentage = ...
        100*(1-final_compensated_RMS/final_thermal_RMS);
else
    correction_percentage = NaN;
end

fprintf('Initial thermal RMS OPD = %.6f nm\n', ...
    initial_thermal_RMS);

fprintf('Final thermal RMS OPD = %.6f nm\n', ...
    final_thermal_RMS);

fprintf('Final compensated RMS OPD = %.6f nm\n', ...
    final_compensated_RMS);

fprintf('Maximum compensated RMS OPD = %.6f nm\n', ...
    maximum_compensated_RMS);

fprintf('Correction percentage = %.4f %%\n', ...
    correction_percentage);

%% 14. OVERALL VALIDATION

validation_names = {
    'Thermal OPD consistency'
    'Independent OPD reconstruction'
    'Independent RMS calculation'
    'Actuator stroke constraint'
    'Actuator slew-rate constraint'
    'Optimisation convergence'
    'Influence matrix consistency'
    };

validation_results = [
    thermal_OPD_pass
    reconstruction_pass
    RMS_pass
    stroke_pass
    slew_pass
    convergence_pass
    influence_matrix_pass
    ];

validation_table = table( ...
    validation_names, ...
    validation_results, ...
    'VariableNames',{'Validation_Test','Passed'});

fprintf('\n========== VALIDATION SUMMARY ==========\n');

disp(validation_table);

overall_validation_pass = all(validation_results);

if overall_validation_pass
    fprintf('\nALL VALIDATION TESTS PASSED.\n');
else
    fprintf('\nWARNING: ONE OR MORE VALIDATION TESTS FAILED.\n');
end

%% 15. FIGURE 1: THERMAL AND COMPENSATED RMS OPD

fig1 = figure('Name','Stage 9.7 - RMS OPD Validation');

plot(time,thermal_RMS_recalculated, ...
    'LineWidth',1.8);

hold on;

plot(time,compensated_RMS_recalculated, ...
    'LineWidth',1.8);

grid on;

xlabel('Time (s)');
ylabel('Area-weighted RMS OPD (nm)');

title('Thermal and Compensated RMS OPD');

legend('Thermal OPD','Compensated OPD', ...
    'Location','best');

saveas(fig1,fullfile(figure_folder, ...
    'Stage9_7_RMS_OPD_Validation.fig'));

exportgraphics(fig1,fullfile(figure_folder, ...
    'Stage9_7_RMS_OPD_Validation.png'), ...
    'Resolution',300);

%% 16. FIGURE 2: ACTUATOR STROKE

fig2 = figure('Name','Stage 9.7 - Actuator Stroke');

plot(time,command_history.','LineWidth',1.1);

hold on;

yline(stroke_limit,'--');
yline(-stroke_limit,'--');

grid on;

xlabel('Time (s)');
ylabel('Actuator displacement (nm)');

title('Individual Actuator Stroke');

saveas(fig2,fullfile(figure_folder, ...
    'Stage9_7_Actuator_Stroke.fig'));

exportgraphics(fig2,fullfile(figure_folder, ...
    'Stage9_7_Actuator_Stroke.png'), ...
    'Resolution',300);

%% 17. FIGURE 3: ACTUATOR SLEW RATE

fig3 = figure('Name','Stage 9.7 - Actuator Slew Rate');

plot(time(2:end),slew_history_recalculated.', ...
    'LineWidth',1.1);

hold on;

yline(slew_limit,'--');

grid on;

xlabel('Time (s)');
ylabel('Absolute slew rate (nm/s)');

title('Individual Actuator Slew Rates');

saveas(fig3,fullfile(figure_folder, ...
    'Stage9_7_Actuator_Slew_Rate.fig'));

exportgraphics(fig3,fullfile(figure_folder, ...
    'Stage9_7_Actuator_Slew_Rate.png'), ...
    'Resolution',300);

%% 18. FIGURE 4: FINAL THERMAL AND COMPENSATED OPD

fig4 = figure('Name','Stage 9.7 - Final OPD Profiles');

plot(S96.r*1000,OPD_thermal(end,:), ...
    'LineWidth',1.8);

hold on;

plot(S96.r*1000,OPD_residual_reconstructed(end,:), ...
    'LineWidth',1.8);

grid on;

xlabel('Radial position (mm)');
ylabel('Piston-removed OPD (nm)');

title('Final Thermal and Compensated OPD Profiles');

legend('Thermal OPD','Compensated OPD', ...
    'Location','best');

saveas(fig4,fullfile(figure_folder, ...
    'Stage9_7_Final_OPD_Profiles.fig'));

exportgraphics(fig4,fullfile(figure_folder, ...
    'Stage9_7_Final_OPD_Profiles.png'), ...
    'Resolution',300);

%% 19. FIGURE 5: INDEPENDENT RECONSTRUCTION ERROR

fig5 = figure('Name','Stage 9.7 - Reconstruction Error');

plot(time,max(abs(reconstruction_error),[],2), ...
    'LineWidth',1.8);

grid on;

xlabel('Time (s)');
ylabel('Maximum absolute OPD error (nm)');

title('Independent OPD Reconstruction Error');

saveas(fig5,fullfile(figure_folder, ...
    'Stage9_7_Reconstruction_Error.fig'));

exportgraphics(fig5,fullfile(figure_folder, ...
    'Stage9_7_Reconstruction_Error.png'), ...
    'Resolution',300);

%% 20. SAVE VALIDATION RESULTS

save('photothermal_stage9_7_results.mat', ...
    'validation_table', ...
    'validation_results', ...
    'overall_validation_pass', ...
    'thermal_RMS_recalculated', ...
    'compensated_RMS_recalculated', ...
    'OPD_residual_reconstructed', ...
    'reconstruction_error', ...
    'maximum_reconstruction_error', ...
    'maximum_thermal_OPD_difference', ...
    'maximum_thermal_RMS_error', ...
    'maximum_compensated_RMS_error', ...
    'maximum_actuator_command', ...
    'maximum_slew_rate', ...
    'maximum_KKT_residual', ...
    'maximum_H_difference', ...
    'correction_percentage', ...
    'time', ...
    'slew_history_recalculated');

%% 21. FINAL REPORT

fprintf('\n');
fprintf('====================================================\n');
fprintf('           STAGE 9.7 COMPLETED\n');
fprintf('====================================================\n');

fprintf('Overall validation: %s\n', ...
    pass_text(overall_validation_pass));

fprintf('\nResults saved to:\n');
fprintf('photothermal_stage9_7_results.mat\n');

fprintf('\nFigures saved in:\n');
fprintf('%s\n',figure_folder);

fprintf('\nAll figures saved as editable FIG and 300-DPI PNG.\n');

fprintf('\n====================================================\n');

%% LOCAL FUNCTION

function output = pass_text(condition)

    if condition
        output = 'PASS';
    else
        output = 'FAIL';
    end

end
