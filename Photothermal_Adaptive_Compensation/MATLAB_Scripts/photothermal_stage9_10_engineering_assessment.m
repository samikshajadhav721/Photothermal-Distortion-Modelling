
%% ================================================================
% STAGE 9.10: QUANTITATIVE ENGINEERING PERFORMANCE ASSESSMENT
%
% Project:
% Photothermal Distortion Modelling and Adaptive Compensation
% in Precision Optical Components
%
% PURPOSE:
% Quantitatively evaluate the engineering performance of:
% 1. Fixed compensation
% 2. Unconstrained adaptive compensation
% 3. Constrained adaptive compensation
%
% Uses existing Stage 9.9 results.
% No new thermal or Simulink simulation is performed.
%
% All figures are saved as:
% 1. Editable FIG files
% 2. High-resolution 300-DPI PNG files
%% ================================================================

clc;
close all;

fprintf('\n====================================================\n');
fprintf(' STAGE 9.10: ENGINEERING PERFORMANCE ASSESSMENT\n');
fprintf('====================================================\n');

%% ================================================================
% 1. LOAD STAGE 9.9 RESULTS
%% ================================================================

input_file = 'photothermal_stage9_9_results.mat';

if ~isfile(input_file)
    error('Stage 9.9 results file not found.');
end

load(input_file);

fprintf('\nStage 9.9 results loaded successfully.\n');

%% ================================================================
% 2. VERIFY INPUT DIMENSIONS
%% ================================================================

number_cases = numel(case_names);
number_controllers = numel(Controller_names);

if ~isequal(size(final_RMS_nm), ...
        [number_cases number_controllers])
    error('Unexpected dimensions in final_RMS_nm.');
end

if ~isequal(size(maximum_RMS_nm), ...
        [number_cases number_controllers])
    error('Unexpected dimensions in maximum_RMS_nm.');
end

if ~isequal(size(maximum_command_nm), ...
        [number_cases number_controllers])
    error('Unexpected dimensions in maximum_command_nm.');
end

if ~isequal(size(maximum_slew_nm_s), ...
        [number_cases number_controllers])
    error('Unexpected dimensions in maximum_slew_nm_s.');
end

if ~isequal(size(stroke_pass), ...
        [number_cases number_controllers])
    error('Unexpected dimensions in stroke_pass.');
end

if ~isequal(size(slew_pass), ...
        [number_cases number_controllers])
    error('Unexpected dimensions in slew_pass.');
end

if any(~isfinite(final_RMS_nm(:))) || ...
        any(~isfinite(maximum_RMS_nm(:))) || ...
        any(~isfinite(maximum_command_nm(:))) || ...
        any(~isfinite(maximum_slew_nm_s(:)))

    error('Non-finite values detected in controller results.');
end

fprintf('\n========== MODEL INFORMATION ==========\n');

fprintf('Uncertainty cases = %d\n',number_cases);
fprintf('Controllers = %d\n',number_controllers);
fprintf('Radial cells = %d\n',numel(r));
fprintf('Actuators = %d\n',size(H,2));

fprintf('Stroke limit = %.3f nm\n',stroke_limit_nm);
fprintf('Slew-rate limit = %.3f nm/s\n',slew_rate_limit);

%% ================================================================
% 3. AGGREGATE PERFORMANCE METRICS
%% ================================================================

% Final residual OPD

mean_final_RMS = mean(final_RMS_nm,1)';
median_final_RMS = median(final_RMS_nm,1)';
worst_final_RMS = max(final_RMS_nm,[],1)';

% Transient residual OPD

mean_transient_RMS = mean(maximum_RMS_nm,1)';
worst_transient_RMS = max(maximum_RMS_nm,[],1)';

% Correction percentage

mean_correction = mean(correction_percent,1)';
worst_correction = min(correction_percent,[],1)';

% Actuator demand

worst_command = max(maximum_command_nm,[],1)';
worst_slew = max(maximum_slew_nm_s,[],1)';

% Actuator utilisation

stroke_utilisation = ...
    100*worst_command/stroke_limit_nm;

slew_utilisation = ...
    100*worst_slew/slew_rate_limit;

% Constraint compliance

stroke_pass_count = sum(stroke_pass,1)';
slew_pass_count = sum(slew_pass,1)';

%% ================================================================
% 4. IMPROVEMENT OVER FIXED COMPENSATION
%% ================================================================

fixed_mean_RMS = mean_final_RMS(1);

constrained_mean_RMS = mean_final_RMS(3);

overall_improvement_percent = ...
    100*(fixed_mean_RMS-constrained_mean_RMS) ...
    /fixed_mean_RMS;

case_improvement_percent = ...
    100*(final_RMS_nm(:,1)-final_RMS_nm(:,3)) ...
    ./final_RMS_nm(:,1);

fprintf('\n========== IMPROVEMENT ANALYSIS ==========\n');

fprintf('Mean fixed residual = %.6f nm\n', ...
    fixed_mean_RMS);

fprintf('Mean constrained residual = %.6f nm\n', ...
    constrained_mean_RMS);

fprintf('Mean residual reduction = %.4f %%\n', ...
    overall_improvement_percent);

fprintf('Minimum case-wise improvement = %.4f %%\n', ...
    min(case_improvement_percent));

fprintf('Maximum case-wise improvement = %.4f %%\n', ...
    max(case_improvement_percent));

%% ================================================================
% 5. CREATE AGGREGATE PERFORMANCE TABLE
%% ================================================================

Aggregate_table = table( ...
    Controller_names, ...
    mean_final_RMS, ...
    median_final_RMS, ...
    worst_final_RMS, ...
    mean_transient_RMS, ...
    worst_transient_RMS, ...
    mean_correction, ...
    worst_correction, ...
    worst_command, ...
    stroke_utilisation, ...
    worst_slew, ...
    slew_utilisation, ...
    stroke_pass_count, ...
    slew_pass_count, ...
    'VariableNames',{ ...
    'Controller', ...
    'Mean_Final_RMS_nm', ...
    'Median_Final_RMS_nm', ...
    'Worst_Final_RMS_nm', ...
    'Mean_Transient_RMS_nm', ...
    'Worst_Transient_RMS_nm', ...
    'Mean_Correction_percent', ...
    'Worst_Correction_percent', ...
    'Maximum_Command_nm', ...
    'Stroke_Utilisation_percent', ...
    'Maximum_Slew_nm_s', ...
    'Slew_Utilisation_percent', ...
    'Stroke_Pass_Cases', ...
    'Slew_Pass_Cases'});

fprintf('\n====================================================\n');
fprintf(' AGGREGATE CONTROLLER PERFORMANCE\n');
fprintf('====================================================\n');

disp(Aggregate_table);

%% ================================================================
% 6. CREATE CASE-WISE PERFORMANCE TABLE
%% ================================================================

Case_table = table( ...
    case_names, ...
    final_RMS_nm(:,1), ...
    final_RMS_nm(:,2), ...
    final_RMS_nm(:,3), ...
    maximum_RMS_nm(:,1), ...
    maximum_RMS_nm(:,2), ...
    maximum_RMS_nm(:,3), ...
    case_improvement_percent, ...
    maximum_command_nm(:,3), ...
    maximum_slew_nm_s(:,3), ...
    stroke_pass(:,3), ...
    slew_pass(:,3), ...
    'VariableNames',{ ...
    'Case', ...
    'Fixed_Final_RMS_nm', ...
    'Unconstrained_Final_RMS_nm', ...
    'Constrained_Final_RMS_nm', ...
    'Fixed_Maximum_RMS_nm', ...
    'Unconstrained_Maximum_RMS_nm', ...
    'Constrained_Maximum_RMS_nm', ...
    'Improvement_over_Fixed_percent', ...
    'Constrained_Max_Command_nm', ...
    'Constrained_Max_Slew_nm_s', ...
    'Constrained_Stroke_Pass', ...
    'Constrained_Slew_Pass'});

fprintf('\n====================================================\n');
fprintf(' CASE-WISE PERFORMANCE\n');
fprintf('====================================================\n');

disp(Case_table);

%% ================================================================
% 7. ACTUATOR CONSTRAINT ASSESSMENT
%% ================================================================

fprintf('\n====================================================\n');
fprintf(' ACTUATOR CONSTRAINT ASSESSMENT\n');
fprintf('====================================================\n');

for j = 1:number_controllers

    fprintf('\nController: %s\n',Controller_names{j});

    fprintf('Stroke-compliant cases = %d / %d\n', ...
        stroke_pass_count(j),number_cases);

    fprintf('Slew-compliant cases = %d / %d\n', ...
        slew_pass_count(j),number_cases);

    fprintf('Worst stroke utilisation = %.3f %%\n', ...
        stroke_utilisation(j));

    fprintf('Worst slew utilisation = %.3f %%\n', ...
        slew_utilisation(j));

end

%% ================================================================
% 8. ENGINEERING INTERPRETATION
%% ================================================================

fprintf('\n====================================================\n');
fprintf(' ENGINEERING PERFORMANCE INTERPRETATION\n');
fprintf('====================================================\n');

fprintf('\nFixed compensation:\n');
fprintf('Mean final residual = %.6f nm\n',mean_final_RMS(1));
fprintf('Worst final residual = %.6f nm\n',worst_final_RMS(1));

fprintf('\nUnconstrained adaptive compensation:\n');
fprintf('Mean final residual = %.6f nm\n',mean_final_RMS(2));
fprintf('Stroke-compliant cases = %d / %d\n', ...
    stroke_pass_count(2),number_cases);

fprintf('\nConstrained adaptive compensation:\n');
fprintf('Mean final residual = %.6f nm\n',mean_final_RMS(3));
fprintf('Worst final residual = %.6f nm\n',worst_final_RMS(3));
fprintf('Stroke-compliant cases = %d / %d\n', ...
    stroke_pass_count(3),number_cases);
fprintf('Slew-compliant cases = %d / %d\n', ...
    slew_pass_count(3),number_cases);

if all(stroke_pass(:,3)) && all(slew_pass(:,3))

    fprintf('\nConstrained adaptive controller satisfies ');
    fprintf('all imposed actuator limits.\n');

else

    fprintf('\nWARNING: Constrained controller has ');
    fprintf('one or more constraint violations.\n');

end

%% ================================================================
% 9. CREATE OUTPUT FOLDERS
%% ================================================================

figure_folder = fullfile('Figures','Stage9_10');

if ~exist(figure_folder,'dir')
    mkdir(figure_folder);
end

%% ================================================================
% 10. FIGURE 1: MEAN FINAL RESIDUAL OPD
%% ================================================================

fig1 = figure('Color','w');

bar(mean_final_RMS);

set(gca,'XTick',1:number_controllers);
set(gca,'XTickLabel',Controller_names);
xtickangle(20);

ylabel('Mean final RMS OPD (nm)');
title('Mean Final Residual OPD');
grid on;

save_stage_figure(fig1,figure_folder, ...
    'Stage9_10_Fig1_Mean_Final_RMS');

%% ================================================================
% 11. FIGURE 2: WORST-CASE FINAL RESIDUAL OPD
%% ================================================================

fig2 = figure('Color','w');

bar(worst_final_RMS);

set(gca,'XTick',1:number_controllers);
set(gca,'XTickLabel',Controller_names);
xtickangle(20);

ylabel('Worst final RMS OPD (nm)');
title('Worst-Case Final Residual OPD');
grid on;

save_stage_figure(fig2,figure_folder, ...
    'Stage9_10_Fig2_Worst_Final_RMS');

%% ================================================================
% 12. FIGURE 3: WORST-CASE TRANSIENT RESIDUAL
%% ================================================================

fig3 = figure('Color','w');

bar(worst_transient_RMS);

set(gca,'XTick',1:number_controllers);
set(gca,'XTickLabel',Controller_names);
xtickangle(20);

ylabel('Maximum transient RMS OPD (nm)');
title('Worst-Case Transient Residual OPD');
grid on;

save_stage_figure(fig3,figure_folder, ...
    'Stage9_10_Fig3_Worst_Transient_RMS');

%% ================================================================
% 13. FIGURE 4: CASE-WISE FINAL RESIDUAL COMPARISON
%% ================================================================

fig4 = figure('Color','w');

bar(final_RMS_nm);

set(gca,'XTick',1:number_cases);
set(gca,'XTickLabel',case_names);
xtickangle(30);

ylabel('Final RMS OPD (nm)');
title('Final OPD Residual Across Uncertainty Cases');

legend(Controller_names,'Location','best');
grid on;

save_stage_figure(fig4,figure_folder, ...
    'Stage9_10_Fig4_Casewise_Final_RMS');

%% ================================================================
% 14. FIGURE 5: IMPROVEMENT OVER FIXED COMPENSATION
%% ================================================================

fig5 = figure('Color','w');

bar(case_improvement_percent);

set(gca,'XTick',1:number_cases);
set(gca,'XTickLabel',case_names);
xtickangle(30);

ylabel('Residual reduction (%)');
title('Constrained Adaptive Improvement over Fixed Compensation');
grid on;

save_stage_figure(fig5,figure_folder, ...
    'Stage9_10_Fig5_Improvement_over_Fixed');

%% ================================================================
% 15. FIGURE 6: STROKE UTILISATION
%% ================================================================

stroke_utilisation_cases = ...
    100*maximum_command_nm/stroke_limit_nm;

fig6 = figure('Color','w');

bar(stroke_utilisation_cases);

hold on;
yline(100,'r--','Stroke limit','LineWidth',1.5);
hold off;

set(gca,'XTick',1:number_cases);
set(gca,'XTickLabel',case_names);
xtickangle(30);

ylabel('Stroke utilisation (%)');
title('Actuator Stroke Utilisation Across Uncertainty Cases');

legend([Controller_names; {'Stroke limit'}], ...
    'Location','best');

grid on;

save_stage_figure(fig6,figure_folder, ...
    'Stage9_10_Fig6_Stroke_Utilisation');

%% ================================================================
% 16. FIGURE 7: SLEW-RATE UTILISATION
%% ================================================================

slew_utilisation_cases = ...
    100*maximum_slew_nm_s/slew_rate_limit;

fig7 = figure('Color','w');

bar(slew_utilisation_cases);

hold on;
yline(100,'r--','Slew-rate limit','LineWidth',1.5);
hold off;

set(gca,'XTick',1:number_cases);
set(gca,'XTickLabel',case_names);
xtickangle(30);

ylabel('Slew-rate utilisation (%)');
title('Actuator Slew-Rate Utilisation Across Uncertainty Cases');

legend([Controller_names; {'Slew-rate limit'}], ...
    'Location','best');

grid on;

save_stage_figure(fig7,figure_folder, ...
    'Stage9_10_Fig7_Slew_Utilisation');

%% ================================================================
% 17. FIGURE 8: CONSTRAINT COMPLIANCE
%% ================================================================

fig8 = figure('Color','w');

compliance_data = [ ...
    stroke_pass_count, ...
    slew_pass_count];

bar(compliance_data);

set(gca,'XTick',1:number_controllers);
set(gca,'XTickLabel',Controller_names);
xtickangle(20);

ylabel('Number of compliant cases');
title('Actuator Constraint Compliance');

legend({'Stroke','Slew rate'},'Location','best');

ylim([0 number_cases+1]);
grid on;

save_stage_figure(fig8,figure_folder, ...
    'Stage9_10_Fig8_Constraint_Compliance');

%% ================================================================
% 18. SAVE NUMERICAL RESULTS
%% ================================================================

stage9_10_result_file = ...
    'photothermal_stage9_10_results.mat';

save(stage9_10_result_file, ...
    'Aggregate_table', ...
    'Case_table', ...
    'mean_final_RMS', ...
    'median_final_RMS', ...
    'worst_final_RMS', ...
    'mean_transient_RMS', ...
    'worst_transient_RMS', ...
    'mean_correction', ...
    'worst_correction', ...
    'stroke_utilisation', ...
    'slew_utilisation', ...
    'stroke_pass_count', ...
    'slew_pass_count', ...
    'overall_improvement_percent', ...
    'case_improvement_percent', ...
    'stroke_utilisation_cases', ...
    'slew_utilisation_cases');

%% ================================================================
% 19. FINAL VALIDATION
%% ================================================================

all_metrics_finite = ...
    all(isfinite(mean_final_RMS)) && ...
    all(isfinite(worst_final_RMS)) && ...
    all(isfinite(worst_transient_RMS)) && ...
    all(isfinite(stroke_utilisation)) && ...
    all(isfinite(slew_utilisation));

all_constrained_stroke_pass = all(stroke_pass(:,3));
all_constrained_slew_pass = all(slew_pass(:,3));

fprintf('\n====================================================\n');
fprintf(' STAGE 9.10 VALIDATION\n');
fprintf('====================================================\n');

fprintf('Input dimensions: PASS\n');
fprintf('All performance metrics finite: %s\n', ...
    pass_text(all_metrics_finite));

fprintf('Constrained stroke compliance: %s\n', ...
    pass_text(all_constrained_stroke_pass));

fprintf('Constrained slew compliance: %s\n', ...
    pass_text(all_constrained_slew_pass));

fprintf('\nNumerical results saved to:\n%s\n', ...
    stage9_10_result_file);

fprintf('\nFigures saved in:\n%s\n',figure_folder);

fprintf('\nEight figures saved as editable FIG ');
fprintf('and 300-DPI PNG files.\n');

fprintf('\n====================================================\n');
fprintf(' STAGE 9.10 COMPLETED\n');
fprintf('====================================================\n');

%% ================================================================
% LOCAL FUNCTIONS
%% ================================================================

function save_stage_figure(fig,folder,file_name)

    fig_file = fullfile(folder,[file_name '.fig']);
    png_file = fullfile(folder,[file_name '.png']);

    savefig(fig,fig_file);

    exportgraphics(fig,png_file,'Resolution',300);

    fprintf('Saved: %s\n',file_name);

end

function output = pass_text(condition)

    if condition
        output = 'PASS';
    else
        output = 'FAIL';
    end

end
