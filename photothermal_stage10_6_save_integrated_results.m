%% STAGE 10.6 — SAVE INTEGRATED SIMULATION RESULTS

projectFolder = ...
    'C:\Users\samij\Desktop\matlab project\Photothermal Distortion Modelling';

resultsFolder = fullfile(projectFolder, ...
    'Photothermal_Adaptive_Compensation','Results');

if ~exist(resultsFolder,'dir')
    mkdir(resultsFolder);
end

% Save all major integrated simulation outputs
save(fullfile(resultsFolder, ...
    'photothermal_stage10_integrated_results.mat'), ...
    't_opd','OPD_matrix','actuator_matrix', ...
    'residual_rms','thermal_rms', ...
    't_temp','T_centre','T_mean','T_edge', ...
    'stroke_history','max_slew_history', ...
    't_slew','-v7.3');

fprintf('\n========================================\n');
fprintf('STAGE 10.6 — RESULTS SAVED\n');
fprintf('========================================\n');

fprintf('Integrated simulation results saved.\n');
fprintf('File: photothermal_stage10_integrated_results.mat\n');
fprintf('Location: %s\n',resultsFolder);

fprintf('\nSaved time samples: %d\n',length(t_opd));
fprintf('Saved actuator count: %d\n',size(actuator_matrix,1));
fprintf('Saved radial cells: %d\n',size(OPD_matrix,1));