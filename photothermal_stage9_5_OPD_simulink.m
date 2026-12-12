
%% STAGE 9.5: OPTICAL PATH DISTORTION IN SIMULINK

clear;
clc;
close all;

fprintf('\n========================================\n');
fprintf(' STAGE 9.5: OPD CALCULATION IN SIMULINK\n');
fprintf('========================================\n');

%% 1. PROJECT PATHS

scriptDir = fileparts(mfilename('fullpath'));
projectRoot = fileparts(scriptDir);

parameterFile = fullfile(scriptDir, ...
    'photothermal_stage9_2_parameters.mat');

inputFile = fullfile(scriptDir, ...
    'photothermal_stage9_4_input.mat');

referenceFile = fullfile(scriptDir, ...
    'photothermal_stage7_results.mat');

figureDir = fullfile(projectRoot, 'Figures', 'Stage9_5');

if ~exist(figureDir, 'dir')
    mkdir(figureDir);
end

%% 2. LOAD MODEL PARAMETERS

load(parameterFile);

load(inputFile, 'Pabs_input');

N = numel(r);

% Optical parameters
n0 = 1.45;
dn_dT = 1.0e-5;
alpha = 0.55e-6;

fprintf('\n========== OPTICAL PARAMETERS ==========\n');

fprintf('Refractive index = %.3f\n', n0);
fprintf('Thermo-optic coefficient = %.3e K^-1\n', dn_dT);
fprintf('Thermal expansion coefficient = %.3e K^-1\n', alpha);
fprintf('Window thickness = %.4f m\n', L);

%% 3. VERIFY RADIAL AREA WEIGHTS

area = area(:);
r = r(:);

assert(numel(area) == N);
assert(numel(r) == N);

fprintf('\nRadial cells = %d\n', N);
fprintf('Total radial area = %.8f m^2\n', sum(area));

%% 4. RUN SIMULINK

model = 'photothermal_adaptive_compensation';

load_system(model);

set_param(model, 'StopTime', '1500');

fprintf('\n========== RUNNING SIMULINK ==========\n');

simOut = sim(model, 'ReturnWorkspaceOutputs', 'on');

fprintf('Simulation completed.\n');

%% 5. EXTRACT OUTPUTS

theta_ts = simOut.get('theta_sim');
opd_ts = simOut.get('OPD_corrected_sim');
rms_ts = simOut.get('OPD_RMS_sim');

t = theta_ts.Time(:);

theta_data = squeeze(theta_ts.Data);
opd_data = squeeze(opd_ts.Data);

% Orient data as time x radial cells

if size(theta_data,2) == N
    % Already correct
elseif size(theta_data,1) == N
    theta_data = theta_data.';
else
    error('Unexpected temperature dimensions.');
end

if size(opd_data,2) == N
    % Already correct
elseif size(opd_data,1) == N
    opd_data = opd_data.';
else
    error('Unexpected OPD dimensions.');
end

OPD_RMS_nm = squeeze(rms_ts.Data);
OPD_RMS_nm = OPD_RMS_nm(:);

if size(theta_data,1) ~= numel(t) || ...
        size(opd_data,1) ~= numel(t) || ...
        numel(OPD_RMS_nm) ~= numel(t)

    error('Output time dimensions do not match.');

end

%% 6. INDEPENDENT OPD VERIFICATION

% Recalculate OPD from the thermal output in MATLAB.
% This independently checks the Simulink MATLAB Function block.

OPL_nm_check = L * (dn_dT + n0*alpha) ...
    .* theta_data * 1e9;

piston_check = ...
    (OPL_nm_check * area) / sum(area);

OPD_check = OPL_nm_check - piston_check;

RMS_check = sqrt( ...
    (OPD_check.^2 * area) / sum(area));

verification_error = max(abs( ...
    OPD_RMS_nm - RMS_check));

fprintf('\n========== OPD VERIFICATION ==========\n');

fprintf('Maximum RMS calculation difference = %.12g nm\n', ...
    verification_error);

%% 7. FINAL RESULTS

fprintf('\n========== FINAL OPTICAL RESULTS ==========\n');

fprintf('Final RMS OPD = %.6f nm\n', OPD_RMS_nm(end));

fprintf('Maximum RMS OPD = %.6f nm\n', max(OPD_RMS_nm));

fprintf('Initial RMS OPD = %.6f nm\n', OPD_RMS_nm(1));

fprintf('Final maximum absolute OPD = %.6f nm\n', ...
    max(abs(opd_data(end,:))));

fprintf('Final piston-removed OPD mean = %.12g nm\n', ...
    sum(area .* opd_data(end,:).') / sum(area));

%% 8. COMPARE WITH STAGE 7 REFERENCE

if isfile(referenceFile)

    ref = load(referenceFile);

    if isfield(ref, 'OPD_RMS_nm')

        reference_rms = ref.OPD_RMS_nm(end);

        fprintf('\n========== STAGE 7 COMPARISON ==========\n');

        fprintf('Stage 7 final RMS = %.6f nm\n', ...
            reference_rms);

        fprintf('Stage 9.5 final RMS = %.6f nm\n', ...
            OPD_RMS_nm(end));

        fprintf('Difference = %.6f nm\n', ...
            abs(reference_rms - OPD_RMS_nm(end)));

    else

        fprintf('\nStage 7 reference does not contain OPD_RMS_nm.\n');

    end

else

    fprintf('\nStage 7 reference file not found; comparison skipped.\n');

end

%% 9. SAVE RESULTS

save(fullfile(scriptDir, ...
    'photothermal_stage9_5_results.mat'), ...
    't', 'theta_data', 'opd_data', ...
    'OPD_RMS_nm', 'RMS_check', ...
    'verification_error', ...
    'OPL_nm_check', 'OPD_check', ...
    'r', 'area', 'L', 'n0', ...
    'dn_dT', 'alpha');

%% 10. FIGURE 1: RMS OPD HISTORY

fig1 = figure('Name', 'Stage 9.5 - RMS OPD');

plot(t, OPD_RMS_nm, 'LineWidth', 1.8);

xlabel('Time (s)');
ylabel('RMS OPD (nm)');

title('Dynamic Optical Path Distortion');

grid on;
xlim([0 1500]);

xline(500, '--k');
xline(1000, '--k');

savefig(fig1, fullfile(figureDir, ...
    'Stage9_5_Fig01_RMS_OPD.fig'));

exportgraphics(fig1, fullfile(figureDir, ...
    'Stage9_5_Fig01_RMS_OPD.png'), ...
    'Resolution', 300);

%% 11. FIGURE 2: RADIAL OPD PROFILES

fig2 = figure('Name', 'Stage 9.5 - OPD Profiles');

selected_times = [0 500 1000 1500];

for i = 1:numel(selected_times)

    [~, idx] = min(abs(t-selected_times(i)));

    plot(r*1000, opd_data(idx,:), ...
        'LineWidth', 1.8, ...
        'DisplayName', ...
        sprintf('t = %.1f s', t(idx)));

    hold on;

end

xlabel('Radial position (mm)');
ylabel('Piston-removed OPD (nm)');

title('Radial Optical Path Distortion');

legend('Location', 'best');
grid on;

savefig(fig2, fullfile(figureDir, ...
    'Stage9_5_Fig02_OPD_Profiles.fig'));

exportgraphics(fig2, fullfile(figureDir, ...
    'Stage9_5_Fig02_OPD_Profiles.png'), ...
    'Resolution', 300);

%% 12. FIGURE 3: FINAL OPD PROFILE

fig3 = figure('Name', 'Stage 9.5 - Final OPD');

plot(r*1000, opd_data(end,:), ...
    'LineWidth', 2);

xlabel('Radial position (mm)');
ylabel('Piston-removed OPD (nm)');

title('Final Wavefront Distortion Profile');

grid on;

savefig(fig3, fullfile(figureDir, ...
    'Stage9_5_Fig03_Final_OPD.fig'));

exportgraphics(fig3, fullfile(figureDir, ...
    'Stage9_5_Fig03_Final_OPD.png'), ...
    'Resolution', 300);

%% 13. COMPLETION

fprintf('\n========================================\n');
fprintf(' STAGE 9.5 COMPLETED SUCCESSFULLY\n');
fprintf('========================================\n');

fprintf('MATLAB and Simulink OPD verification completed.\n');
fprintf('Results saved successfully.\n');
fprintf('Figures saved in Figures/Stage9_5.\n');
