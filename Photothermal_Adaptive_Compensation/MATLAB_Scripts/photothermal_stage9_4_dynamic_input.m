
%% STAGE 9.4: DYNAMIC LASER ABSORPTION IN SIMULINK
clearvars;
clc;
close all;

fprintf('\n========================================\n');
fprintf(' STAGE 9.4: DYNAMIC LASER ABSORPTION\n');
fprintf('========================================\n');

%% 1. PROJECT PATHS

scriptDir = fileparts(mfilename('fullpath'));
projectRoot = fileparts(scriptDir);

parameterFile = fullfile(scriptDir, ...
    'photothermal_stage9_2_parameters.mat');

figureDir = fullfile(projectRoot, 'Figures', 'Stage9_4');

if ~exist(figureDir, 'dir')
    mkdir(figureDir);
end

%% 2. LOAD ALL THERMAL MODEL PARAMETERS

% IMPORTANT:
% Load the complete parameter file.
% The State-Space block requires A, B, C, Dss
% and theta_initial in the base workspace.

if ~isfile(parameterFile)
    error('Stage 9.2 parameter file not found: %s', ...
        parameterFile);
end

load(parameterFile);

requiredVariables = {'A','B','C','Dss','theta_initial', ...
    'r','area','Tamb','R','L','N'};

for i = 1:numel(requiredVariables)
    if ~exist(requiredVariables{i}, 'var')
        error('Required variable %s is missing.', ...
            requiredVariables{i});
    end
end

fprintf('\n========== MODEL PARAMETERS ==========\n');

fprintf('Radial cells = %d\n', N);
fprintf('Incident laser power = 10 W\n');
fprintf('Ambient temperature = %.2f K\n', Tamb);

fprintf('A dimensions = %d x %d\n', size(A,1), size(A,2));
fprintf('B dimensions = %d x %d\n', size(B,1), size(B,2));
fprintf('C dimensions = %d x %d\n', size(C,1), size(C,2));
fprintf('D dimensions = %d x %d\n', size(Dss,1), size(Dss,2));

%% 3. CREATE DYNAMIC ABSORBED POWER INPUT

% Incident laser power = 10 W
%
% 0-500 s       : 0.1% absorption = 0.01 W
% 500-1000 s    : 0.5% absorption = 0.05 W
% 1000-1500 s   : 1.0% absorption = 0.10 W
%
% Extra final sample prevents extrapolation errors.

input_time = [0; 500; 1000; 1500; 1502];

input_power = [0.01; 0.05; 0.10; 0.10; 0.10];

Pabs_input = timeseries(input_power, input_time);

% Verify input data
fprintf('\n========== LASER INPUT SCHEDULE ==========\n');

for i = 1:3
    fprintf('Interval %d: %g to %g seconds\n', ...
        i, input_time(i), input_time(i+1));

    fprintf('Absorbed power = %.4f W\n', ...
        input_power(i));
end

%% 4. SAVE INPUT DATA

save(fullfile(scriptDir, ...
    'photothermal_stage9_4_input.mat'), ...
    'Pabs_input', 'input_time', 'input_power');

%% 5. VERIFY MODEL INPUT VARIABLES

fprintf('\n========== WORKSPACE VERIFICATION ==========\n');

assert(isequal(size(A), [N N]));
assert(isequal(size(B), [N 1]));
assert(isequal(size(C), [N N]));
assert(isequal(size(Dss), [N 1]));
assert(isequal(size(theta_initial), [N 1]));

fprintf('State-Space variables: PASS\n');
fprintf('Dynamic laser input: PASS\n');

%% 6. RUN SIMULINK MODEL

model = 'photothermal_adaptive_compensation_clean';

load_system(model);

set_param(model, 'StopTime', '1500');

fprintf('\n========== RUNNING SIMULINK ==========\n');

simOut = sim(model, 'ReturnWorkspaceOutputs', 'on');

fprintf('Simulation completed successfully.\n');

%% 7. EXTRACT SIMULATION OUTPUT

theta_ts = simOut.get('theta_sim');

theta_data = squeeze(theta_ts.Data);
t = theta_ts.Time(:);

% Arrange data as time samples x radial cells

if size(theta_data, 2) == N

    % Correct orientation already

elseif size(theta_data, 1) == N

    theta_data = theta_data.';

else

    error('Unexpected thermal output dimensions.');

end

if size(theta_data, 1) ~= numel(t)
    error('Time and temperature dimensions do not match.');
end

T_all = theta_data + Tamb;

fprintf('\n========== DATA DIMENSIONS ==========\n');

fprintf('Radial cells = %d\n', N);
fprintf('Time samples = %d\n', numel(t));

fprintf('Temperature matrix = %d x %d\n', ...
    size(T_all,1), size(T_all,2));

fprintf('First time = %.4f s\n', t(1));
fprintf('Final time = %.4f s\n', t(end));

%% 8. CALCULATE TEMPERATURE RESPONSE

T_centre = T_all(:,1);

T_edge = T_all(:,end);

T_mean = (T_all * area(:)) / sum(area);

fprintf('\n========== FINAL THERMAL RESULTS ==========\n');

fprintf('Final centre temperature = %.4f K\n', ...
    T_centre(end));

fprintf('Final mean temperature = %.4f K\n', ...
    T_mean(end));

fprintf('Final edge temperature = %.4f K\n', ...
    T_edge(end));

fprintf('Centre-to-edge difference = %.4f K\n', ...
    T_centre(end)-T_edge(end));

fprintf('Maximum centre temperature = %.4f K\n', ...
    max(T_centre));

%% 9. SAVE SIMULATION RESULTS

save(fullfile(scriptDir, ...
    'photothermal_stage9_4_results.mat'), ...
    't', 'T_all', 'theta_data', ...
    'T_centre', 'T_mean', 'T_edge', ...
    'input_time', 'input_power', ...
    'Pabs_input', 'r', 'area', 'Tamb');

%% 10. FIGURE 1: ABSORBED POWER INPUT

fig1 = figure('Name', 'Stage 9.4 - Laser Input');

stairs(input_time, input_power, ...
    'LineWidth', 2);

xlabel('Time (s)');
ylabel('Absorbed laser power (W)');

title('Dynamic Laser Absorption Schedule');

grid on;
xlim([0 1500]);

savefig(fig1, fullfile(figureDir, ...
    'Stage9_4_Fig01_Laser_Input.fig'));

exportgraphics(fig1, fullfile(figureDir, ...
    'Stage9_4_Fig01_Laser_Input.png'), ...
    'Resolution', 300);

%% 11. FIGURE 2: TEMPERATURE RESPONSE

fig2 = figure('Name', 'Stage 9.4 - Thermal Response');

plot(t, T_centre, 'LineWidth', 1.8);
hold on;

plot(t, T_mean, 'LineWidth', 1.8);
plot(t, T_edge, 'LineWidth', 1.8);

xlabel('Time (s)');
ylabel('Temperature (K)');

title('Window Temperature Under Dynamic Laser Heating');

legend('Centre', 'Area-weighted mean', 'Edge', ...
    'Location', 'best');

grid on;
xlim([0 1500]);

xline(500, '--k', 'Absorption change');
xline(1000, '--k', 'Absorption change');

savefig(fig2, fullfile(figureDir, ...
    'Stage9_4_Fig02_Temperature_Response.fig'));

exportgraphics(fig2, fullfile(figureDir, ...
    'Stage9_4_Fig02_Temperature_Response.png'), ...
    'Resolution', 300);

%% 12. FIGURE 3: RADIAL TEMPERATURE PROFILES

fig3 = figure('Name', 'Stage 9.4 - Radial Profiles');

selected_times = [0 500 1000 1500];

for i = 1:numel(selected_times)

    [~, idx] = min(abs(t-selected_times(i)));

    plot(r*1000, T_all(idx,:), ...
        'LineWidth', 1.8, ...
        'DisplayName', ...
        sprintf('t = %.1f s', t(idx)));

    hold on;

end

xlabel('Radial position (mm)');
ylabel('Temperature (K)');

title('Radial Temperature Distribution');

legend('Location', 'best');
grid on;

savefig(fig3, fullfile(figureDir, ...
    'Stage9_4_Fig03_Radial_Profiles.fig'));

exportgraphics(fig3, fullfile(figureDir, ...
    'Stage9_4_Fig03_Radial_Profiles.png'), ...
    'Resolution', 300);

%% 13. COMPLETION

fprintf('\n========================================\n');
fprintf(' STAGE 9.4 COMPLETED SUCCESSFULLY\n');
fprintf('========================================\n');

fprintf('MATLAB results saved successfully.\n');
fprintf('Figures saved in Figures/Stage9_4.\n');

