
%% INITIALIZE INTEGRATED PHOTOTHERMAL MODEL

clc;

%% FIND PROJECT FOLDER AUTOMATICALLY

scriptFolder = fileparts(mfilename('fullpath'));
projectFolder = fileparts(scriptFolder);

resultsFolder = fullfile(projectFolder,'Results');

assert(isfolder(resultsFolder), ...
    'Results folder not found. Check project structure.');

%% 1. LOAD CONTROLLER PARAMETERS

controllerFile = fullfile(resultsFolder, ...
    'photothermal_integrated_controller_parameters.mat');

if ~isfile(controllerFile)
    controllerFile = fullfile(fileparts(projectFolder), ...
        'photothermal_integrated_controller_parameters.mat');
end

assert(isfile(controllerFile), ...
    'Controller parameter file not found in Results or project root.');

S = load(controllerFile);

H_param       = S.H_param;
Q_param       = S.Q_param;
weights_param = S.weights_param;
F_param       = S.F_param;

assert(isequal(size(H_param.Value),[201 9]));
assert(isequal(size(Q_param.Value),[9 9]));
assert(isequal(size(weights_param.Value),[201 1]));
assert(isequal(size(F_param.Value),[201 9]));

%% 2. LOAD THERMAL PLANT PARAMETERS

thermalFile = fullfile(resultsFolder, ...
    'photothermal_stage9_2_parameters.mat');

if ~isfile(thermalFile)
    thermalFile = fullfile(fileparts(projectFolder), ...
        'photothermal_stage9_2_parameters.mat');
end

assert(isfile(thermalFile), ...
    'Thermal parameter file not found in Results or project root.');

T = load(thermalFile);

A = T.A;
B = T.B;
C = T.C;
Dss = T.Dss;
theta_initial = T.theta_initial;

assert(isequal(size(A),[201 201]));
assert(isequal(size(B),[201 1]));
assert(isequal(size(C),[201 201]));
assert(isequal(size(Dss),[201 1]));
assert(isequal(size(theta_initial),[201 1]));

%% 3. CREATE DYNAMIC LASER INPUT

input_time = [0; 500; 1000; 1500; 1502];

input_power = [0.01; 0.05; 0.10; 0.10; 0.10];

Pabs_input = timeseries(input_power,input_time);

%% 4. ASSIGN VARIABLES TO BASE WORKSPACE

variableNames = {'H_param','Q_param','weights_param','F_param', ...
    'A','B','C','Dss','theta_initial','Pabs_input'};

for k = 1:numel(variableNames)
    assignin('base',variableNames{k},eval(variableNames{k}));
end

%% 5. INITIALIZATION REPORT

fprintf('\n========================================\n');
fprintf('PHOTOTHERMAL MODEL INITIALIZATION\n');
fprintf('========================================\n');

fprintf('Project folder: %s\n',projectFolder);

fprintf('Controller matrices: PASS\n');
fprintf('Thermal state matrix: %d x %d\n',size(A));
fprintf('Thermal input matrix: %d x %d\n',size(B));
fprintf('Thermal output matrix: %d x %d\n',size(C));
fprintf('Thermal feedthrough: %d x %d\n',size(Dss));
fprintf('Initial temperature states: %d\n',numel(theta_initial));
fprintf('Laser input time samples: %d\n',numel(input_time));

fprintf('\nAll initialization variables loaded successfully.\n');
