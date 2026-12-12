
%% ================================================================
% STAGE 9.8: ROBUSTNESS AND THERMAL MODEL UNCERTAINTY
%
% Project:
% Photothermal Distortion Modelling and Adaptive Compensation
% in Precision Optical Components
%
% PURPOSE:
% Investigate adaptive compensation under uncertainty in:
% 1. Laser absorption
% 2. Thermal conductivity
% 3. Surface convection
%
% ACTUAL PLANT:
% Reconstructed finite-volume thermal state-space model.
%
% CONTROLLER:
% Same Stage 9.6 constrained adaptive controller:
% - 9 actuators
% - Stroke: +/-75 nm
% - Slew rate: 5 nm/s
% - Time constant: 1 s
% - Same nominal influence matrix H
% - Same active-set optimiser
%
% IMPORTANT:
% The controller receives the actual simulated OPD as feedback.
% It does not receive the uncertain thermal parameters.
%
% OUTPUT:
% Eight uncertainty cases
% Thermal and compensated RMS OPD histories
% Actuator command and slew histories
% KKT and constraint diagnostics
% Summary comparison table
% MAT results
% Editable FIG and 300-DPI PNG figures
%% ================================================================

clc;
close all;

fprintf('\n====================================================\n');
fprintf(' STAGE 9.8: ROBUSTNESS AND MODEL UNCERTAINTY\n');
fprintf('====================================================\n');

%% 1. LOAD REQUIRED DATA

file92  = 'photothermal_stage9_2_parameters.mat';
file95  = 'photothermal_stage9_5_results.mat';
file813 = 'photothermal_stage8_13_results.mat';

if ~isfile(file92)
    error('Cannot find Stage 9.2 parameter file.');
end

if ~isfile(file95)
    error('Cannot find Stage 9.5 results file.');
end

if ~isfile(file813)
    error('Cannot find Stage 8.13 results file.');
end

S92  = load(file92);
S95  = load(file95);
S13  = load(file813);

%% 2. LOAD NOMINAL THERMAL PARAMETERS

R = S92.R;
L = S92.L;
N = S92.N;

rho = S92.rho;
cp = S92.cp;
k_nominal = S92.k;

Tamb = S92.Tamb;
Pin = S92.Pin;
w = S92.w;

epsilon = S92.epsilon;
sigma = S92.sigma;

h_face_nominal = S92.h_face;
h_edge_nominal = S92.h_edge;

r = S92.r(:);
r_edges = S92.r_edges(:);
area = S92.area(:);

theta_initial = S92.theta_initial(:);

power_fraction = S92.power_fraction(:);

thermal_capacity = S92.thermal_capacity(:);

hrad = S92.hrad;

Aabs_nominal = S92.Aabs_nominal;

%% 3. LOAD SIMULATION TIME AND CONTROLLER DATA

time = S95.time(:);

H = S13.H;

stroke_limit_nm = S13.stroke_limit_nm;
slew_rate_limit = S13.slew_rate_limit;
actuator_tau = S13.actuator_tau;

maximum_iterations = S13.maximum_iterations;

optimisation_tolerance = S13.optimisation_tolerance;

[Ntime,Nradial] = deal(numel(time),numel(r));

[Nradial_H,Nactuators] = size(H);

if Nradial ~= Nradial_H
    error('Thermal grid and influence matrix dimensions differ.');
end

if numel(area) ~= Nradial
    error('Area vector dimension is incorrect.');
end

if any(diff(time) <= 0)
    error('Simulation time must be strictly increasing.');
end

if numel(theta_initial) ~= Nradial
    error('Initial thermal state dimension is incorrect.');
end

weights = area/sum(area);

%% 4. OPTICAL PARAMETERS

% These are the same approximate coefficients used in Stage 9.5.

dn_dT = 1.0e-5;       % Thermo-optic coefficient (1/K)
n0 = 1.45;            % Refractive index
alpha = 0.55e-6;      % Thermal expansion coefficient (1/K)

OPD_conversion = L*(dn_dT+n0*alpha)*1e9;

%% 5. LASER INPUT SCHEDULE

% Nominal absorbed-power schedule from Stage 9.4:
%
% 0-500 s       : 0.01 W
% 500-1000 s    : 0.05 W
% 1000-1500 s   : 0.10 W

input_breaks = [0; 500; 1000; 1500];

input_power_nominal = [0.01; 0.05; 0.10];

if time(1) < input_breaks(1) || time(end) > input_breaks(end)
    error('Stage 9.5 time vector is outside the input schedule.');
end

%% 6. DEFINE UNCERTAINTY CASES

case_names = {
    'Nominal'
    'Low absorption'
    'High absorption'
    'Low conductivity'
    'High conductivity'
    'Low convection'
    'High convection'
    'Combined uncertainty'
};

absorption_multiplier = [
    1.0
    0.8
    1.2
    1.0
    1.0
    1.0
    1.0
    1.2
];

conductivity_multiplier = [
    1.0
    1.0
    1.0
    0.9
    1.1
    1.0
    1.0
    0.9
];

convection_multiplier = [
    1.0
    1.0
    1.0
    1.0
    1.0
    0.8
    1.2
    0.8
];

Ncases = numel(case_names);

actual_absorption_percent = ...
    100*Aabs_nominal*absorption_multiplier;

actual_k = k_nominal*conductivity_multiplier;

actual_h_face = h_face_nominal*convection_multiplier;

actual_h_edge = h_edge_nominal*convection_multiplier;

%% 7. VERIFY NOMINAL CONTROLLER MATRICES

weighted_H = weights.*H;

Q = H'*weighted_H;

Q = 0.5*(Q+Q');

Bopt = H'.*weights';

if min(eig(Q)) <= 0
    error('Controller optimisation matrix is not positive definite.');
end

fprintf('\n========== CONTROLLER PARAMETERS ==========\n');

fprintf('Radial cells = %d\n',Nradial);
fprintf('Number of actuators = %d\n',Nactuators);

fprintf('Stroke limit = +/- %.3f nm\n',stroke_limit_nm);
fprintf('Slew-rate limit = %.3f nm/s\n',slew_rate_limit);
fprintf('Actuator time constant = %.3f s\n',actuator_tau);

fprintf('Condition number of Q = %.6f\n',cond(Q));

%% 8. SOLVER SETTINGS

solver_options = odeset( ...
    'RelTol',1e-7, ...
    'AbsTol',1e-9);

%% 9. CREATE OUTPUT FOLDER

output_folder = fullfile('Figures','Stage9_8');

if ~exist(output_folder,'dir')
    mkdir(output_folder);
end

%% 10. INITIALISE RESULTS

case_data = struct([]);

final_thermal_RMS_nm = zeros(Ncases,1);
final_compensated_RMS_nm = zeros(Ncases,1);

maximum_thermal_RMS_nm = zeros(Ncases,1);
maximum_compensated_RMS_nm = zeros(Ncases,1);

correction_percent = zeros(Ncases,1);

maximum_command_nm = zeros(Ncases,1);
maximum_slew_nm_s = zeros(Ncases,1);

converged_percent = zeros(Ncases,1);
maximum_KKT_residual = zeros(Ncases,1);

stroke_pass = false(Ncases,1);
slew_pass = false(Ncases,1);
convergence_pass = false(Ncases,1);

nominal_reconstruction_error_nm = NaN;

%% 11. RUN THE EIGHT UNCERTAINTY CASES

for c = 1:Ncases

    fprintf('\n====================================================\n');
    fprintf(' CASE %d / %d: %s\n',c,Ncases,case_names{c});
    fprintf('====================================================\n');

    %% 11A. ACTUAL PHYSICAL PARAMETERS

    k_actual = actual_k(c);

    h_face_actual = actual_h_face(c);

    h_edge_actual = actual_h_edge(c);

    absorption_factor = absorption_multiplier(c);

    h_face_total_actual = h_face_actual+hrad;

    h_edge_total_actual = h_edge_actual+hrad;

    %% 11B. REBUILD ACTUAL THERMAL CONDUCTANCE MATRIX

    Kthermal_actual = zeros(Nradial,Nradial);

    % Radial conduction between annular cells.

    for i = 1:Nradial-1

        interface_radius = r_edges(i+1);

        centre_distance = r(i+1)-r(i);

        interface_area = 2*pi*interface_radius*L;

        G = k_actual*interface_area/centre_distance;

        Kthermal_actual(i,i) = ...
            Kthermal_actual(i,i)-G;

        Kthermal_actual(i+1,i+1) = ...
            Kthermal_actual(i+1,i+1)-G;

        Kthermal_actual(i,i+1) = ...
            Kthermal_actual(i,i+1)+G;

        Kthermal_actual(i+1,i) = ...
            Kthermal_actual(i+1,i)+G;

    end

    % Heat loss through both exposed faces.

    for i = 1:Nradial

        Gface = 2*h_face_total_actual*area(i);

        Kthermal_actual(i,i) = ...
            Kthermal_actual(i,i)-Gface;

    end

    % Heat loss through the cylindrical edge.

    Gedge = h_edge_total_actual*2*pi*R*L;

    Kthermal_actual(Nradial,Nradial) = ...
        Kthermal_actual(Nradial,Nradial)-Gedge;

    %% 11C. ACTUAL THERMAL STATE-SPACE MATRICES

    A_actual = diag(1./thermal_capacity)*Kthermal_actual;

    B_actual = power_fraction./thermal_capacity;

    maximum_eigenvalue = max(real(eig(A_actual)));

    if maximum_eigenvalue >= 0
        error('Thermal plant in case %d is not stable.',c);
    end

    %% 11D. SIMULATE ACTUAL TEMPERATURE HISTORY

    input_power_actual = ...
        input_power_nominal*absorption_factor;

    theta_actual = simulate_thermal_case_stage98( ...
        A_actual, ...
        B_actual, ...
        theta_initial, ...
        time, ...
        input_breaks, ...
        input_power_actual, ...
        solver_options);

    if any(~isfinite(theta_actual(:)))
        error('Non-finite thermal values in case %d.',c);
    end

    %% 11E. CONVERT TEMPERATURE INTO OPTICAL PATH DISTORTION

    OPL_nm = OPD_conversion*theta_actual;

    piston_nm = OPL_nm*weights;

    OPD_actual_nm = OPL_nm-piston_nm*ones(1,Nradial);

    thermal_RMS = sqrt((OPD_actual_nm.^2)*weights);

    %% 11F. NOMINAL RECONSTRUCTION CHECK

    if c == 1

        reference_OPD = S95.OPD_nm;

        if ~isequal(size(reference_OPD),size(OPD_actual_nm))
            error('Nominal OPD dimensions do not match Stage 9.5.');
        end

        nominal_reconstruction_error_nm = ...
            max(abs(reference_OPD(:)-OPD_actual_nm(:)));

        fprintf('\nNominal Stage 9.5 reconstruction difference = %.6e nm\n', ...
            nominal_reconstruction_error_nm);

    end

    %% 11G. RUN THE UNCHANGED STAGE 9.6 CONTROLLER

    controller_result = run_controller_stage98( ...
        OPD_actual_nm, ...
        time, ...
        H, ...
        weights, ...
        Q, ...
        Bopt, ...
        stroke_limit_nm, ...
        slew_rate_limit, ...
        actuator_tau, ...
        maximum_iterations, ...
        optimisation_tolerance);

    %% 11H. PERFORMANCE METRICS

    final_thermal_RMS_nm(c) = thermal_RMS(end);

    final_compensated_RMS_nm(c) = ...
        controller_result.compensated_RMS_nm(end);

    maximum_thermal_RMS_nm(c) = max(thermal_RMS);

    maximum_compensated_RMS_nm(c) = ...
        max(controller_result.compensated_RMS_nm);

    if final_thermal_RMS_nm(c) > 0

        correction_percent(c) = ...
            (1-final_compensated_RMS_nm(c)/ ...
            final_thermal_RMS_nm(c))*100;

    else

        correction_percent(c) = NaN;

    end

    maximum_command_nm(c) = ...
        max(abs(controller_result.command_history(:)));

    if isempty(controller_result.slew_history_nm_s)

        maximum_slew_nm_s(c) = 0;

    else

        maximum_slew_nm_s(c) = ...
            max(abs(controller_result.slew_history_nm_s(:)));

    end

    converged_percent(c) = ...
        mean(controller_result.optimisation_converged)*100;

    maximum_KKT_residual(c) = ...
        max(controller_result.KKT_residual);

    %% 11I. CONSTRAINT VERIFICATION

    stroke_pass(c) = ...
        maximum_command_nm(c) <= stroke_limit_nm+1e-7;

    slew_pass(c) = ...
        maximum_slew_nm_s(c) <= slew_rate_limit+1e-7;

    convergence_pass(c) = ...
        all(controller_result.optimisation_converged);

    %% 11J. SAVE CASE DATA IN MEMORY

    case_data(c).name = case_names{c};

    case_data(c).absorption_multiplier = absorption_factor;

    case_data(c).actual_absorption_percent = ...
        actual_absorption_percent(c);

    case_data(c).actual_conductivity = k_actual;

    case_data(c).actual_face_convection = h_face_actual;

    case_data(c).actual_edge_convection = h_edge_actual;

    case_data(c).A_actual = A_actual;

    case_data(c).B_actual = B_actual;

    case_data(c).theta_actual = theta_actual;

    case_data(c).OPD_thermal_nm = OPD_actual_nm;

    case_data(c).thermal_RMS_nm = thermal_RMS;

    case_data(c).controller = controller_result;

    case_data(c).maximum_eigenvalue = maximum_eigenvalue;

    case_data(c).final_thermal_RMS_nm = final_thermal_RMS_nm(c);

    case_data(c).final_compensated_RMS_nm = ...
        final_compensated_RMS_nm(c);

    case_data(c).correction_percent = correction_percent(c);

    case_data(c).maximum_command_nm = maximum_command_nm(c);

    case_data(c).maximum_slew_nm_s = maximum_slew_nm_s(c);

    case_data(c).converged_percent = converged_percent(c);

    case_data(c).maximum_KKT_residual = maximum_KKT_residual(c);

    case_data(c).stroke_pass = stroke_pass(c);

    case_data(c).slew_pass = slew_pass(c);

    case_data(c).convergence_pass = convergence_pass(c);

    %% 11K. DISPLAY CASE RESULTS

    fprintf('\nThermal results:\n');

    fprintf('Final thermal RMS OPD = %.6f nm\n', ...
        final_thermal_RMS_nm(c));

    fprintf('Maximum thermal RMS OPD = %.6f nm\n', ...
        maximum_thermal_RMS_nm(c));

    fprintf('\nCompensation results:\n');

    fprintf('Final compensated RMS OPD = %.6f nm\n', ...
        final_compensated_RMS_nm(c));

    fprintf('Maximum compensated RMS OPD = %.6f nm\n', ...
        maximum_compensated_RMS_nm(c));

    fprintf('Correction percentage = %.4f %%\n', ...
        correction_percent(c));

    fprintf('\nActuator results:\n');

    fprintf('Maximum command = %.6f nm\n', ...
        maximum_command_nm(c));

    fprintf('Maximum slew rate = %.6f nm/s\n', ...
        maximum_slew_nm_s(c));

    fprintf('\nOptimisation results:\n');

    fprintf('Converged samples = %.2f %%\n', ...
        converged_percent(c));

    fprintf('Maximum KKT residual = %.6e\n', ...
        maximum_KKT_residual(c));

    fprintf('\nConstraints:\n');

    fprintf('Stroke: %s\n',pass_fail_text_stage98(stroke_pass(c)));

    fprintf('Slew rate: %s\n',pass_fail_text_stage98(slew_pass(c)));

    fprintf('Convergence: %s\n', ...
        pass_fail_text_stage98(convergence_pass(c)));

end

%% 12. CREATE SUMMARY TABLE

Summary = table( ...
    case_names, ...
    actual_absorption_percent, ...
    actual_k, ...
    actual_h_face, ...
    final_thermal_RMS_nm, ...
    maximum_thermal_RMS_nm, ...
    final_compensated_RMS_nm, ...
    maximum_compensated_RMS_nm, ...
    correction_percent, ...
    maximum_command_nm, ...
    maximum_slew_nm_s, ...
    converged_percent, ...
    maximum_KKT_residual, ...
    stroke_pass, ...
    slew_pass, ...
    convergence_pass, ...
    'VariableNames',{ ...
    'Case', ...
    'Absorption_percent', ...
    'Conductivity_W_mK', ...
    'Convection_W_m2K', ...
    'Final_Thermal_RMS_nm', ...
    'Maximum_Thermal_RMS_nm', ...
    'Final_Compensated_RMS_nm', ...
    'Maximum_Compensated_RMS_nm', ...
    'Correction_percent', ...
    'Maximum_Command_nm', ...
    'Maximum_Slew_nm_s', ...
    'Convergence_percent', ...
    'Maximum_KKT_Residual', ...
    'Stroke_PASS', ...
    'Slew_PASS', ...
    'Convergence_PASS'});

fprintf('\n====================================================\n');
fprintf(' STAGE 9.8: EIGHT-CASE COMPARISON\n');
fprintf('====================================================\n');

disp(Summary);

%% 13. FIGURE 1: THERMAL RMS OPD

fig1 = figure('Name','Stage 9.8 Thermal RMS OPD','Color','w');

hold on;

for c = 1:Ncases

    plot(time,case_data(c).thermal_RMS_nm,'LineWidth',1.2);

end

grid on;

xlabel('Time (s)');
ylabel('Area-weighted RMS OPD (nm)');

title('Thermal Distortion Under Model Uncertainty');

legend(case_names,'Location','bestoutside');

save_stage98_figure(fig1,output_folder, ...
    'Stage9_8_Thermal_RMS_All_Cases');

%% 14. FIGURE 2: COMPENSATED RMS OPD

fig2 = figure('Name','Stage 9.8 Compensated RMS OPD','Color','w');

hold on;

for c = 1:Ncases

    plot(time,case_data(c).controller.compensated_RMS_nm, ...
        'LineWidth',1.2);

end

grid on;

xlabel('Time (s)');
ylabel('Area-weighted RMS OPD (nm)');

title('Adaptive Compensation Under Model Uncertainty');

legend(case_names,'Location','bestoutside');

save_stage98_figure(fig2,output_folder, ...
    'Stage9_8_Compensated_RMS_All_Cases');

%% 15. FIGURE 3: FINAL RADIAL OPD PROFILES

fig3 = figure('Name','Stage 9.8 Final OPD Profiles','Color','w');

hold on;

for c = 1:Ncases

    plot(r*1000,case_data(c).OPD_thermal_nm(end,:), ...
        'LineWidth',1.1);

end

grid on;

xlabel('Radial position (mm)');
ylabel('Piston-removed OPD (nm)');

title('Final Thermal OPD Profiles Across Uncertainty Cases');

legend(case_names,'Location','bestoutside');

save_stage98_figure(fig3,output_folder, ...
    'Stage9_8_Final_Thermal_OPD_Profiles');

%% 16. FIGURE 4: FINAL COMPENSATED OPD PROFILES

fig4 = figure('Name','Stage 9.8 Compensated OPD Profiles','Color','w');

hold on;

for c = 1:Ncases

    plot(r*1000, ...
        case_data(c).controller.residual_OPD_nm(end,:), ...
        'LineWidth',1.1);

end

grid on;

xlabel('Radial position (mm)');
ylabel('Piston-removed residual OPD (nm)');

title('Final Compensated OPD Profiles');

legend(case_names,'Location','bestoutside');

save_stage98_figure(fig4,output_folder, ...
    'Stage9_8_Final_Compensated_OPD_Profiles');

%% 17. FIGURE 5: FINAL THERMAL AND COMPENSATED RMS

fig5 = figure('Name','Stage 9.8 Final RMS Comparison','Color','w');

bar([final_thermal_RMS_nm,final_compensated_RMS_nm]);

grid on;

xticks(1:Ncases);

xticklabels(case_names);

xtickangle(25);

ylabel('Final area-weighted RMS OPD (nm)');

title('Uncompensated and Compensated Final RMS OPD');

legend('Thermal RMS','Compensated RMS','Location','best');

save_stage98_figure(fig5,output_folder, ...
    'Stage9_8_Final_RMS_Comparison');

%% 18. FIGURE 6: CORRECTION PERCENTAGE

fig6 = figure('Name','Stage 9.8 Correction Percentage','Color','w');

bar(correction_percent);

grid on;

xticks(1:Ncases);

xticklabels(case_names);

xtickangle(25);

ylabel('Correction (%)');

title('Adaptive Compensation Effectiveness');

save_stage98_figure(fig6,output_folder, ...
    'Stage9_8_Correction_Percentage');

%% 19. FIGURE 7: ACTUATOR STROKE

fig7 = figure('Name','Stage 9.8 Maximum Actuator Stroke','Color','w');

bar(maximum_command_nm);

hold on;

yline(stroke_limit_nm,'--');

grid on;

xticks(1:Ncases);

xticklabels(case_names);

xtickangle(25);

ylabel('Maximum absolute actuator displacement (nm)');

title('Actuator Stroke Constraint Verification');

legend('Maximum command','Stroke limit','Location','best');

save_stage98_figure(fig7,output_folder, ...
    'Stage9_8_Actuator_Stroke');

%% 20. FIGURE 8: ACTUATOR SLEW RATE

fig8 = figure('Name','Stage 9.8 Maximum Slew Rate','Color','w');

bar(maximum_slew_nm_s);

hold on;

yline(slew_rate_limit,'--');

grid on;

xticks(1:Ncases);

xticklabels(case_names);

xtickangle(25);

ylabel('Maximum absolute slew rate (nm/s)');

title('Actuator Slew-Rate Constraint Verification');

legend('Maximum slew rate','Slew-rate limit','Location','best');

save_stage98_figure(fig8,output_folder, ...
    'Stage9_8_Actuator_Slew_Rate');

%% 21. FINAL VALIDATION SUMMARY

all_stroke_pass = all(stroke_pass);

all_slew_pass = all(slew_pass);

all_convergence_pass = all(convergence_pass);

all_finite = true;

for c = 1:Ncases

    all_finite = all_finite && ...
        all(isfinite(case_data(c).theta_actual(:))) && ...
        all(isfinite(case_data(c).OPD_thermal_nm(:))) && ...
        all(isfinite(case_data(c).controller.residual_OPD_nm(:)));

end

fprintf('\n====================================================\n');
fprintf(' STAGE 9.8 VALIDATION SUMMARY\n');
fprintf('====================================================\n');

fprintf('All thermal results finite: %s\n', ...
    pass_fail_text_stage98(all_finite));

fprintf('All actuator stroke constraints: %s\n', ...
    pass_fail_text_stage98(all_stroke_pass));

fprintf('All actuator slew constraints: %s\n', ...
    pass_fail_text_stage98(all_slew_pass));

fprintf('All optimisation convergence tests: %s\n', ...
    pass_fail_text_stage98(all_convergence_pass));

fprintf('\nNominal reconstruction difference = %.8e nm\n', ...
    nominal_reconstruction_error_nm);

%% 22. SAVE ALL NUMERICAL RESULTS

save('photothermal_stage9_8_results.mat', ...
    'case_names', ...
    'absorption_multiplier', ...
    'conductivity_multiplier', ...
    'convection_multiplier', ...
    'actual_absorption_percent', ...
    'actual_k', ...
    'actual_h_face', ...
    'time', ...
    'r', ...
    'area', ...
    'weights', ...
    'H', ...
    'stroke_limit_nm', ...
    'slew_rate_limit', ...
    'actuator_tau', ...
    'case_data', ...
    'Summary', ...
    'final_thermal_RMS_nm', ...
    'final_compensated_RMS_nm', ...
    'maximum_thermal_RMS_nm', ...
    'maximum_compensated_RMS_nm', ...
    'correction_percent', ...
    'maximum_command_nm', ...
    'maximum_slew_nm_s', ...
    'converged_percent', ...
    'maximum_KKT_residual', ...
    'stroke_pass', ...
    'slew_pass', ...
    'convergence_pass', ...
    'all_stroke_pass', ...
    'all_slew_pass', ...
    'all_convergence_pass', ...
    'all_finite', ...
    'nominal_reconstruction_error_nm', ...
    'OPD_conversion');

%% 23. COMPLETION

fprintf('\n====================================================\n');
fprintf(' STAGE 9.8 COMPLETED\n');
fprintf('====================================================\n');

fprintf('Results saved to:\n');
fprintf('photothermal_stage9_8_results.mat\n');

fprintf('\nFigures saved in:\n%s\n',output_folder);

fprintf('\nEight figures saved as editable FIG and 300-DPI PNG.\n');

fprintf('\n====================================================\n');


%% ================================================================
% LOCAL FUNCTION 1: PIECEWISE THERMAL SIMULATION
%% ================================================================

function theta_history = simulate_thermal_case_stage98( ...
    A,B,theta_initial,time,input_breaks,input_power,options)

    Ntime = numel(time);

    Nradial = numel(theta_initial);

    theta_history = zeros(Ntime,Nradial);

    current_state = theta_initial(:);

    Nsegments = numel(input_power);

    for s = 1:Nsegments

        segment_start = input_breaks(s);

        segment_end = input_breaks(s+1);

        if s == 1

            indices = find( ...
                time >= segment_start & time <= segment_end);

        else

            indices = find( ...
                time > segment_start & time <= segment_end);

        end

        requested_times = time(indices);

        % Include the segment boundaries explicitly.
        solver_times = unique([ ...
            segment_start; ...
            requested_times; ...
            segment_end]);

        % The absorbed power is constant within each segment.
        Pabs = input_power(s);

        [solver_time,solver_state] = ode15s( ...
            @(t,x) A*x+B*Pabs, ...
            solver_times, ...
            current_state, ...
            options);

        if ~isempty(indices)

            sampled_state = interp1( ...
                solver_time,solver_state,requested_times,'linear');

            theta_history(indices,:) = sampled_state;

        end

        current_state = solver_state(end,:)';

    end

    if any(~isfinite(theta_history(:)))
        error('Thermal simulation produced invalid values.');
    end

end


%% ================================================================
% LOCAL FUNCTION 2: STAGE 9.6 CONTROLLER
%% ================================================================

function result = run_controller_stage98( ...
    OPD_thermal_nm,time,H,weights,Q,Bopt, ...
    stroke_limit_nm,slew_rate_limit,actuator_tau, ...
    maximum_iterations,optimisation_tolerance)

    [Ntime,Nradial] = size(OPD_thermal_nm);

    Nactuators = size(H,2);

    thermal_RMS_nm = sqrt((OPD_thermal_nm.^2)*weights);

    target_history = zeros(Nactuators,Ntime);

    command_history = zeros(Nactuators,Ntime);

    residual_OPD_nm = zeros(Ntime,Nradial);

    compensated_RMS_nm = zeros(Ntime,1);

    optimisation_iterations = zeros(Ntime,1);

    optimisation_converged = false(Ntime,1);

    KKT_residual = zeros(Ntime,1);

    slew_history_nm_s = zeros(Nactuators,Ntime-1);

    actuator_state = zeros(Nactuators,1);

    previous_target = zeros(Nactuators,1);

    for j = 1:Ntime

        OPD_now = OPD_thermal_nm(j,:)';

        gradient_linear = Bopt*OPD_now;

        [target,iterations,converged,kkt] = ...
            bounded_quadratic_active_set_stage98( ...
            Q, ...
            gradient_linear, ...
            previous_target, ...
            stroke_limit_nm, ...
            maximum_iterations, ...
            optimisation_tolerance);

        target_history(:,j) = target;

        previous_target = target;

        optimisation_iterations(j) = iterations;

        optimisation_converged(j) = converged;

        KKT_residual(j) = kkt;

        if j > 1

            dt = time(j)-time(j-1);

            dynamic_fraction = 1-exp(-dt/actuator_tau);

            desired_change = dynamic_fraction* ...
                (target-actuator_state);

            maximum_change_this_step = slew_rate_limit*dt;

            actual_change = min( ...
                max(desired_change,-maximum_change_this_step), ...
                maximum_change_this_step);

            actuator_state = actuator_state+actual_change;

            actuator_state = min( ...
                max(actuator_state,-stroke_limit_nm), ...
                stroke_limit_nm);

            slew_history_nm_s(:,j-1) = actual_change/dt;

        end

        command_history(:,j) = actuator_state;

        mirror_OPD = H*actuator_state;

        mirror_OPD = mirror_OPD-sum(weights.*mirror_OPD);

        residual = OPD_now+mirror_OPD;

        residual = residual-sum(weights.*residual);

        residual_OPD_nm(j,:) = residual';

        compensated_RMS_nm(j) = ...
            sqrt(sum(weights.*residual.^2));

    end

    result.time = time;

    result.thermal_RMS_nm = thermal_RMS_nm;

    result.target_history = target_history;

    result.command_history = command_history;

    result.residual_OPD_nm = residual_OPD_nm;

    result.compensated_RMS_nm = compensated_RMS_nm;

    result.optimisation_iterations = optimisation_iterations;

    result.optimisation_converged = optimisation_converged;

    result.KKT_residual = KKT_residual;

    result.slew_history_nm_s = slew_history_nm_s;

end


%% ================================================================
% LOCAL FUNCTION 3: BOX-CONSTRAINED ACTIVE-SET OPTIMISER
% Same algorithm as Stage 9.6.
%% ================================================================

function [x,iterations,converged,kkt_residual] = ...
    bounded_quadratic_active_set_stage98( ...
    Q,g,x0,stroke,max_iter,tolerance)

    n = numel(g);

    g = g(:);

    x = min(max(x0(:),-stroke),stroke);

    % Active status:
    %  0 = free
    % -1 = lower bound
    % +1 = upper bound

    active = zeros(n,1);

    converged = false;

    gradient_scale = max([ ...
        1, ...
        norm(g,inf), ...
        norm(Q*x,inf)]);

    kkt_tolerance = tolerance*gradient_scale;

    bound_tolerance = 1e-10*max(1,stroke);

    for iterations = 1:max_iter

        free = find(active == 0);

        fixed = find(active ~= 0);

        candidate = x;

        if ~isempty(free)

            if isempty(fixed)

                rhs = -g(free);

            else

                rhs = -(g(free)+Q(free,fixed)*x(fixed));

            end

            candidate(free) = Q(free,free)\rhs;

        end

        direction = candidate-x;

        alpha = 1;

        hit_variable = 0;

        hit_bound = 0;

        for j = free'

            if direction(j) > 0 && ...
                    candidate(j) > stroke+bound_tolerance

                alpha_j = (stroke-x(j))/direction(j);

                if alpha_j < alpha

                    alpha = alpha_j;

                    hit_variable = j;

                    hit_bound = stroke;

                end

            elseif direction(j) < 0 && ...
                    candidate(j) < -stroke-bound_tolerance

                alpha_j = (-stroke-x(j))/direction(j);

                if alpha_j < alpha

                    alpha = alpha_j;

                    hit_variable = j;

                    hit_bound = -stroke;

                end

            end

        end

        if hit_variable ~= 0

            alpha = max(0,min(1,alpha));

            x = x+alpha*direction;

            x(hit_variable) = hit_bound;

            if hit_bound > 0

                active(hit_variable) = 1;

            else

                active(hit_variable) = -1;

            end

            continue;

        end

        x = candidate;

        x = min(max(x,-stroke),stroke);

        gradient = Q*x+g;

        release_variable = 0;

        largest_violation = kkt_tolerance;

        for j = 1:n

            if active(j) == -1

                violation = -gradient(j);

            elseif active(j) == 1

                violation = gradient(j);

            else

                continue;

            end

            if violation > largest_violation

                largest_violation = violation;

                release_variable = j;

            end

        end

        if release_variable ~= 0

            active(release_variable) = 0;

            continue;

        end

        free = find(active == 0);

        if isempty(free)

            free_gradient = 0;

        else

            free_gradient = norm(gradient(free),inf);

        end

        if free_gradient <= kkt_tolerance

            converged = true;

            break;

        end

    end

    x = min(max(x,-stroke),stroke);

    gradient = Q*x+g;

    projected_gradient = zeros(n,1);

    for j = 1:n

        if x(j) <= -stroke+bound_tolerance

            projected_gradient(j) = min(gradient(j),0);

        elseif x(j) >= stroke-bound_tolerance

            projected_gradient(j) = max(gradient(j),0);

        else

            projected_gradient(j) = gradient(j);

        end

    end

    kkt_residual = norm(projected_gradient,inf);

    converged = kkt_residual <= kkt_tolerance;

end


%% ================================================================
% LOCAL FUNCTION 4: SAVE FIGURES
%% ================================================================

function save_stage98_figure(fig,folder,filename)

    savefig(fig,fullfile(folder,[filename '.fig']));

    exportgraphics(fig, ...
        fullfile(folder,[filename '.png']), ...
        'Resolution',300);

end


%% ================================================================
% LOCAL FUNCTION 5: PASS/FAIL TEXT
%% ================================================================

function result = pass_fail_text_stage98(condition)

    if condition

        result = 'PASS';

    else

        result = 'FAIL';

    end

end
