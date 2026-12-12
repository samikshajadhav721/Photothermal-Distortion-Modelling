
%% ================================================================
% STAGE 9.6: DYNAMIC CONSTRAINED ADAPTIVE COMPENSATION
%
% Project:
% Photothermal Distortion Modelling and Adaptive Compensation
% in Precision Optical Components
%
% INPUT:
% Stage 9.5 Simulink-generated thermal OPD
% Stage 8.13 validated actuator influence matrix and optimiser
%
% CONTROLLER:
% Box-constrained quadratic optimisation using active-set method
%
% PHYSICAL CONSTRAINTS:
% 9 actuators
% Stroke       = +/-75 nm
% Slew rate    = 5 nm/s
% Time constant = 1 second
%
% IMPORTANT:
% The Simulink time vector is variable-step.
% Actual time intervals are used for actuator dynamics.
%
% OUTPUT:
% Thermal and compensated RMS OPD histories
% Actuator command histories
% Residual OPD profiles
% KKT convergence diagnostics
% Stroke and slew-rate verification
% MAT results
% Editable FIG and 300-DPI PNG figures
%% ================================================================

clc;
close all;

fprintf('\n============================================\n');
fprintf(' STAGE 9.6: DYNAMIC ADAPTIVE COMPENSATION\n');
fprintf('============================================\n');

%% 1. LOAD INPUT DATA

file95 = 'photothermal_stage9_5_results.mat';
file813 = 'photothermal_stage8_13_results.mat';

if ~isfile(file95)
    error('Cannot find Stage 9.5 results file.');
end

if ~isfile(file813)
    error('Cannot find Stage 8.13 results file.');
end

S95 = load(file95);
S13 = load(file813);

required95 = {'time','r','area','OPD_nm'};
required813 = {'H','stroke_limit_nm','slew_rate_limit', ...
    'actuator_tau','maximum_iterations', ...
    'optimisation_tolerance'};

for q = 1:numel(required95)
    if ~isfield(S95,required95{q})
        error('Missing Stage 9.5 variable: %s',required95{q});
    end
end

for q = 1:numel(required813)
    if ~isfield(S13,required813{q})
        error('Missing Stage 8.13 variable: %s',required813{q});
    end
end

time = S95.time(:);
r = S95.r(:);
area = S95.area(:);
OPD_thermal_nm = S95.OPD_nm;

H = S13.H;

stroke_limit_nm = S13.stroke_limit_nm;
slew_rate_limit = S13.slew_rate_limit;
actuator_tau = S13.actuator_tau;

maximum_iterations = S13.maximum_iterations;
optimisation_tolerance = S13.optimisation_tolerance;

%% 2. VERIFY DIMENSIONS AND COMPATIBILITY

[Ntime,Nradial] = size(OPD_thermal_nm);

[Nradial_H,Nactuators] = size(H);

if Nradial ~= Nradial_H
    error('OPD and actuator influence matrix dimensions do not match.');
end

if numel(r) ~= Nradial || numel(area) ~= Nradial
    error('Radial grid or area vector dimensions are incorrect.');
end

if numel(time) ~= Ntime
    error('Time vector does not match OPD data.');
end

if norm(r-S13.r(:)) > 1e-12
    error('Radial grids do not match.');
end

if any(diff(time) <= 0)
    error('Time vector must be strictly increasing.');
end

weights = area/sum(area);

fprintf('\n========== MODEL DIMENSIONS ==========\n');

fprintf('Radial cells = %d\n',Nradial);
fprintf('Actuators = %d\n',Nactuators);
fprintf('Time samples = %d\n',Ntime);
fprintf('Simulation duration = %.4f seconds\n', ...
    time(end)-time(1));

fprintf('Minimum time interval = %.6f seconds\n', ...
    min(diff(time)));

fprintf('Maximum time interval = %.6f seconds\n', ...
    max(diff(time)));

%% 3. VERIFY INPUT OPD

% Remove any small numerical piston offset.

OPD_thermal_nm = OPD_thermal_nm - ...
    (OPD_thermal_nm*weights)*ones(1,Nradial);

thermal_RMS_nm = sqrt((OPD_thermal_nm.^2)*weights);

fprintf('\n========== THERMAL OPD ==========\n');

fprintf('Initial RMS OPD = %.6f nm\n',thermal_RMS_nm(1));

fprintf('Final RMS OPD = %.6f nm\n',thermal_RMS_nm(end));

fprintf('Maximum RMS OPD = %.6f nm\n',max(thermal_RMS_nm));

%% 4. BUILD WEIGHTED OPTIMISATION MATRICES

% Mirror OPD:
%
% OPD_mirror = H*u
%
% Residual:
%
% OPD_residual = OPD_thermal + H*u
%
% Objective:
%
% J(u) = 0.5*(OPD_thermal + H*u)' ...
%              * W * (OPD_thermal + H*u)
%
% Quadratic form:
%
% Q = H'*W*H
% g = H'*W*OPD_thermal

weighted_H = weights.*H;

Q = H'*weighted_H;

Q = 0.5*(Q+Q');

B = H'.*weights';

if min(eig(Q)) <= 0
    error('Optimisation matrix Q is not positive definite.');
end

fprintf('\n========== OPTIMISATION MATRICES ==========\n');

fprintf('H dimensions = %d x %d\n',size(H,1),size(H,2));

fprintf('Q dimensions = %d x %d\n',size(Q,1),size(Q,2));

fprintf('Condition number of Q = %.6f\n',cond(Q));

%% 5. ACTUATOR PARAMETERS

maximum_actuator_change = ...
    slew_rate_limit;

fprintf('\n========== ACTUATOR PARAMETERS ==========\n');

fprintf('Stroke limit = +/- %.3f nm\n',stroke_limit_nm);

fprintf('Slew-rate limit = %.3f nm/s\n',slew_rate_limit);

fprintf('Actuator time constant = %.3f s\n',actuator_tau);

fprintf('Maximum optimisation iterations = %d\n', ...
    maximum_iterations);

fprintf('Optimisation tolerance = %.2e\n', ...
    optimisation_tolerance);

%% 6. INITIALISE ACTUATOR AND OPTIMISATION VARIABLES

% target_history:
% Optimisation target for each actuator.
%
% command_history:
% Actual actuator displacement after dynamics and slew limits.

target_history = zeros(Nactuators,Ntime);

command_history = zeros(Nactuators,Ntime);

residual_OPD_nm = zeros(Ntime,Nradial);

compensated_RMS_nm = zeros(Ntime,1);

optimisation_iterations = zeros(Ntime,1);

optimisation_converged = false(Ntime,1);

KKT_residual = zeros(Ntime,1);

slew_history_nm_s = zeros(Nactuators,Ntime-1);

% Initial actuator state and warm start.

actuator_state = zeros(Nactuators,1);

previous_target = zeros(Nactuators,1);

%% 7. DYNAMIC ADAPTIVE COMPENSATION LOOP

fprintf('\n============================================\n');
fprintf(' STARTING ADAPTIVE COMPENSATION\n');
fprintf('============================================\n');

for j = 1:Ntime

    %% 7A. CURRENT THERMAL OPD

    OPD_now = OPD_thermal_nm(j,:)';

    %% 7B. OPTIMISATION GRADIENT

    gradient_linear = B*OPD_now;

    %% 7C. BOX-CONSTRAINED ACTIVE-SET OPTIMISATION

    [target,iterations,converged,kkt] = ...
        bounded_quadratic_active_set_stage96( ...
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

    %% 7D. ACTUATOR DYNAMICS

    if j == 1

        dt = 0;

    else

        dt = time(j)-time(j-1);

    end

    if dt > 0

        % Exact discrete response of a first-order actuator.
        %
        % State response:
        %
        % u(k+1) = u(k) + (1-exp(-dt/tau))*(target-u(k))

        dynamic_fraction = 1-exp(-dt/actuator_tau);

        desired_change = dynamic_fraction* ...
            (target-actuator_state);

        % Apply physical slew-rate limit.

        maximum_change_this_step = ...
            slew_rate_limit*dt;

        actual_change = min( ...
            max(desired_change,-maximum_change_this_step), ...
            maximum_change_this_step);

        actuator_state = actuator_state+actual_change;

        % Enforce stroke limits.

        actuator_state = min( ...
            max(actuator_state,-stroke_limit_nm), ...
            stroke_limit_nm);

        slew_history_nm_s(:,j-1) = actual_change/dt;

    end

    command_history(:,j) = actuator_state;

    %% 7E. CALCULATE MIRROR CORRECTION

    mirror_OPD = H*actuator_state;

    % Remove any numerical piston from mirror OPD.

    mirror_OPD = mirror_OPD-sum(weights.*mirror_OPD);

    %% 7F. CALCULATE RESIDUAL OPD

    residual = OPD_now+mirror_OPD;

    % Remove residual piston.

    residual = residual-sum(weights.*residual);

    residual_OPD_nm(j,:) = residual';

    %% 7G. CALCULATE AREA-WEIGHTED RMS

    compensated_RMS_nm(j) = ...
        sqrt(sum(weights.*residual.^2));

    %% 7H. DISPLAY PROGRESS

    if j == 1 || mod(j,50) == 0 || j == Ntime

        fprintf('Sample %d / %d | Time = %.3f s | RMS = %.4f nm\n', ...
            j,Ntime,time(j),compensated_RMS_nm(j));

    end

end

fprintf('\nAdaptive compensation loop completed.\n');

%% 8. FINAL PERFORMANCE RESULTS

final_thermal_RMS_nm = thermal_RMS_nm(end);

final_compensated_RMS_nm = compensated_RMS_nm(end);

if final_thermal_RMS_nm > 0

    correction_percent = ...
        (1-final_compensated_RMS_nm/final_thermal_RMS_nm)*100;

else

    correction_percent = NaN;

end

maximum_command_nm = max(abs(command_history(:)));

maximum_slew_nm_s = max(abs(slew_history_nm_s(:)));

mean_iterations = mean(optimisation_iterations);

maximum_iterations_used = max(optimisation_iterations);

converged_percent = mean(optimisation_converged)*100;

maximum_KKT_residual = max(KKT_residual);

%% 9. PHYSICAL CONSTRAINT VERIFICATION

stroke_pass = maximum_command_nm <= stroke_limit_nm+1e-7;

slew_pass = maximum_slew_nm_s <= slew_rate_limit+1e-7;

convergence_pass = all(optimisation_converged);

fprintf('\n============================================\n');
fprintf(' STAGE 9.6 FINAL RESULTS\n');
fprintf('============================================\n');

fprintf('\n========== OPTICAL PERFORMANCE ==========\n');

fprintf('Initial thermal RMS OPD = %.6f nm\n', ...
    thermal_RMS_nm(1));

fprintf('Final thermal RMS OPD = %.6f nm\n', ...
    final_thermal_RMS_nm);

fprintf('Final compensated RMS OPD = %.6f nm\n', ...
    final_compensated_RMS_nm);

fprintf('Correction percentage = %.4f %%\n', ...
    correction_percent);

fprintf('Maximum compensated RMS OPD = %.6f nm\n', ...
    max(compensated_RMS_nm));

fprintf('\n========== ACTUATOR PERFORMANCE ==========\n');

fprintf('Maximum actuator command = %.6f nm\n', ...
    maximum_command_nm);

fprintf('Maximum actuator slew rate = %.6f nm/s\n', ...
    maximum_slew_nm_s);

fprintf('\n========== OPTIMISATION DIAGNOSTICS ==========\n');

fprintf('Mean iterations = %.4f\n',mean_iterations);

fprintf('Maximum iterations used = %d\n', ...
    maximum_iterations_used);

fprintf('Converged samples = %.4f %%\n', ...
    converged_percent);

fprintf('Maximum KKT residual = %.6e\n', ...
    maximum_KKT_residual);

fprintf('\n========== PHYSICAL CONSTRAINTS ==========\n');

fprintf('Stroke constraint: %s\n', ...
    pass_fail_text_stage96(stroke_pass));

fprintf('Slew-rate constraint: %s\n', ...
    pass_fail_text_stage96(slew_pass));

fprintf('Optimisation convergence: %s\n', ...
    pass_fail_text_stage96(convergence_pass));

%% 10. CREATE OUTPUT FOLDER

output_folder = fullfile('Figures','Stage9_6');

if ~exist(output_folder,'dir')
    mkdir(output_folder);
end

%% 11. FIGURE 1: THERMAL AND COMPENSATED RMS OPD

fig1 = figure('Name','Stage 9.6 RMS OPD Comparison', ...
    'Color','w');

plot(time,thermal_RMS_nm,'LineWidth',1.7);

hold on;

plot(time,compensated_RMS_nm,'LineWidth',1.7);

grid on;

xlabel('Time (s)');
ylabel('Area-weighted RMS OPD (nm)');

title('Dynamic Adaptive Compensation Performance');

legend('Uncompensated thermal OPD', ...
    'Compensated residual OPD','Location','best');

save_stage96_figure(fig1,output_folder, ...
    'Stage9_6_RMS_OPD_Comparison');

%% 12. FIGURE 2: ACTUATOR COMMANDS

fig2 = figure('Name','Stage 9.6 Actuator Commands', ...
    'Color','w');

plot(time,command_history','LineWidth',1.0);

hold on;

yline(stroke_limit_nm,'--');

yline(-stroke_limit_nm,'--');

grid on;

xlabel('Time (s)');
ylabel('Actuator displacement (nm)');

title('Nine Actuator Commands');

labels = arrayfun(@(x)sprintf('Actuator %d',x), ...
    1:Nactuators,'UniformOutput',false);

legend([labels,{'Upper stroke limit','Lower stroke limit'}], ...
    'Location','bestoutside');

save_stage96_figure(fig2,output_folder, ...
    'Stage9_6_Actuator_Commands');

%% 13. FIGURE 3: FINAL RADIAL OPD PROFILE

fig3 = figure('Name','Stage 9.6 Final OPD Profile', ...
    'Color','w');

plot(r*1000,OPD_thermal_nm(end,:), ...
    'LineWidth',1.7);

hold on;

plot(r*1000,residual_OPD_nm(end,:), ...
    'LineWidth',1.7);

grid on;

xlabel('Radial position (mm)');
ylabel('Piston-removed OPD (nm)');

title('Final Thermal and Compensated OPD Profiles');

legend('Uncompensated','Compensated','Location','best');

save_stage96_figure(fig3,output_folder, ...
    'Stage9_6_Final_OPD_Profile');

%% 14. FIGURE 4: ACTUATOR SLEW RATE

fig4 = figure('Name','Stage 9.6 Actuator Slew Rate', ...
    'Color','w');

plot(time(2:end),slew_history_nm_s', ...
    'LineWidth',1.0);

hold on;

yline(slew_rate_limit,'--');

yline(-slew_rate_limit,'--');

grid on;

xlabel('Time (s)');
ylabel('Actuator slew rate (nm/s)');

title('Actuator Slew-Rate Verification');

save_stage96_figure(fig4,output_folder, ...
    'Stage9_6_Actuator_Slew_Rate');

%% 15. FIGURE 5: OPTIMISATION CONVERGENCE

fig5 = figure('Name','Stage 9.6 Optimisation Iterations', ...
    'Color','w');

plot(time,optimisation_iterations,'LineWidth',1.5);

grid on;

xlabel('Time (s)');
ylabel('Active-set iterations');

title('Active-Set Optimisation Iterations');

save_stage96_figure(fig5,output_folder, ...
    'Stage9_6_Optimisation_Iterations');

%% 16. FIGURE 6: KKT RESIDUAL

fig6 = figure('Name','Stage 9.6 KKT Residual', ...
    'Color','w');

semilogy(time,max(KKT_residual,eps),'LineWidth',1.5);

grid on;

xlabel('Time (s)');
ylabel('Projected KKT residual');

title('Active-Set Optimisation KKT Residual');

save_stage96_figure(fig6,output_folder, ...
    'Stage9_6_KKT_Residual');

%% 17. SAVE NUMERICAL RESULTS

save('photothermal_stage9_6_results.mat', ...
    'time', ...
    'r', ...
    'area', ...
    'weights', ...
    'H', ...
    'OPD_thermal_nm', ...
    'thermal_RMS_nm', ...
    'target_history', ...
    'command_history', ...
    'residual_OPD_nm', ...
    'compensated_RMS_nm', ...
    'optimisation_iterations', ...
    'optimisation_converged', ...
    'KKT_residual', ...
    'slew_history_nm_s', ...
    'stroke_limit_nm', ...
    'slew_rate_limit', ...
    'actuator_tau', ...
    'final_thermal_RMS_nm', ...
    'final_compensated_RMS_nm', ...
    'correction_percent', ...
    'maximum_command_nm', ...
    'maximum_slew_nm_s', ...
    'mean_iterations', ...
    'maximum_iterations_used', ...
    'converged_percent', ...
    'maximum_KKT_residual', ...
    'stroke_pass', ...
    'slew_pass', ...
    'convergence_pass');

%% 18. COMPLETION

fprintf('\n============================================\n');
fprintf(' STAGE 9.6 COMPLETED\n');
fprintf('============================================\n');

fprintf('Results saved to:\n');
fprintf('photothermal_stage9_6_results.mat\n');

fprintf('\nFigures saved in:\n%s\n',output_folder);

fprintf('\nAll six figures saved as editable FIG and 300-DPI PNG.\n');

fprintf('\n============================================\n');

%% ================================================================
% LOCAL FUNCTION 1: BOX-CONSTRAINED ACTIVE-SET OPTIMISER
%% ================================================================

function [x,iterations,converged,kkt_residual] = ...
    bounded_quadratic_active_set_stage96( ...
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

        %% Solve reduced system

        if ~isempty(free)

            if isempty(fixed)

                rhs = -g(free);

            else

                rhs = -(g(free)+Q(free,fixed)*x(fixed));

            end

            candidate(free) = Q(free,free)\rhs;

        end

        %% Find first bound crossing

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

        %% Activate first encountered bound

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

        %% Accept feasible candidate

        x = candidate;

        x = min(max(x,-stroke),stroke);

        gradient = Q*x+g;

        %% Check active-bound KKT conditions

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

        %% Release most violated constraint

        if release_variable ~= 0

            active(release_variable) = 0;

            continue;

        end

        %% Check free-variable stationarity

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

    %% Final feasibility

    x = min(max(x,-stroke),stroke);

    %% Projected KKT residual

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
% LOCAL FUNCTION 2: SAVE FIGURES
%% ================================================================

function save_stage96_figure(fig,folder,filename)

    savefig(fig,fullfile(folder,[filename '.fig']));

    exportgraphics(fig, ...
        fullfile(folder,[filename '.png']), ...
        'Resolution',300);

end

%% ================================================================
% LOCAL FUNCTION 3: PASS/FAIL TEXT
%% ================================================================

function result = pass_fail_text_stage96(condition)

    if condition

        result = 'PASS';

    else

        result = 'FAIL';

    end

end
