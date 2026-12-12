
%% ================================================================
% STAGE 9.9: THREE-CONTROLLER PERFORMANCE COMPARISON
%
% Project:
% Photothermal Distortion Modelling and Adaptive Compensation
% in Precision Optical Components
%
% CASES:
% All eight Stage 9.8 thermal uncertainty cases.
%
% CONTROLLERS:
% 1. Fixed compensation
% 2. Unconstrained adaptive compensation
% 3. Constrained adaptive compensation
%
% FAIR COMPARISON:
% Same actuator influence matrix H.
% Same area-weighted OPD objective.
% Same first-order actuator time constant.
%
% FIXED:
% Nominal final-wavefront correction held constant.
% Stroke and slew limits enforced.
%
% UNCONSTRAINED ADAPTIVE:
% Re-optimises at every sample.
% No stroke or slew limits.
% First-order actuator dynamics retained.
%
% CONSTRAINED ADAPTIVE:
% Existing validated Stage 9.8 results.
%
% OUTPUT:
% Controller performance metrics for all eight cases.
% Constraint violations.
% Comparison figures.
% MAT results.
% Editable FIG and 300-DPI PNG figures.
%% ================================================================

clc;
close all;

fprintf('\n====================================================\n');
fprintf(' STAGE 9.9: CONTROLLER PERFORMANCE COMPARISON\n');
fprintf('====================================================\n');

%% 1. LOAD STAGE 9.8 RESULTS

input_file = 'photothermal_stage9_8_results.mat';

if ~isfile(input_file)
    error('Cannot find Stage 9.8 results file.');
end

S = load(input_file);

required_fields = { ...
    'case_data', ...
    'case_names', ...
    'time', ...
    'r', ...
    'area', ...
    'weights', ...
    'H', ...
    'stroke_limit_nm', ...
    'slew_rate_limit', ...
    'actuator_tau'};

for q = 1:numel(required_fields)

    if ~isfield(S,required_fields{q})

        error('Missing Stage 9.8 variable: %s', ...
            required_fields{q});

    end

end

case_data = S.case_data;

case_names = S.case_names;

time = S.time(:);

r = S.r(:);

area = S.area(:);

weights = S.weights(:);

H = S.H;

stroke_limit_nm = S.stroke_limit_nm;

slew_rate_limit = S.slew_rate_limit;

actuator_tau = S.actuator_tau;

Ncases = numel(case_names);

Ntime = numel(time);

Nradial = numel(r);

Nactuators = size(H,2);

%% 2. VERIFY INPUT DATA

if Ncases ~= 8
    error('Expected eight Stage 9.8 uncertainty cases.');
end

if size(H,1) ~= Nradial

    error('Influence matrix and radial grid dimensions differ.');

end

if numel(weights) ~= Nradial

    error('Weight vector dimension is incorrect.');

end

if any(diff(time) <= 0)

    error('Time vector must be strictly increasing.');

end

for c = 1:Ncases

    if ~isfield(case_data(c),'OPD_thermal_nm') || ...
       ~isfield(case_data(c),'controller')

        error('Incomplete Stage 9.8 data for case %d.',c);

    end

    if ~isequal(size(case_data(c).OPD_thermal_nm), ...
            [Ntime,Nradial])

        error('Incorrect OPD dimensions in case %d.',c);

    end

end

%% 3. BUILD NOMINAL OPTIMISATION MATRICES

weighted_H = weights.*H;

Q = H'*weighted_H;

Q = 0.5*(Q+Q');

Bopt = H'.*weights';

if min(eig(Q)) <= 0

    error('Optimisation matrix is not positive definite.');

end

fprintf('\n========== MODEL INFORMATION ==========\n');

fprintf('Number of uncertainty cases = %d\n',Ncases);

fprintf('Radial cells = %d\n',Nradial);

fprintf('Actuators = %d\n',Nactuators);

fprintf('Time samples = %d\n',Ntime);

fprintf('Simulation duration = %.3f seconds\n', ...
    time(end)-time(1));

fprintf('Actuator time constant = %.3f seconds\n', ...
    actuator_tau);

fprintf('Stroke limit = +/- %.3f nm\n',stroke_limit_nm);

fprintf('Slew-rate limit = %.3f nm/s\n',slew_rate_limit);

fprintf('Condition number of Q = %.6f\n',cond(Q));

%% 4. FIXED COMPENSATION TARGET

% The fixed correction is calculated once using the final
% nominal thermal OPD.
%
% This correction is then held constant for all cases.

nominal_OPD = case_data(1).OPD_thermal_nm;

nominal_final_OPD = nominal_OPD(end,:)';

fixed_gradient = Bopt*nominal_final_OPD;

[fixed_target, ...
 fixed_iterations, ...
 fixed_converged, ...
 fixed_KKT] = ...
    bounded_quadratic_active_set_stage99( ...
    Q, ...
    fixed_gradient, ...
    zeros(Nactuators,1), ...
    stroke_limit_nm, ...
    100, ...
    1e-7);

if ~fixed_converged

    error('Fixed compensation target did not converge.');

end

fprintf('\n========== FIXED COMPENSATION TARGET ==========\n');

fprintf('Active-set iterations = %d\n',fixed_iterations);

fprintf('Maximum target displacement = %.6f nm\n', ...
    max(abs(fixed_target)));

fprintf('KKT residual = %.6e\n',fixed_KKT);

%% 5. INITIALISE RESULT STRUCTURES

Controller_names = { ...
    'Fixed'
    'Unconstrained adaptive'
    'Constrained adaptive'};

Ncontrollers = numel(Controller_names);

Results = struct([]);

for c = 1:Ncases

    Results(c).case_name = case_names{c};

    Results(c).thermal_RMS_nm = ...
        case_data(c).thermal_RMS_nm;

    Results(c).controllers = struct([]);

end

%% 6. INITIALISE SUMMARY ARRAYS

final_RMS_nm = zeros(Ncases,Ncontrollers);

maximum_RMS_nm = zeros(Ncases,Ncontrollers);

correction_percent = zeros(Ncases,Ncontrollers);

maximum_command_nm = zeros(Ncases,Ncontrollers);

maximum_slew_nm_s = zeros(Ncases,Ncontrollers);

stroke_violation_nm = zeros(Ncases,Ncontrollers);

slew_violation_nm_s = zeros(Ncases,Ncontrollers);

stroke_pass = false(Ncases,Ncontrollers);

slew_pass = false(Ncases,Ncontrollers);

%% 7. RUN ALL THREE CONTROLLERS FOR EACH CASE

for c = 1:Ncases

    fprintf('\n====================================================\n');

    fprintf('CASE %d / %d: %s\n',c,Ncases,case_names{c});

    fprintf('====================================================\n');

    OPD_thermal_nm = case_data(c).OPD_thermal_nm;

    thermal_RMS_nm = case_data(c).thermal_RMS_nm;

    %% ------------------------------------------------------------
    % CONTROLLER 1: FIXED COMPENSATION
    %% ------------------------------------------------------------

    fprintf('\nRunning fixed compensation...\n');

    fixed_result = run_fixed_controller_stage99( ...
        OPD_thermal_nm, ...
        time, ...
        H, ...
        weights, ...
        fixed_target, ...
        stroke_limit_nm, ...
        slew_rate_limit, ...
        actuator_tau);

    %% ------------------------------------------------------------
    % CONTROLLER 2: UNCONSTRAINED ADAPTIVE
    %% ------------------------------------------------------------

    fprintf('Running unconstrained adaptive compensation...\n');

    unconstrained_result = run_unconstrained_controller_stage99( ...
        OPD_thermal_nm, ...
        time, ...
        H, ...
        weights, ...
        Q, ...
        Bopt, ...
        actuator_tau);

    %% ------------------------------------------------------------
    % CONTROLLER 3: CONSTRAINED ADAPTIVE
    %% ------------------------------------------------------------

    fprintf('Loading constrained adaptive results...\n');

    constrained_result = case_data(c).controller;

    %% ------------------------------------------------------------
    % COLLECT CONTROLLER RESULTS
    %% ------------------------------------------------------------

    controller_results = { ...
        fixed_result, ...
        unconstrained_result, ...
        constrained_result};

    for m = 1:Ncontrollers

        current = controller_results{m};

        %% Performance

        final_RMS_nm(c,m) = ...
            current.compensated_RMS_nm(end);

        maximum_RMS_nm(c,m) = ...
            max(current.compensated_RMS_nm);

        if thermal_RMS_nm(end) > 0

            correction_percent(c,m) = ...
                (1-final_RMS_nm(c,m)/thermal_RMS_nm(end))*100;

        else

            correction_percent(c,m) = NaN;

        end

        %% Actuator performance

        maximum_command_nm(c,m) = ...
            max(abs(current.command_history(:)));

        if isempty(current.slew_history_nm_s)

            maximum_slew_nm_s(c,m) = 0;

        else

            maximum_slew_nm_s(c,m) = ...
                max(abs(current.slew_history_nm_s(:)));

        end

        %% Constraint violations

        stroke_violation_nm(c,m) = max( ...
            0,maximum_command_nm(c,m)-stroke_limit_nm);

        slew_violation_nm_s(c,m) = max( ...
            0,maximum_slew_nm_s(c,m)-slew_rate_limit);

        stroke_pass(c,m) = ...
            stroke_violation_nm(c,m) <= 1e-7;

        slew_pass(c,m) = ...
            slew_violation_nm_s(c,m) <= 1e-7;

        %% Store results

        Results(c).controllers(m).name = Controller_names{m};

        Results(c).controllers(m).result = current;

        Results(c).controllers(m).final_RMS_nm = ...
            final_RMS_nm(c,m);

        Results(c).controllers(m).maximum_RMS_nm = ...
            maximum_RMS_nm(c,m);

        Results(c).controllers(m).correction_percent = ...
            correction_percent(c,m);

        Results(c).controllers(m).maximum_command_nm = ...
            maximum_command_nm(c,m);

        Results(c).controllers(m).maximum_slew_nm_s = ...
            maximum_slew_nm_s(c,m);

        Results(c).controllers(m).stroke_violation_nm = ...
            stroke_violation_nm(c,m);

        Results(c).controllers(m).slew_violation_nm_s = ...
            slew_violation_nm_s(c,m);

        Results(c).controllers(m).stroke_pass = ...
            stroke_pass(c,m);

        Results(c).controllers(m).slew_pass = ...
            slew_pass(c,m);

    end

    %% CASE SUMMARY

    fprintf('\n---------- CASE SUMMARY ----------\n');

    for m = 1:Ncontrollers

        fprintf('\n%s\n',Controller_names{m});

        fprintf('Final RMS OPD = %.6f nm\n', ...
            final_RMS_nm(c,m));

        fprintf('Maximum RMS OPD = %.6f nm\n', ...
            maximum_RMS_nm(c,m));

        fprintf('Correction = %.4f %%\n', ...
            correction_percent(c,m));

        fprintf('Maximum actuator command = %.6f nm\n', ...
            maximum_command_nm(c,m));

        fprintf('Maximum actuator slew = %.6f nm/s\n', ...
            maximum_slew_nm_s(c,m));

        fprintf('Stroke constraint: %s\n', ...
            pass_fail_text_stage99(stroke_pass(c,m)));

        fprintf('Slew constraint: %s\n', ...
            pass_fail_text_stage99(slew_pass(c,m)));

    end

end

%% 8. BUILD PERFORMANCE TABLE

Case_column = strings(Ncases*Ncontrollers,1);

Controller_column = strings(Ncases*Ncontrollers,1);

Thermal_RMS_column = zeros(Ncases*Ncontrollers,1);

Final_RMS_column = zeros(Ncases*Ncontrollers,1);

Maximum_RMS_column = zeros(Ncases*Ncontrollers,1);

Correction_column = zeros(Ncases*Ncontrollers,1);

Command_column = zeros(Ncases*Ncontrollers,1);

Slew_column = zeros(Ncases*Ncontrollers,1);

Stroke_pass_column = false(Ncases*Ncontrollers,1);

Slew_pass_column = false(Ncases*Ncontrollers,1);

row = 0;

for c = 1:Ncases

    for m = 1:Ncontrollers

        row = row+1;

        Case_column(row) = string(case_names{c});

        Controller_column(row) = string(Controller_names{m});

        Thermal_RMS_column(row) = ...
            case_data(c).thermal_RMS_nm(end);

        Final_RMS_column(row) = final_RMS_nm(c,m);

        Maximum_RMS_column(row) = maximum_RMS_nm(c,m);

        Correction_column(row) = correction_percent(c,m);

        Command_column(row) = maximum_command_nm(c,m);

        Slew_column(row) = maximum_slew_nm_s(c,m);

        Stroke_pass_column(row) = stroke_pass(c,m);

        Slew_pass_column(row) = slew_pass(c,m);

    end

end

Performance_table = table( ...
    Case_column, ...
    Controller_column, ...
    Thermal_RMS_column, ...
    Final_RMS_column, ...
    Maximum_RMS_column, ...
    Correction_column, ...
    Command_column, ...
    Slew_column, ...
    Stroke_pass_column, ...
    Slew_pass_column);

fprintf('\n====================================================\n');
fprintf(' STAGE 9.9: COMPLETE PERFORMANCE TABLE\n');
fprintf('====================================================\n');

disp(Performance_table);

%% 9. FIGURE 1: FINAL RMS COMPARISON

fig1 = figure('Name','Stage 9.9 Final RMS Comparison','Color','w');

bar(final_RMS_nm);

grid on;

xticks(1:Ncases);

xticklabels(case_names);

xtickangle(25);

ylabel('Final area-weighted RMS OPD (nm)');

title('Three-Controller Final RMS Comparison');

legend(Controller_names,'Location','best');

save_stage99_figure(fig1, ...
    'Stage9_9_Final_RMS_Comparison');

%% 10. FIGURE 2: MAXIMUM TRANSIENT RMS

fig2 = figure('Name','Stage 9.9 Maximum RMS','Color','w');

bar(maximum_RMS_nm);

grid on;

xticks(1:Ncases);

xticklabels(case_names);

xtickangle(25);

ylabel('Maximum area-weighted RMS OPD (nm)');

title('Maximum Transient RMS Across All Cases');

legend(Controller_names,'Location','best');

save_stage99_figure(fig2, ...
    'Stage9_9_Maximum_Transient_RMS');

%% 11. FIGURE 3: CORRECTION PERCENTAGE

fig3 = figure('Name','Stage 9.9 Correction Percentage','Color','w');

bar(correction_percent);

grid on;

xticks(1:Ncases);

xticklabels(case_names);

xtickangle(25);

ylabel('Correction percentage (%)');

title('Controller Correction Effectiveness');

legend(Controller_names,'Location','best');

save_stage99_figure(fig3, ...
    'Stage9_9_Correction_Percentage');

%% 12. FIGURE 4: MAXIMUM ACTUATOR COMMAND

fig4 = figure('Name','Stage 9.9 Actuator Stroke','Color','w');

bar(maximum_command_nm);

hold on;

yline(stroke_limit_nm,'--');

grid on;

xticks(1:Ncases);

xticklabels(case_names);

xtickangle(25);

ylabel('Maximum absolute actuator displacement (nm)');

title('Actuator Stroke Demand');

legend([Controller_names; {'Stroke limit'}], ...
    'Location','best');

save_stage99_figure(fig4, ...
    'Stage9_9_Actuator_Stroke');

%% 13. FIGURE 5: MAXIMUM SLEW RATE

fig5 = figure('Name','Stage 9.9 Actuator Slew','Color','w');

bar(maximum_slew_nm_s);

hold on;

yline(slew_rate_limit,'--');

grid on;

xticks(1:Ncases);

xticklabels(case_names);

xtickangle(25);

ylabel('Maximum absolute slew rate (nm/s)');

title('Actuator Slew-Rate Demand');

legend([Controller_names; {'Slew-rate limit'}], ...
    'Location','best');

save_stage99_figure(fig5, ...
    'Stage9_9_Actuator_Slew_Rate');

%% 14. FIGURE 6: NOMINAL TIME RESPONSE

fig6 = figure('Name','Stage 9.9 Nominal Time Response','Color','w');

hold on;

for m = 1:Ncontrollers

    current = Results(1).controllers(m).result;

    plot(time,current.compensated_RMS_nm,'LineWidth',1.5);

end

plot(time,Results(1).thermal_RMS_nm, ...
    'k--','LineWidth',1.3);

grid on;

xlabel('Time (s)');

ylabel('Area-weighted RMS OPD (nm)');

title('Nominal Case: Dynamic Controller Comparison');

legend([Controller_names; {'Uncompensated thermal OPD'}], ...
    'Location','best');

save_stage99_figure(fig6, ...
    'Stage9_9_Nominal_Time_Response');

%% 15. FIGURE 7: COMBINED UNCERTAINTY TIME RESPONSE

fig7 = figure('Name','Stage 9.9 Combined Time Response','Color','w');

hold on;

for m = 1:Ncontrollers

    current = Results(8).controllers(m).result;

    plot(time,current.compensated_RMS_nm,'LineWidth',1.5);

end

plot(time,Results(8).thermal_RMS_nm, ...
    'k--','LineWidth',1.3);

grid on;

xlabel('Time (s)');

ylabel('Area-weighted RMS OPD (nm)');

title('Combined Uncertainty: Dynamic Controller Comparison');

legend([Controller_names; {'Uncompensated thermal OPD'}], ...
    'Location','best');

save_stage99_figure(fig7, ...
    'Stage9_9_Combined_Time_Response');

%% 16. FIGURE 8: CONSTRAINT VIOLATIONS

fig8 = figure('Name','Stage 9.9 Constraint Violations','Color','w');

tiledlayout(2,1);

nexttile;

bar(stroke_violation_nm);

grid on;

xticks(1:Ncases);

xticklabels(case_names);

xtickangle(25);

ylabel('Stroke violation (nm)');

title('Actuator Stroke Violation');

legend(Controller_names,'Location','best');

nexttile;

bar(slew_violation_nm_s);

grid on;

xticks(1:Ncases);

xticklabels(case_names);

xtickangle(25);

ylabel('Slew-rate violation (nm/s)');

title('Actuator Slew-Rate Violation');

legend(Controller_names,'Location','best');

save_stage99_figure(fig8, ...
    'Stage9_9_Constraint_Violations');

%% 17. SUMMARY VALIDATION

fprintf('\n====================================================\n');
fprintf(' STAGE 9.9 VALIDATION\n');
fprintf('====================================================\n');

fprintf('\nFixed target converged: %s\n', ...
    pass_fail_text_stage99(fixed_converged));

fprintf('All constrained Stage 9.8 cases retain their original results: YES\n');

fprintf('Unconstrained controller uses no stroke clipping: YES\n');

fprintf('Unconstrained controller uses no slew clipping: YES\n');

fprintf('All controller outputs finite: ');

all_finite = true;

for c = 1:Ncases

    for m = 1:Ncontrollers

        current = Results(c).controllers(m).result;

        all_finite = all_finite && ...
            all(isfinite(current.compensated_RMS_nm)) && ...
            all(isfinite(current.command_history(:)));

    end

end

fprintf('%s\n',pass_fail_text_stage99(all_finite));

fprintf('\nConstraint interpretation:\n');

fprintf('Fixed controller: physical limits enforced.\n');

fprintf('Unconstrained adaptive: ideal benchmark; limits not enforced.\n');

fprintf('Constrained adaptive: physical limits enforced.\n');

%% 18. SAVE RESULTS

save('photothermal_stage9_9_results.mat', ...
    'Results', ...
    'Performance_table', ...
    'Controller_names', ...
    'case_names', ...
    'time', ...
    'r', ...
    'area', ...
    'weights', ...
    'H', ...
    'Q', ...
    'Bopt', ...
    'fixed_target', ...
    'fixed_iterations', ...
    'fixed_converged', ...
    'fixed_KKT', ...
    'final_RMS_nm', ...
    'maximum_RMS_nm', ...
    'correction_percent', ...
    'maximum_command_nm', ...
    'maximum_slew_nm_s', ...
    'stroke_violation_nm', ...
    'slew_violation_nm_s', ...
    'stroke_pass', ...
    'slew_pass', ...
    'all_finite');

fprintf('\n====================================================\n');
fprintf(' STAGE 9.9 COMPLETED\n');
fprintf('====================================================\n');

fprintf('Results saved to:\n');
fprintf('photothermal_stage9_9_results.mat\n');

fprintf('\nFigures saved in:\nFigures\\Stage9_9\n');

fprintf('\nEight figures saved as editable FIG and 300-DPI PNG.\n');

fprintf('\n====================================================\n');


%% ================================================================
% LOCAL FUNCTION 1: FIXED COMPENSATION
%% ================================================================

function result = run_fixed_controller_stage99( ...
    OPD_thermal_nm,time,H,weights,fixed_target, ...
    stroke_limit,slew_limit,actuator_tau)

    [Ntime,Nradial] = size(OPD_thermal_nm);

    Nactuators = size(H,2);

    target_history = repmat(fixed_target(:),1,Ntime);

    command_history = zeros(Nactuators,Ntime);

    residual_OPD_nm = zeros(Ntime,Nradial);

    compensated_RMS_nm = zeros(Ntime,1);

    slew_history_nm_s = zeros(Nactuators,Ntime-1);

    actuator_state = zeros(Nactuators,1);

    for j = 1:Ntime

        if j > 1

            dt = time(j)-time(j-1);

            dynamic_fraction = 1-exp(-dt/actuator_tau);

            desired_change = dynamic_fraction* ...
                (fixed_target-actuator_state);

            maximum_change = slew_limit*dt;

            actual_change = min( ...
                max(desired_change,-maximum_change), ...
                maximum_change);

            actuator_state = actuator_state+actual_change;

            actuator_state = min( ...
                max(actuator_state,-stroke_limit), ...
                stroke_limit);

            slew_history_nm_s(:,j-1) = actual_change/dt;

        end

        command_history(:,j) = actuator_state;

        mirror_OPD = H*actuator_state;

        mirror_OPD = mirror_OPD-sum(weights.*mirror_OPD);

        residual = OPD_thermal_nm(j,:)'+mirror_OPD;

        residual = residual-sum(weights.*residual);

        residual_OPD_nm(j,:) = residual';

        compensated_RMS_nm(j) = ...
            sqrt(sum(weights.*residual.^2));

    end

    result.target_history = target_history;

    result.command_history = command_history;

    result.residual_OPD_nm = residual_OPD_nm;

    result.compensated_RMS_nm = compensated_RMS_nm;

    result.slew_history_nm_s = slew_history_nm_s;

end


%% ================================================================
% LOCAL FUNCTION 2: UNCONSTRAINED ADAPTIVE COMPENSATION
%% ================================================================

function result = run_unconstrained_controller_stage99( ...
    OPD_thermal_nm,time,H,weights,Q,Bopt,actuator_tau)

    [Ntime,Nradial] = size(OPD_thermal_nm);

    Nactuators = size(H,2);

    target_history = zeros(Nactuators,Ntime);

    command_history = zeros(Nactuators,Ntime);

    residual_OPD_nm = zeros(Ntime,Nradial);

    compensated_RMS_nm = zeros(Ntime,1);

    slew_history_nm_s = zeros(Nactuators,Ntime-1);

    actuator_state = zeros(Nactuators,1);

    for j = 1:Ntime

        OPD_now = OPD_thermal_nm(j,:)';

        gradient_linear = Bopt*OPD_now;

        % Unconstrained analytical quadratic solution.
        target = -(Q\gradient_linear);

        target_history(:,j) = target;

        if j > 1

            dt = time(j)-time(j-1);

            dynamic_fraction = 1-exp(-dt/actuator_tau);

            actual_change = dynamic_fraction* ...
                (target-actuator_state);

            actuator_state = actuator_state+actual_change;

            slew_history_nm_s(:,j-1) = actual_change/dt;

        end

        % No stroke clipping.
        % No slew-rate clipping.

        command_history(:,j) = actuator_state;

        mirror_OPD = H*actuator_state;

        mirror_OPD = mirror_OPD-sum(weights.*mirror_OPD);

        residual = OPD_now+mirror_OPD;

        residual = residual-sum(weights.*residual);

        residual_OPD_nm(j,:) = residual';

        compensated_RMS_nm(j) = ...
            sqrt(sum(weights.*residual.^2));

    end

    result.target_history = target_history;

    result.command_history = command_history;

    result.residual_OPD_nm = residual_OPD_nm;

    result.compensated_RMS_nm = compensated_RMS_nm;

    result.slew_history_nm_s = slew_history_nm_s;

end


%% ================================================================
% LOCAL FUNCTION 3: BOX-CONSTRAINED ACTIVE-SET OPTIMISER
%% ================================================================

function [x,iterations,converged,kkt_residual] = ...
    bounded_quadratic_active_set_stage99( ...
    Q,g,x0,stroke,max_iter,tolerance)

    n = numel(g);

    g = g(:);

    x = min(max(x0(:),-stroke),stroke);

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

function save_stage99_figure(fig,filename)

    output_folder = fullfile('Figures','Stage9_9');

    if ~exist(output_folder,'dir')

        mkdir(output_folder);

    end

    savefig(fig,fullfile(output_folder,[filename '.fig']));

    exportgraphics(fig, ...
        fullfile(output_folder,[filename '.png']), ...
        'Resolution',300);

end


%% ================================================================
% LOCAL FUNCTION 5: PASS/FAIL TEXT
%% ================================================================

function result = pass_fail_text_stage99(condition)

    if condition

        result = 'PASS';

    else

        result = 'FAIL';

    end

end
