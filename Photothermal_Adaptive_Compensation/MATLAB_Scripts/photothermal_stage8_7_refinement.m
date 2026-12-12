
clc;
clear;
close all;

%% =========================================================
% STAGE 8.7: DYNAMIC TIME-RESOLUTION REFINEMENT
%
% Re-solves the thermal model at finer output intervals.
% Recalculates constrained DM commands at every sample.
% Models first-order actuator response.
%
% ==========================================================

fprintf('\n========================================\n');
fprintf(' STAGE 8.7: TIME-RESOLUTION REFINEMENT\n');
fprintf('========================================\n');

%% 1. LOAD DEFORMABLE MIRROR MODEL

load('photothermal_stage8_2_results.mat','F');

fprintf('\nDeformable mirror model loaded.\n');

%% 2. PHYSICAL PARAMETERS

rho = 2200;
cp = 703;
k = 1.38;

D = 0.050;
R = D/2;
L = 0.005;

Tamb = 293.15;

Pin = 10;
w = 5e-3;

n0 = 1.45;
dn_dT = 1e-5;
alpha = 0.55e-6;

h = 8;
h_edge = 8;

epsilon = 0.85;
sigma = 5.670374e-8;

hrad = 4*epsilon*sigma*Tamb^3;

h_face = h + hrad;
h_edge_total = h_edge + hrad;

%% 3. RADIAL GRID

N = 201;

dr = R/N;

r_faces = (0:N)'*dr;

r = (r_faces(1:end-1)+r_faces(2:end))/2;

area = pi*(r_faces(2:end).^2-r_faces(1:end-1).^2);

weights = area/sum(area);

sqrt_weights = sqrt(weights);

%% 4. DEFORMABLE MIRROR PARAMETERS

[N_F,M] = size(F);

if N_F ~= N
    error('Influence matrix radial dimension does not match.');
end

stroke_limit_nm = 75;

tau = 1;

lower_bound = -stroke_limit_nm*ones(M,1);
upper_bound =  stroke_limit_nm*ones(M,1);

% Weighted least-squares matrix
C = (2*F).*sqrt_weights;

options = optimoptions('lsqlin',...
    'Display','off',...
    'OptimalityTolerance',1e-10,...
    'StepTolerance',1e-12);

%% 5. ABSORPTION SCHEDULE

absorption_values = [0.001 0.005 0.010];

time_intervals = [0 500; 500 1000; 1000 1500];

%% 6. TIME-RESOLUTION SETTINGS

dt_values = [0.1 0.05 0.025];

number_of_cases = length(dt_values);

maximum_RMS_nm = zeros(number_of_cases,1);

final_RMS_nm = zeros(number_of_cases,1);

maximum_command_nm = zeros(number_of_cases,1);

time_results = cell(number_of_cases,1);

RMS_results = cell(number_of_cases,1);

correction_results = cell(number_of_cases,1);

%% 7. MAIN REFINEMENT LOOP

for j = 1:number_of_cases

    dt = dt_values(j);

    fprintf('\n========================================\n');
    fprintf('Sampling interval = %.3f seconds\n',dt);
    fprintf('========================================\n');

    %% 7A. SOLVE THERMAL MODEL

    T_initial = Tamb*ones(N,1);

    T_all = [];
    time_all = [];

    for segment = 1:3

        t_start = time_intervals(segment,1);
        t_end = time_intervals(segment,2);

        Aabs = absorption_values(segment);

        % Gaussian laser intensity
        I = (2*Pin/(pi*w^2))*exp(-2*r.^2/w^2);

        q_abs = Aabs*I;

        % Exact output sampling within each absorption segment
        tspan = (t_start:dt:t_end)';

        thermal_options = odeset( ...
            'RelTol',1e-7,...
            'AbsTol',1e-9);

        [t_segment,T_segment] = ode15s( ...
            @(t,T) radial_rhs_refinement( ...
                t,T,N,dr,r_faces,area,q_abs,k,L,...
                rho,cp,h_face,h_edge_total,R,Tamb),...
            tspan,T_initial,thermal_options);

        % Carry final temperature into next segment
        T_initial = T_segment(end,:).';

        if segment == 1

            time_all = t_segment;
            T_all = T_segment;

        else

            % Remove duplicated transition time
            time_all = [time_all; t_segment(2:end)];

            T_all = [T_all; T_segment(2:end,:)];

        end

    end

    number_of_times = length(time_all);

    fprintf('Number of thermal samples = %d\n',...
        number_of_times);

    %% 7B. CALCULATE TIME-DEPENDENT OPD

    delta_T = T_all-Tamb;

    OPD_total_nm = ...
        L*(dn_dT+n0*alpha).*delta_T*1e9;

    % Remove area-weighted piston at every time
    OPD_piston_nm = OPD_total_nm*weights;

    OPD_nm = OPD_total_nm-OPD_piston_nm;

    %% 7C. DYNAMIC ACTUATOR RESPONSE

    actual_commands_nm = zeros(M,number_of_times);

    RMS_before_nm = zeros(number_of_times,1);

    RMS_after_nm = zeros(number_of_times,1);

    correction = zeros(number_of_times,1);

    % Initial actuator command
    current_OPD = OPD_nm(1,:).';

    d = -sqrt_weights.*current_OPD;

    initial_command = lsqlin( ...
        C,d,[],[],[],[],...
        lower_bound,upper_bound,[],options);

    actual_commands_nm(:,1) = initial_command;

    max_command = 0;

    fprintf('Calculating constrained actuator response...\n');

    for m = 1:number_of_times

        current_OPD = OPD_nm(m,:).';

        RMS_before_nm(m) = sqrt( ...
            sum(weights.*current_OPD.^2));

        % Calculate ideal command for this thermal state
        d = -sqrt_weights.*current_OPD;

        [command,~,~,exitflag] = lsqlin( ...
            C,d,[],[],[],[],...
            lower_bound,upper_bound,[],options);

        if exitflag <= 0
            warning('Optimization issue at sample %d.',m);
        end

        if m > 1

            local_dt = time_all(m)-time_all(m-1);

            response_factor = 1-exp(-local_dt/tau);

            actual_commands_nm(:,m) = ...
                actual_commands_nm(:,m-1) + ...
                (command-actual_commands_nm(:,m-1))*...
                response_factor;

        end

        % Actual mirror displacement
        mirror_shape = F*actual_commands_nm(:,m);

        % Residual OPD
        residual = current_OPD+2*mirror_shape;

        RMS_after_nm(m) = sqrt( ...
            sum(weights.*residual.^2));

        if RMS_before_nm(m) > 1e-12

            correction(m) = ...
                (1-RMS_after_nm(m)/RMS_before_nm(m))*100;

        else

            correction(m) = 0;

        end

        max_command = max(max_command,...
            max(abs(actual_commands_nm(:,m))));

    end

    %% 7D. SAVE CASE RESULTS

    maximum_RMS_nm(j) = max(RMS_after_nm);

    final_RMS_nm(j) = RMS_after_nm(end);

    maximum_command_nm(j) = max_command;

    time_results{j} = time_all;

    RMS_results{j} = RMS_after_nm;

    correction_results{j} = correction;

    fprintf('\n========== RESULTS ==========\n');

    fprintf('Sampling interval = %.3f s\n',dt);

    fprintf('Maximum residual RMS OPD = %.6f nm\n',...
        maximum_RMS_nm(j));

    fprintf('Final residual RMS OPD = %.6f nm\n',...
        final_RMS_nm(j));

    fprintf('Maximum actuator displacement = %.6f nm\n',...
        maximum_command_nm(j));

    fprintf('Final correction = %.4f %%\n',...
        correction(end));

    % Release large arrays before next case
    clear T_all OPD_total_nm OPD_piston_nm OPD_nm
    clear actual_commands_nm

end

%% 8. CONVERGENCE COMPARISON

fprintf('\n========================================\n');
fprintf(' STAGE 8.7 REFINEMENT SUMMARY\n');
fprintf('========================================\n');

fprintf('dt(s)    Maximum RMS(nm)    Final RMS(nm)\n');

for j = 1:number_of_cases

    fprintf('%.2f       %.6f          %.6f\n',...
        dt_values(j),...
        maximum_RMS_nm(j),...
        final_RMS_nm(j));

end

%% 9. RELATIVE DIFFERENCES

fprintf('\n========== SUCCESSIVE REFINEMENT ==========\n');

for j = 1:number_of_cases-1

    difference = abs( ...
        maximum_RMS_nm(j)-maximum_RMS_nm(j+1));

    relative_difference = ...
        difference/maximum_RMS_nm(j+1)*100;

    fprintf('%.2f s to %.2f s: %.4f %% difference\n',...
        dt_values(j),dt_values(j+1),relative_difference);

end

%% 10. CHECK CONVERGENCE CRITERION

last_difference = abs( ...
    maximum_RMS_nm(end-1)-maximum_RMS_nm(end));

last_relative_difference = ...
    last_difference/maximum_RMS_nm(end)*100;

fprintf('\nFinal refinement difference = %.4f %%\n',...
    last_relative_difference);

if last_relative_difference < 2

    fprintf('Convergence criterion satisfied (< 2%%).\n');

else

    fprintf('Convergence criterion NOT yet satisfied.\n');

end

%% 11. FIGURE 1: RMS COMPARISON

fig1 = figure('Name','Stage8_7_Refined_RMS');

hold on;

for j = 1:number_of_cases

    plot(time_results{j},RMS_results{j},...
        'LineWidth',1.5);

end

xlabel('Time (s)');
ylabel('Residual RMS OPD (nm)');

title('Dynamic RMS OPD at Refined Sampling Intervals');

legend('0.5 s','0.25 s','0.1 s',...
    'Location','best');

grid on;
hold off;

%% 12. FIGURE 2: MAXIMUM RMS COMPARISON

fig2 = figure('Name','Stage8_7_Refined_Maximum_RMS');

plot(dt_values,maximum_RMS_nm,...
    '-o','LineWidth',2,'MarkerSize',8);

set(gca,'XDir','reverse');

xlabel('Sampling interval (s)');
ylabel('Maximum residual RMS OPD (nm)');

title('Maximum RMS OPD vs Sampling Interval');

grid on;

%% 13. FIGURE 3: FINAL RMS COMPARISON

fig3 = figure('Name','Stage8_7_Refined_Final_RMS');

plot(dt_values,final_RMS_nm,...
    '-s','LineWidth',2,'MarkerSize',8);

set(gca,'XDir','reverse');

xlabel('Sampling interval (s)');
ylabel('Final residual RMS OPD (nm)');

title('Final RMS OPD vs Sampling Interval');

grid on;

%% 14. FIGURE 4: CONVERGENCE DIFFERENCE

relative_differences = zeros(number_of_cases-1,1);

for j = 1:number_of_cases-1

    relative_differences(j) = ...
        abs(maximum_RMS_nm(j)-maximum_RMS_nm(j+1))...
        /maximum_RMS_nm(j+1)*100;

end

fig4 = figure('Name','Stage8_7_Refinement_Difference');

plot(1:length(relative_differences),...
    relative_differences,...
    '-o','LineWidth',2,'MarkerSize',8);

hold on;

yline(2,'--','2% convergence criterion');

xlabel('Successive refinement comparison');
ylabel('Relative difference (%)');

title('Maximum RMS OPD Refinement Difference');

xticks(1:2);
xticklabels({'0.1 to 0.05 s','0.05 to 0.025 s'});
grid on;
hold off;

%% 15. SAVE FIGURES

figureFolder = fullfile(pwd,'Stage8_7_Refinement_Figures');

if ~exist(figureFolder,'dir')
    mkdir(figureFolder);
end

figureHandles = [fig1 fig2 fig3 fig4];

figureNames = {
    'Stage8_7_Refined_RMS'
    'Stage8_7_Refined_Maximum_RMS'
    'Stage8_7_Refined_Final_RMS'
    'Stage8_7_Refinement_Difference'
};

for i = 1:length(figureHandles)

    savefig(figureHandles(i),...
        fullfile(figureFolder,[figureNames{i},'.fig']));

    exportgraphics(figureHandles(i),...
        fullfile(figureFolder,[figureNames{i},'.png']),...
        'Resolution',300);

    fprintf('Saved figure: %s\n',figureNames{i});

end

%% 16. SAVE RESULTS

save('photothermal_stage8_7_refinement_results.mat',...
    'dt_values',...
    'maximum_RMS_nm',...
    'final_RMS_nm',...
    'maximum_command_nm',...
    'time_results',...
    'RMS_results',...
    'correction_results',...
    'last_relative_difference');

fprintf('\nStage 8.7 refinement results saved successfully.\n');

fprintf('========================================\n');

%% =========================================================
% LOCAL FUNCTION: RADIAL THERMAL MODEL
% ==========================================================

function dTdt = radial_rhs_refinement( ...
    ~,T,N,dr,r_faces,area,q_abs,k,L,...
    rho,cp,h_face,h_edge_total,R,Tamb)

    dTdt = zeros(N,1);

    for i = 1:N

        Q_laser = q_abs(i)*area(i);

        Q_face = 2*h_face*(T(i)-Tamb)*area(i);

        Q_radial = 0;

        if i > 1

            Q_left = k*L*2*pi*r_faces(i)*...
                (T(i-1)-T(i))/dr;

            Q_radial = Q_radial+Q_left;

        end

        if i < N

            Q_right = k*L*2*pi*r_faces(i+1)*...
                (T(i+1)-T(i))/dr;

            Q_radial = Q_radial+Q_right;

        end

        Q_edge = 0;

        if i == N

            Q_edge = h_edge_total*2*pi*R*L*...
                (T(i)-Tamb);

        end

        thermal_capacity = rho*cp*L*area(i);

        dTdt(i) = ...
            (Q_laser+Q_radial-Q_face-Q_edge)...
            /thermal_capacity;

    end

end
