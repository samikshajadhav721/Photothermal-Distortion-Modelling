
clc;
clear;
close all;

%% =========================================================
% STAGE 8.8: ACTUATOR SLEW-RATE LIMITATIONS
%
% Includes:
% 1. Radial thermal model
% 2. Time-dependent absorption
% 3. OPD calculation
% 4. Optimal deformable mirror commands
% 5. First-order actuator response
% 6. Actuator slew-rate limitation
% 7. Stroke limitation
%
% ==========================================================

fprintf('\n========================================\n');
fprintf(' STAGE 8.8: ACTUATOR SLEW-RATE LIMITS\n');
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
    error('Influence matrix dimensions do not match.');
end

stroke_limit_nm = 75;

lower_bound = -stroke_limit_nm*ones(M,1);
upper_bound =  stroke_limit_nm*ones(M,1);

C = (2*F).*sqrt_weights;

options = optimoptions('lsqlin',...
    'Display','off',...
    'OptimalityTolerance',1e-10,...
    'StepTolerance',1e-12);

%% 5. DYNAMIC SIMULATION PARAMETERS

dt = 0.025;

tau = 1;

t_end = 1500;

time_intervals = [0 500; 500 1000; 1000 1500];

absorption_values = [0.001 0.005 0.010];

time = (0:dt:t_end)';

number_of_times = length(time);

slew_rates = [0.5 1 2 5 10];

number_of_cases = length(slew_rates);

fprintf('\n========== MODEL PARAMETERS ==========\n');

fprintf('Number of radial cells = %d\n',N);

fprintf('Number of actuators = %d\n',M);

fprintf('Time step = %.3f seconds\n',dt);

fprintf('Number of time samples = %d\n',number_of_times);

fprintf('Actuator response time = %.2f seconds\n',tau);

fprintf('Stroke limit = +/- %.1f nm\n',stroke_limit_nm);

fprintf('\nSlew-rate cases (nm/s):\n');

disp(slew_rates);

%% 6. SOLVE THERMAL MODEL

fprintf('\nSolving thermal model...\n');

T_initial = Tamb*ones(N,1);

T_all = zeros(number_of_times,N);

for segment = 1:3

    t_start = time_intervals(segment,1);
    t_end_segment = time_intervals(segment,2);

    Aabs = absorption_values(segment);

    I = (2*Pin/(pi*w^2))*exp(-2*r.^2/w^2);

    q_abs = Aabs*I;

    t_segment = (t_start:dt:t_end_segment)';

    thermal_options = odeset(...
        'RelTol',1e-7,...
        'AbsTol',1e-9);

    [t_local,T_local] = ode15s(...
        @(t,T) radial_rhs_stage88(...
        t,T,N,dr,r_faces,area,q_abs,k,L,...
        rho,cp,h_face,h_edge_total,R,Tamb),...
        t_segment,T_initial,thermal_options);

    T_initial = T_local(end,:)';

    if segment == 1

        T_all(1:length(t_local),:) = T_local;

    else

        previous_end = (segment-1)*round(500/dt)+1;

        new_indices = previous_end+1:...
            previous_end+length(t_local)-1;

        T_all(new_indices,:) = T_local(2:end,:);

    end

    fprintf('Thermal segment %d completed.\n',segment);

end

fprintf('Thermal simulation completed.\n');

%% 7. CALCULATE OPTICAL PATH DISTORTION

delta_T = T_all-Tamb;

OPD_total_nm = ...
    L*(dn_dT+n0*alpha).*delta_T*1e9;

OPD_piston_nm = OPD_total_nm*weights;

OPD_nm = OPD_total_nm-OPD_piston_nm;

fprintf('OPD calculation completed.\n');

%% 8. CALCULATE IDEAL ACTUATOR COMMANDS

fprintf('\nCalculating optimal actuator commands...\n');

ideal_commands_nm = zeros(M,number_of_times);

RMS_before_nm = zeros(number_of_times,1);

for j = 1:number_of_times

    current_OPD = OPD_nm(j,:)';

    RMS_before_nm(j) = sqrt(...
        sum(weights.*current_OPD.^2));

    d = -sqrt_weights.*current_OPD;

    [command,~,~,exitflag] = lsqlin(...
        C,d,[],[],[],[],...
        lower_bound,upper_bound,[],options);

    if exitflag <= 0
        warning('Optimization issue at sample %d.',j);
    end

    ideal_commands_nm(:,j) = command;

end

fprintf('Ideal actuator commands calculated.\n');

%% 9. PREALLOCATE RESULTS

actual_commands_nm = zeros(M,number_of_times,number_of_cases);

RMS_after_nm = zeros(number_of_times,number_of_cases);

correction_percentage = zeros(number_of_times,number_of_cases);

maximum_command_nm = zeros(number_of_cases,1);

maximum_actual_slew_nm_s = zeros(number_of_cases,1);

slew_limited_samples = zeros(number_of_cases,1);

%% 10. SIMULATE SLEW-RATE-LIMITED ACTUATORS

fprintf('\nSimulating actuator dynamics...\n');

for c = 1:number_of_cases

    Smax = slew_rates(c);

    fprintf('\nSlew rate = %.2f nm/s\n',Smax);

    % Initially, the mirror is at the ideal first command.
    actual_commands_nm(:,1,c) = ideal_commands_nm(:,1);

    for j = 2:number_of_times

        previous = actual_commands_nm(:,j-1,c);

        target = ideal_commands_nm(:,j-1);

        % First-order actuator response
        response_factor = 1-exp(-dt/tau);

        unconstrained = previous + ...
            (target-previous)*response_factor;

        % Maximum allowable displacement change
        maximum_step = Smax*dt;

        requested_change = unconstrained-previous;

        % Apply slew-rate limitation
        limited_change = max(...
            min(requested_change,maximum_step),...
            -maximum_step);

        % Count samples where slew limit is active
        if any(abs(requested_change) > maximum_step+1e-12)

            slew_limited_samples(c) = ...
                slew_limited_samples(c)+1;

        end

        actual = previous+limited_change;

        % Enforce physical stroke limit
        actual = max(min(actual,upper_bound),lower_bound);

        actual_commands_nm(:,j,c) = actual;

    end

    %% Calculate optical residual

    for j = 1:number_of_times

        actual = actual_commands_nm(:,j,c);

        mirror_shape = F*actual;

        current_OPD = OPD_nm(j,:)';

        residual = current_OPD+2*mirror_shape;

        RMS_after_nm(j,c) = sqrt(...
            sum(weights.*residual.^2));

        if RMS_before_nm(j) > 1e-12

            correction_percentage(j,c) = ...
                (1-RMS_after_nm(j,c)/RMS_before_nm(j))*100;

        end

    end

    %% Calculate actuator performance

    maximum_command_nm(c) = ...
        max(abs(actual_commands_nm(:,:,c)),[],'all');

    actual_slew = diff(actual_commands_nm(:,:,c),1,2)/dt;

    maximum_actual_slew_nm_s(c) = ...
        max(abs(actual_slew),[],'all');

    fprintf('Maximum actual displacement = %.6f nm\n',...
        maximum_command_nm(c));

    fprintf('Maximum actual slew rate = %.6f nm/s\n',...
        maximum_actual_slew_nm_s(c));

    fprintf('Maximum residual RMS OPD = %.6f nm\n',...
        max(RMS_after_nm(:,c)));

    fprintf('Final residual RMS OPD = %.6f nm\n',...
        RMS_after_nm(end,c));

    fprintf('Final correction = %.4f %%\n',...
        correction_percentage(end,c));

    fprintf('Slew-limited samples = %d\n',...
        slew_limited_samples(c));

end

%% 11. FINAL COMPARISON

maximum_RMS_nm = max(RMS_after_nm,[],1)';

final_RMS_nm = RMS_after_nm(end,:)';

final_correction = correction_percentage(end,:)';

fprintf('\n========================================\n');
fprintf(' STAGE 8.8 FINAL COMPARISON\n');
fprintf('========================================\n');

fprintf(['Slew rate   Maximum RMS   Final RMS   ' ...
    'Correction   Max displacement\n']);

for c = 1:number_of_cases

    fprintf('%7.2f     %9.6f    %9.6f    %8.4f %%    %9.4f nm\n',...
        slew_rates(c),...
        maximum_RMS_nm(c),...
        final_RMS_nm(c),...
        final_correction(c),...
        maximum_command_nm(c));

end

%% 12. FIGURE 1: DYNAMIC RMS OPD

fig1 = figure('Name','Stage8_8_Dynamic_RMS');

hold on;

for c = 1:number_of_cases

    plot(time,RMS_after_nm(:,c),'LineWidth',1.4);

end

xlabel('Time (s)');
ylabel('Residual RMS OPD (nm)');

title('Effect of Actuator Slew Rate on RMS OPD');

legend('0.5 nm/s','1 nm/s','2 nm/s',...
    '5 nm/s','10 nm/s','Location','best');

grid on;
hold off;

%% 13. FIGURE 2: MAXIMUM RMS VS SLEW RATE

fig2 = figure('Name','Stage8_8_Maximum_RMS');

plot(slew_rates,maximum_RMS_nm,...
    '-o','LineWidth',2,'MarkerSize',8);

xlabel('Maximum slew rate (nm/s)');
ylabel('Maximum residual RMS OPD (nm)');

title('Maximum RMS OPD vs Actuator Slew Rate');

grid on;

%% 14. FIGURE 3: FINAL RMS VS SLEW RATE

fig3 = figure('Name','Stage8_8_Final_RMS');

plot(slew_rates,final_RMS_nm,...
    '-s','LineWidth',2,'MarkerSize',8);

xlabel('Maximum slew rate (nm/s)');
ylabel('Final residual RMS OPD (nm)');

title('Final RMS OPD vs Actuator Slew Rate');

grid on;

%% 15. FIGURE 4: COMMAND VS ACTUAL DISPLACEMENT

% First actuator, slowest slew-rate case

fig4 = figure('Name','Stage8_8_Command_vs_Actual');

plot(time,ideal_commands_nm(1,:),...
    'k--','LineWidth',1.5);

hold on;

plot(time,actual_commands_nm(1,:,1),...
    'LineWidth',1.5);

plot(time,actual_commands_nm(1,:,5),...
    'LineWidth',1.5);

xlabel('Time (s)');
ylabel('Actuator displacement (nm)');

title('Commanded and Actual Actuator Displacement');

legend('Ideal command','0.5 nm/s','10 nm/s',...
    'Location','best');

grid on;
hold off;

%% 16. FIGURE 5: CORRECTION PERCENTAGE

fig5 = figure('Name','Stage8_8_Correction');

hold on;

for c = 1:number_of_cases

    plot(time,correction_percentage(:,c),...
        'LineWidth',1.4);

end

xlabel('Time (s)');
ylabel('Correction achieved (%)');

title('Optical Correction at Different Slew Rates');

legend('0.5 nm/s','1 nm/s','2 nm/s',...
    '5 nm/s','10 nm/s','Location','best');

grid on;
hold off;

%% 17. FIGURE 6: ACTUAL SLEW RATE

fig6 = figure('Name','Stage8_8_Actual_Slew_Rate');

hold on;

for c = 1:number_of_cases

    plot(time(2:end),...
        diff(actual_commands_nm(1,:,c))/dt,...
        'LineWidth',1.2);

end

xlabel('Time (s)');
ylabel('Actuator 1 slew rate (nm/s)');

title('Actual Actuator Slew Rate');

legend('0.5 nm/s','1 nm/s','2 nm/s',...
    '5 nm/s','10 nm/s','Location','best');

grid on;
hold off;

%% 18. SAVE FIGURES

figureFolder = fullfile(pwd,'Stage8_8_Figures');

if ~exist(figureFolder,'dir')

    mkdir(figureFolder);

end

figureHandles = [fig1 fig2 fig3 fig4 fig5 fig6];

figureNames = {
    'Stage8_8_Dynamic_RMS'
    'Stage8_8_Maximum_RMS'
    'Stage8_8_Final_RMS'
    'Stage8_8_Command_vs_Actual'
    'Stage8_8_Correction'
    'Stage8_8_Actual_Slew_Rate'
};

for j = 1:length(figureHandles)

    savefig(figureHandles(j),...
        fullfile(figureFolder,[figureNames{j},'.fig']));

    exportgraphics(figureHandles(j),...
        fullfile(figureFolder,[figureNames{j},'.png']),...
        'Resolution',300);

    fprintf('Saved figure: %s\n',figureNames{j});

end

%% 19. SAVE RESULTS

save('photothermal_stage8_8_results.mat',...
    'time',...
    'slew_rates',...
    'tau',...
    'dt',...
    'stroke_limit_nm',...
    'ideal_commands_nm',...
    'actual_commands_nm',...
    'RMS_before_nm',...
    'RMS_after_nm',...
    'correction_percentage',...
    'maximum_RMS_nm',...
    'final_RMS_nm',...
    'final_correction',...
    'maximum_command_nm',...
    'maximum_actual_slew_nm_s',...
    'slew_limited_samples',...
    'OPD_nm',...
    'r','area','F');

fprintf('\nStage 8.8 results saved successfully.\n');

fprintf('========================================\n');

%% =========================================================
% LOCAL FUNCTION: RADIAL THERMAL MODEL
% ==========================================================

function dTdt = radial_rhs_stage88(...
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
