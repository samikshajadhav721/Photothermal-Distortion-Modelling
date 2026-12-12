%% STAGE 10.5 — ACTUATOR CONSTRAINT PERFORMANCE

% Maximum absolute actuator stroke at each time
stroke_history = max(abs(actuator_matrix),[],1)';

% Time intervals between consecutive samples
dt = diff(t_opd);

% Individual actuator slew rates
slew_history = diff(actuator_matrix,1,2) ./ dt';

% Maximum absolute slew rate across all actuators
max_slew_history = max(abs(slew_history),[],1)';

% Slew-rate time vector
t_slew = t_opd(2:end);

% Create performance figure
figure('Name','Actuator Engineering Constraints', ...
    'Color','w');

subplot(2,1,1);

plot(t_opd,stroke_history,'LineWidth',1.6);
hold on;
yline(75,'r--','Stroke limit');

xlabel('Time (s)');
ylabel('Maximum stroke (nm)');
title('Actuator Stroke Constraint');

grid on;
box on;

subplot(2,1,2);

plot(t_slew,max_slew_history,'LineWidth',1.6);
hold on;
yline(5,'r--','Slew-rate limit');

xlabel('Time (s)');
ylabel('Maximum slew rate (nm/s)');
title('Actuator Slew-Rate Constraint');

grid on;
box on;

% Save editable and high-resolution figures
savefig(gcf,fullfile(figureFolder, ...
    'Stage10_Actuator_Constraints.fig'));

exportgraphics(gcf,fullfile(figureFolder, ...
    'Stage10_Actuator_Constraints.png'), ...
    'Resolution',300);

fprintf('\nConstraint performance plot saved.\n');

fprintf('Maximum stroke = %.6f nm\n', ...
    max(stroke_history));

fprintf('Maximum slew rate = %.6f nm/s\n', ...
    max(max_slew_history));