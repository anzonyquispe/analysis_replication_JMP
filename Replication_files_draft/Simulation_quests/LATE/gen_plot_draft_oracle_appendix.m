% Define the number of folds
load('sim_10222024_late_NW_case3.mat') 


folds1 = (settings.K_folds)';  % 10 folds for the first curve
folds2 = folds1;  % 15 folds for the second curve
 

% Define Bias as an arbitrary function of the number of folds
% For illustration, let's assume Bias decays exponentially with the number of folds
close all

salidaV2 = results.salidaV2;
salida_oracle = results.salida_oracle;

%% FIGURE 1 (A) PLOT ABOUT BIAS
Y1 = abs(salidaV2(:,3));  % Bias for the first curve
Y2 = abs(salida_oracle(:,3)); % Bias for the second curve
 
figure(1);
plot(folds1, Y1, '-o', 'LineWidth', 2, 'MarkerSize', 6, 'DisplayName', 'DML1');
hold on;
plot(folds2, Y2, '-s', 'LineWidth', 2, 'MarkerSize', 6, 'DisplayName', 'DML1-oracle');
hold off;

% Customize the plot
%title('Plot of \surd(n) \times |Bias| vs. Folds');
xlabel('K');
% ylabel('\sqrt(n) \times |\text{Bias}|');
ylabel('$$\sqrt{n} \times |Bias|$$', 'Interpreter', 'latex');
legend show;
grid on;

% ylim([-0.5, 3.5]);
xticks(folds1);  % Ensure x-ticks include all values in x_values

set(gcf, 'PaperUnits', 'inches');
set(gcf, 'PaperPosition', [0 0 4 4.5]);  % [left bottom width height]

print('LATE_bias_oracle', '-djpeg', '-r300');  % '-r300' sets the resolution to 300 DPI

%% FIGURE 1 (B) PLOT ABOUT MSE
Y1 = (salidaV2(:,5));  % MSE for the first curve
Y2 = (salida_oracle(:,5)); % MSE for the second curve
 
figure(2);
plot(folds1, Y1, '-o', 'LineWidth', 2, 'MarkerSize', 6, 'DisplayName', 'DML1');
hold on;
plot(folds2, Y2, '-s', 'LineWidth', 2, 'MarkerSize', 6, 'DisplayName', 'DML1-oracle');
hold off;

% Customize the plot
%title('Plot of \surd(n) \times |Bias| vs. Folds');
xlabel('K');
% ylabel('$\sqrt{n}$ \times $\sqrt{\text{MSE}}$');
% ylabel('$$\sqrt{n} \times \sqrt{MSE}$$', 'Interpreter', 'latex');
ylabel('$$ n \times MSE $$', 'Interpreter', 'latex');
legend show;
grid on;

ylim([120, 250]);
xticks(folds1);  % Ensure x-ticks include all values in x_values

set(gcf, 'PaperUnits', 'inches');
set(gcf, 'PaperPosition', [0 0 4 4.5]);  % [left bottom width height]

print('LATE_mse_oracle', '-djpeg', '-r300');  % '-r300' sets the resolution to 300 DPI

%% FIGURE 1 (C) PLOT ABOUT COVERAGE
Y1 = abs(salidaV2(:,7));  % Bias for the first curve
Y2 = abs(salida_oracle(:,7)); % Bias for the second curve
 
figure(3);
plot(folds1, Y1, '-o', 'LineWidth', 2, 'MarkerSize', 6, 'DisplayName', 'DML1');
hold on;
plot(folds2, Y2, '-s', 'LineWidth', 2, 'MarkerSize', 6, 'DisplayName', 'DML1-oracle');
hold off;

% Customize the plot
% title('Plot of \surd(n) \times |Bias| vs. Folds');
xlabel('K');
ylabel('100 \times cov. prob.');
legend show;
grid on;

% ylim([88, 96]);
xticks(folds1);  % Ensure x-ticks include all values in x_values

set(gcf, 'PaperUnits', 'inches');
set(gcf, 'PaperPosition', [0 0 4 4.5]);  % [left bottom width height]

print('LATE_cp_oracle', '-djpeg', '-r300');  % '-r300' sets the resolution to 300 DPI

%% Variance

Y1 = (salidaV2(:,5)) - abs(salidaV2(:,3)).^2;
Y2 = (salida_oracle(:,5)) - abs(salida_oracle(:,3)).^2;

figure(4);
plot(folds1, Y1, '-o', 'LineWidth', 2, 'MarkerSize', 6, 'DisplayName', 'DML1');
hold on;
plot(folds2, Y2, '-s', 'LineWidth', 2, 'MarkerSize', 6, 'DisplayName', 'DML1-oracle');
hold off;