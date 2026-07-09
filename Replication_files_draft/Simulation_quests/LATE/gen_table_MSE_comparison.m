clc; clear all; close all;

%
tableMSE_DML1 = nan(4,7);
tableMSE_DML2 = nan(4,7);

tableBias_DML1 = nan(4,7);
tableBias_DML2 = nan(4,7);

tableCP_DML1 = nan(4,7);
tableCP_DML2 = nan(4,7);

% recall the constants for bandwidth we used in different cases

1.06*[0.1 0.3 0.5 0.7 0.9 1.1 1.3]

for h0=1:7

name_file = ['sim_10222024_LATE_NW_case', num2str(h0), '.mat']
    load(name_file)

    tableMSE_DML1(h0,:) = results.salidaV2(:,5);
    tableMSE_DML2(h0,:) = results.salidaV2(:,6);
    
    tableBias_DML1(h0,:) = results.salidaV2(:,3);
    tableBias_DML2(h0,:) = results.salidaV2(:,4);
    
    tableCP_DML1(h0,:) = results.salidaV2(:,7);
    tableCP_DML2(h0,:) = results.salidaV2(:,8);

end

%% Plot 1 - BIAS DML1
folds1 = ([2 5 10 15 20 25 30])';  % 10 folds for the first curve
folds2 = folds1;  % 15 folds for the second curve

Y1 = abs(tableBias_DML1(2,:));  % Bias for the first curve
Y2 = abs(tableBias_DML1(3,:)); % Bias for the second curve
Y3 = abs(tableBias_DML1(4,:)); % Bias for the second curve
Y4 = abs(tableBias_DML1(5,:)); % Bias for the second curve
 
figure(1);
plot(folds1, Y1, '-o', 'LineWidth', 2, 'MarkerSize', 6, 'DisplayName', 'c = 0.32');
hold on;
plot(folds2, Y2, '-', 'LineWidth', 2, 'MarkerSize', 6, 'DisplayName', 'c = 0.53');
hold on;
plot(folds2, Y3, '-s', 'LineWidth', 2, 'MarkerSize', 6, 'DisplayName', 'c = 0.74');
hold on;
plot(folds2, Y4, '--', 'LineWidth', 2, 'MarkerSize', 6, 'DisplayName', 'c = 0.95');
hold off;

% Customize the plot
%title('Plot of \surd(n) \times |Bias| vs. Folds');
xlabel('K');
% ylabel('\sqrt(n) \times |\text{Bias}|');
ylabel('$$\sqrt{n} \times |Bias|$$', 'Interpreter', 'latex');
legend show;
grid on;

ylim([-0.5, 8]);
xticks(folds1);  % Ensure x-ticks include all values in x_values

set(gcf, 'PaperUnits', 'inches');
set(gcf, 'PaperPosition', [0 0 4 4.5]);  % [left bottom width height]

print('LATE2nd_bias_dml1', '-djpeg', '-r300');  % '-r300' sets the resolution to 300 DPI

%% Plot 2 - MSE DML1
folds1 = ([2 5 10 15 20 25 30])';  % 10 folds for the first curve
folds2 = folds1;  % 15 folds for the second curve

Y1 = abs(tableMSE_DML1(2,:));  % Bias for the first curve
Y2 = abs(tableMSE_DML1(3,:)); % Bias for the second curve
Y3 = abs(tableMSE_DML1(4,:)); % Bias for the second curve
Y4 = abs(tableMSE_DML1(5,:)); % Bias for the second curve
 
figure(2);
plot(folds1, Y1, '-o', 'LineWidth', 2, 'MarkerSize', 6, 'DisplayName', 'c = 0.32');
hold on;
plot(folds2, Y2, '-', 'LineWidth', 2, 'MarkerSize', 6, 'DisplayName', 'c = 0.53');
hold on;
plot(folds2, Y3, '-s', 'LineWidth', 2, 'MarkerSize', 6, 'DisplayName', 'c = 0.74');
hold on;
plot(folds2, Y4, '--', 'LineWidth', 2, 'MarkerSize', 6, 'DisplayName', 'c = 0.95');
hold off;

% Customize the plot
%title('Plot of \surd(n) \times |Bias| vs. Folds');
xlabel('K');
% ylabel('\sqrt(n) \times |\text{Bias}|');
ylabel('$$n \times MSE$$', 'Interpreter', 'latex');
legend show;
grid on;

ylim([120 260]);
xticks(folds1);  % Ensure x-ticks include all values in x_values

set(gcf, 'PaperUnits', 'inches');
set(gcf, 'PaperPosition', [0 0 4 4.5]);  % [left bottom width height]

print('LATE2nd_mse_dml1', '-djpeg', '-r300');  % '-r300' sets the resolution to 300 DPI

%% Plot 3 - CP DML1
folds1 = ([2 5 10 15 20 25 30])';  % 10 folds for the first curve
folds2 = folds1;  % 15 folds for the second curve

Y1 = abs(tableCP_DML1(2,:));  % Bias for the first curve
Y2 = abs(tableCP_DML1(3,:)); % Bias for the second curve
Y3 = abs(tableCP_DML1(4,:)); % Bias for the second curve
Y4 = abs(tableCP_DML1(5,:)); % Bias for the second curve
 
figure(3);
plot(folds1, Y1, '-o', 'LineWidth', 2, 'MarkerSize', 6, 'DisplayName', 'c = 0.32');
hold on;
plot(folds2, Y2, '-', 'LineWidth', 2, 'MarkerSize', 6, 'DisplayName', 'c = 0.53');
hold on;
plot(folds2, Y3, '-s', 'LineWidth', 2, 'MarkerSize', 6, 'DisplayName', 'c = 0.74');
hold on;
plot(folds2, Y4, '--', 'LineWidth', 2, 'MarkerSize', 6, 'DisplayName', 'c = 0.95');
hold off;

% Customize the plot
%title('Plot of \surd(n) \times |Bias| vs. Folds');
xlabel('K');
% ylabel('\sqrt(n) \times |\text{Bias}|');
ylabel('100 \times cov. prob.');
legend show;
grid on;

% ylim([87 96]);
xticks(folds1);  % Ensure x-ticks include all values in x_values

set(gcf, 'PaperUnits', 'inches');
set(gcf, 'PaperPosition', [0 0 4 4.5]);  % [left bottom width height]

print('LATE2nd_cp_dml1', '-djpeg', '-r300');  % '-r300' sets the resolution to 300 DPI


%% Plot 1 - BIAS DML2
folds1 = ([2 5 10 15 20 25 30])';  % 10 folds for the first curve
folds2 = folds1;  % 15 folds for the second curve

Y1 = abs(tableBias_DML2(2,:));  % Bias for the first curve
Y2 = abs(tableBias_DML2(3,:)); % Bias for the second curve
Y3 = abs(tableBias_DML2(4,:)); % Bias for the second curve
Y4 = abs(tableBias_DML2(5,:)); % Bias for the second curve
 
figure(4);
plot(folds1, Y1, '-o', 'LineWidth', 2, 'MarkerSize', 6, 'DisplayName', 'c = 0.32');
hold on;
plot(folds2, Y2, '-', 'LineWidth', 2, 'MarkerSize', 6, 'DisplayName', 'c = 0.53');
hold on;
plot(folds2, Y3, '-s', 'LineWidth', 2, 'MarkerSize', 6, 'DisplayName', 'c = 0.74');
hold on;
plot(folds2, Y4, '--', 'LineWidth', 2, 'MarkerSize', 6, 'DisplayName', 'c = 0.95');
hold off;

% Customize the plot
%title('Plot of \surd(n) \times |Bias| vs. Folds');
xlabel('K');
% ylabel('\sqrt(n) \times |\text{Bias}|');
ylabel('$$\sqrt{n} \times |Bias|$$', 'Interpreter', 'latex');
legend show;
grid on;

ylim([-0.5, 2.5]);
xticks(folds1);  % Ensure x-ticks include all values in x_values

set(gcf, 'PaperUnits', 'inches');
set(gcf, 'PaperPosition', [0 0 4 4.5]);  % [left bottom width height]

print('LATE2nd_bias_dml2', '-djpeg', '-r300');  % '-r300' sets the resolution to 300 DPI

%% Plot 2 - MSE DML2
folds1 = ([2 5 10 15 20 25 30])';  % 10 folds for the first curve
folds2 = folds1;  % 15 folds for the second curve

Y1 = abs(tableMSE_DML2(2,:));  % Bias for the first curve
Y2 = abs(tableMSE_DML2(3,:)); % Bias for the second curve
Y3 = abs(tableMSE_DML2(4,:)); % Bias for the second curve
Y4 = abs(tableMSE_DML2(5,:)); % Bias for the second curve
 
figure(5);
plot(folds1, Y1, '-o', 'LineWidth', 2, 'MarkerSize', 6, 'DisplayName', 'c = 0.32');
hold on;
plot(folds2, Y2, '-', 'LineWidth', 2, 'MarkerSize', 6, 'DisplayName', 'c = 0.53');
hold on;
plot(folds2, Y3, '-s', 'LineWidth', 2, 'MarkerSize', 6, 'DisplayName', 'c = 0.74');
hold on;
plot(folds2, Y4, '--', 'LineWidth', 2, 'MarkerSize', 6, 'DisplayName', 'c = 0.95');
hold off;

% Customize the plot
%title('Plot of \surd(n) \times |Bias| vs. Folds');
xlabel('K');
% ylabel('\sqrt(n) \times |\text{Bias}|');
ylabel('$$n \times MSE$$', 'Interpreter', 'latex');
legend show;
grid on;

ylim([122 127]);
xticks(folds1);  % Ensure x-ticks include all values in x_values

set(gcf, 'PaperUnits', 'inches');
set(gcf, 'PaperPosition', [0 0 4 4.5]);  % [left bottom width height]

print('LATE2nd_mse_dml2', '-djpeg', '-r300');  % '-r300' sets the resolution to 300 DPI

%% Plot 3 - CP DML2
folds1 = ([2 5 10 15 20 25 30])';  % 10 folds for the first curve
folds2 = folds1;  % 15 folds for the second curve

Y1 = abs(tableCP_DML2(2,:));  % Bias for the first curve
Y2 = abs(tableCP_DML2(3,:)); % Bias for the second curve
Y3 = abs(tableCP_DML2(4,:)); % Bias for the second curve
Y4 = abs(tableCP_DML2(5,:)); % Bias for the second curve
 
figure(6);
plot(folds1, Y1, '-o', 'LineWidth', 2, 'MarkerSize', 6, 'DisplayName', 'c = 0.32');
hold on;
plot(folds2, Y2, '-', 'LineWidth', 2, 'MarkerSize', 6, 'DisplayName', 'c = 0.53');
hold on;
plot(folds2, Y3, '-s', 'LineWidth', 2, 'MarkerSize', 6, 'DisplayName', 'c = 0.74');
hold on;
plot(folds2, Y4, '--', 'LineWidth', 2, 'MarkerSize', 6, 'DisplayName', 'c = 0.95');
hold off;

% Customize the plot
%title('Plot of \surd(n) \times |Bias| vs. Folds');
xlabel('K');
% ylabel('\sqrt(n) \times |\text{Bias}|');
ylabel('100 \times cov. prob.');
legend show;
grid on;

ylim([94 96]);
xticks(folds1);  % Ensure x-ticks include all values in x_values

set(gcf, 'PaperUnits', 'inches');
set(gcf, 'PaperPosition', [0 0 4 4.5]);  % [left bottom width height]

print('LATE2nd_cp_dml2', '-djpeg', '-r300');  % '-r300' sets the resolution to 300 DPI

