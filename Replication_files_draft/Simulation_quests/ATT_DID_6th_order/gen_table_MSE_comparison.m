% clc; 
clear all; close all;

%
tableMSE_DML1 = nan(4,7);
tableMSE_DML2 = nan(4,7);

tableBias_DML1 = nan(4,7);
tableBias_DML2 = nan(4,7);

tableCP_DML1 = nan(4,7);
tableCP_DML2 = nan(4,7);

% Recall the different constants for the bandiwdhts 

1.23*[0.1 0.3 0.5 0.7 0.9]

for h0=1:5

name_file = ['sim_10222024_DID_NW_case', num2str(h0), '.mat']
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
plot(folds1, Y1, '-o', 'LineWidth', 2, 'MarkerSize', 6, 'DisplayName', 'c = 0.37');
hold on;
plot(folds2, Y2, '-', 'LineWidth', 2, 'MarkerSize', 6, 'DisplayName', 'c = 0.62');
hold on;
plot(folds2, Y3, '-s', 'LineWidth', 2, 'MarkerSize', 6, 'DisplayName', 'c = 0.86');
hold on;
plot(folds2, Y4, '--', 'LineWidth', 2, 'MarkerSize', 6, 'DisplayName', 'c = 1.11');
hold off;

% Customize the plot
%title('Plot of \surd(n) \times |Bias| vs. Folds');
xlabel('K');
% ylabel('\sqrt(n) \times |\text{Bias}|');
ylabel('$$\sqrt{n} \times |Bias|$$', 'Interpreter', 'latex');
legend show;
grid on;

ylim([-0.5, 3.5]);
xticks(folds1);  % Ensure x-ticks include all values in x_values

set(gcf, 'PaperUnits', 'inches');
set(gcf, 'PaperPosition', [0 0 4 4.5]);  % [left bottom width height]

print('DID6th_bias_dml1', '-djpeg', '-r300');  % '-r300' sets the resolution to 300 DPI

%% Plot 2 - MSE DML1
folds1 = ([2 5 10 15 20 25 30])';  % 10 folds for the first curve
folds2 = folds1;  % 15 folds for the second curve

Y1 = abs(tableMSE_DML1(2,:));  % Bias for the first curve
Y2 = abs(tableMSE_DML1(3,:)); % Bias for the second curve
Y3 = abs(tableMSE_DML1(4,:)); % Bias for the second curve
Y4 = abs(tableMSE_DML1(5,:)); % Bias for the second curve
 
figure(2);
plot(folds1, Y1, '-o', 'LineWidth', 2, 'MarkerSize', 6, 'DisplayName', 'c = 0.37');
hold on;
plot(folds2, Y2, '-', 'LineWidth', 2, 'MarkerSize', 6, 'DisplayName', 'c = 0.62');
hold on;
plot(folds2, Y3, '-s', 'LineWidth', 2, 'MarkerSize', 6, 'DisplayName', 'c = 0.86');
hold on;
plot(folds2, Y4, '--', 'LineWidth', 2, 'MarkerSize', 6, 'DisplayName', 'c = 1.11');
hold off;

% Customize the plot
%title('Plot of \surd(n) \times |Bias| vs. Folds');
xlabel('K');
% ylabel('\sqrt(n) \times |\text{Bias}|');
ylabel('$$n \times MSE$$', 'Interpreter', 'latex');
legend show;
grid on;

ylim([6 20]);
xticks(folds1);  % Ensure x-ticks include all values in x_values

set(gcf, 'PaperUnits', 'inches');
set(gcf, 'PaperPosition', [0 0 4 4.5]);  % [left bottom width height]

print('DID6th_mse_dml1', '-djpeg', '-r300');  % '-r300' sets the resolution to 300 DPI

%% Plot 3 - CP DML1
folds1 = ([2 5 10 15 20 25 30])';  % 10 folds for the first curve
folds2 = folds1;  % 15 folds for the second curve

Y1 = abs(tableCP_DML1(2,:));  % Bias for the first curve
Y2 = abs(tableCP_DML1(3,:)); % Bias for the second curve
Y3 = abs(tableCP_DML1(4,:)); % Bias for the second curve
Y4 = abs(tableCP_DML1(5,:)); % Bias for the second curve
 
figure(3);
plot(folds1, Y1, '-o', 'LineWidth', 2, 'MarkerSize', 6, 'DisplayName', 'c = 0.37');
hold on;
plot(folds2, Y2, '-', 'LineWidth', 2, 'MarkerSize', 6, 'DisplayName', 'c = 0.62');
hold on;
plot(folds2, Y3, '-s', 'LineWidth', 2, 'MarkerSize', 6, 'DisplayName', 'c = 0.86');
hold on;
plot(folds2, Y4, '--', 'LineWidth', 2, 'MarkerSize', 6, 'DisplayName', 'c = 1.11');
hold off;

% Customize the plot
%title('Plot of \surd(n) \times |Bias| vs. Folds');
xlabel('K');
% ylabel('\sqrt(n) \times |\text{Bias}|');
ylabel('100 \times cov. prob.');
legend show;
grid on;

ylim([94 97]);
xticks(folds1);  % Ensure x-ticks include all values in x_values

set(gcf, 'PaperUnits', 'inches');
set(gcf, 'PaperPosition', [0 0 4 4.5]);  % [left bottom width height]

print('DID6th_cp_dml1', '-djpeg', '-r300');  % '-r300' sets the resolution to 300 DPI


%% Plot 1 - BIAS DML2
folds1 = ([2 5 10 15 20 25 30])';  % 10 folds for the first curve
folds2 = folds1;  % 15 folds for the second curve

Y1 = abs(tableBias_DML2(2,:));  % Bias for the first curve
Y2 = abs(tableBias_DML2(3,:)); % Bias for the second curve
Y3 = abs(tableBias_DML2(4,:)); % Bias for the second curve
Y4 = abs(tableBias_DML2(5,:)); % Bias for the second curve
 
figure(4);
plot(folds1, Y1, '-o', 'LineWidth', 2, 'MarkerSize', 6, 'DisplayName', 'c = 0.37');
hold on;
plot(folds2, Y2, '-', 'LineWidth', 2, 'MarkerSize', 6, 'DisplayName', 'c = 0.62');
hold on;
plot(folds2, Y3, '-s', 'LineWidth', 2, 'MarkerSize', 6, 'DisplayName', 'c = 0.86');
hold on;
plot(folds2, Y4, '--', 'LineWidth', 2, 'MarkerSize', 6, 'DisplayName', 'c = 1.11');
hold off;

% Customize the plot
%title('Plot of \surd(n) \times |Bias| vs. Folds');
xlabel('K');
% ylabel('\sqrt(n) \times |\text{Bias}|');
ylabel('$$\sqrt{n} \times |Bias|$$', 'Interpreter', 'latex');
legend show;
% lgd = legend('c = 0.37', 'c = 0.62', 'c = 0.86','c = 1.11');
% lgd.EdgeColor = 'none'; % Remove the border
% lgd.Color = 'none'; % Make background transparent
grid on;

ylim([-0.5, 3.5]);
xticks(folds1);  % Ensure x-ticks include all values in x_values

set(gcf, 'PaperUnits', 'inches');
set(gcf, 'PaperPosition', [0 0 4 4.5]);  % [left bottom width height]

print('DID6th_bias_dml2', '-djpeg', '-r300');  % '-r300' sets the resolution to 300 DPI

%% Plot 2 - MSE DML2
folds1 = ([2 5 10 15 20 25 30])';  % 10 folds for the first curve
folds2 = folds1;  % 15 folds for the second curve

Y1 = abs(tableMSE_DML2(2,:));  % Bias for the first curve
Y2 = abs(tableMSE_DML2(3,:)); % Bias for the second curve
Y3 = abs(tableMSE_DML2(4,:)); % Bias for the second curve
Y4 = abs(tableMSE_DML2(5,:)); % Bias for the second curve
 
figure(5);
plot(folds1, Y1, '-o', 'LineWidth', 2, 'MarkerSize', 6, 'DisplayName', 'c = 0.37');
hold on;
plot(folds2, Y2, '-', 'LineWidth', 2, 'MarkerSize', 6, 'DisplayName', 'c = 0.62');
hold on;
plot(folds2, Y3, '-s', 'LineWidth', 2, 'MarkerSize', 6, 'DisplayName', 'c = 0.86');
hold on;
plot(folds2, Y4, '--', 'LineWidth', 2, 'MarkerSize', 6, 'DisplayName', 'c = 1.11');
hold off;

% Customize the plot
%title('Plot of \surd(n) \times |Bias| vs. Folds');
xlabel('K');
% ylabel('\sqrt(n) \times |\text{Bias}|');
ylabel('$$n \times MSE$$', 'Interpreter', 'latex');
legend show;
% lgd = legend('c = 0.37', 'c = 0.62', 'c = 0.86','c = 1.11');
% lgd.EdgeColor = 'none'; % Remove the border
% lgd.Color = 'none'; % Make background transparent
grid on;

ylim([8 24]);
xticks(folds1);  % Ensure x-ticks include all values in x_values

set(gcf, 'PaperUnits', 'inches');
set(gcf, 'PaperPosition', [0 0 4 4.5]);  % [left bottom width height]

print('DID6th_mse_dml2', '-djpeg', '-r300');  % '-r300' sets the resolution to 300 DPI

%% Plot 3 - CP DML2
folds1 = ([2 5 10 15 20 25 30])';  % 10 folds for the first curve
folds2 = folds1;  % 15 folds for the second curve

Y1 = abs(tableCP_DML2(2,:));  % Bias for the first curve
Y2 = abs(tableCP_DML2(3,:)); % Bias for the second curve
Y3 = abs(tableCP_DML2(4,:)); % Bias for the second curve
Y4 = abs(tableCP_DML2(5,:)); % Bias for the second curve
 
figure(6);
plot(folds1, Y1, '-o', 'LineWidth', 2, 'MarkerSize', 6, 'DisplayName', 'c = 0.37');
hold on;
plot(folds2, Y2, '-', 'LineWidth', 2, 'MarkerSize', 6, 'DisplayName', 'c = 0.62');
hold on;
plot(folds2, Y3, '-s', 'LineWidth', 2, 'MarkerSize', 6, 'DisplayName', 'c = 0.86');
hold on;
plot(folds2, Y4, '--', 'LineWidth', 2, 'MarkerSize', 6, 'DisplayName', 'c = 1.11');
hold off;

% Customize the plot
%title('Plot of \surd(n) \times |Bias| vs. Folds');
xlabel('K');
% ylabel('\sqrt(n) \times |\text{Bias}|');
ylabel('100 \times cov. prob.');
legend show;
% lgd = legend('c = 0.37', 'c = 0.62', 'c = 0.86','c = 1.11');
% lgd.EdgeColor = 'none'; % Remove the border
% lgd.Color = 'none'; % Make background transparent
grid on;

ylim([94 98]);
xticks(folds1);  % Ensure x-ticks include all values in x_values

set(gcf, 'PaperUnits', 'inches');
set(gcf, 'PaperPosition', [0 0 4 4.5]);  % [left bottom width height]

print('DID6th_cp_dml2', '-djpeg', '-r300');  % '-r300' sets the resolution to 300 DPI

