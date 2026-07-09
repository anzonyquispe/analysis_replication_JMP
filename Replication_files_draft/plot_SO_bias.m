% October 23, 2024
% relative ratio with respect to the optimal leading bias (K=n)
% it consider varphi1 = varphi2
% Relative loss by not using the optimal K = n

clear all; clc; close all;
 
folds = [2 5 10 15 20 25 30]';  
 n = 1000;
%% For just illustrative purposes

varphi1 = 2/5;

Y1 = 1*(1 + 1./(folds-1)).^(2*varphi1)*n^(-2*varphi1+1/2);
Y2 = (1 + 1./(n-1)).^(2*varphi1)*n^(-2*varphi1+1/2) + 0*folds;
 
 
%% Plot
 
figure(1);
plot(folds, Y1, '-o', 'LineWidth', 2, 'MarkerSize', 6, 'DisplayName', 'HO-Bias');
hold on;
plot(folds, Y2, '-s', 'LineWidth', 2, 'MarkerSize', 6, 'DisplayName', 'Optimal');
hold off;
xlabel('K');
ylabel('$$ \sqrt{n} \times |Bias| $$', 'Interpreter', 'latex');
legend show;
grid on;

ylim([0.1, 0.22]);

xticks(folds);  % Ensure x-ticks include all values in x_values

set(gcf, 'PaperUnits', 'inches');
set(gcf, 'PaperPosition', [0 0 6 4]);  % [left bottom width height]

print('illustration_loss_SO_bias', '-djpeg', '-r300');  % '-r300' sets the resolution to 300 DPI
