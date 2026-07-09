% October 23, 2024
% relative ratio with respect to the optimal SO MSE (K=n)
% it consider varphi1 = varphi2
% Relative loss on SO MSE terms by not using the optimal K = n
% consider upsilon positive, and the worst case based on upsilon

clear all; clc; close all;
 
folds = [2 5 10 15 20 25 30]';  
n = 1000;

%% Case 1: low varphi1 & low upsilon 

varphi1 = 2/5;
zeta    = 2*varphi1 - 1/2;
% upsilon = 2; % G_b / sigma^2  

Y1 =  (1 + ((1 + 1./(folds-1)).^(zeta))*n^(-zeta));
Y2 =  (1 + ((1 + 1./(n-1)).^(zeta))*n^(-zeta)) +0*folds;
 
  

%% Plot
 
figure(1);
plot(folds, Y1, '-o', 'LineWidth', 2, 'MarkerSize', 6, 'DisplayName', 'SO-MSE');
hold on;
plot(folds, Y2, '-s', 'LineWidth', 2, 'MarkerSize', 6, 'DisplayName', 'Optimal');
hold off; 
xlabel('K');
ylabel('$$ n \times MSE $$', 'Interpreter', 'latex');
legend show;
grid on;

% ylim([1.085, 1.115]);

xticks(folds);  % Ensure x-ticks include all values in x_values

set(gcf, 'PaperUnits', 'inches');
set(gcf, 'PaperPosition', [0 0 6 4]);  % [left bottom width height]

print('illustration_loss_SO_MSE', '-djpeg', '-r300');  % '-r300' sets the resolution to 300 DPI
