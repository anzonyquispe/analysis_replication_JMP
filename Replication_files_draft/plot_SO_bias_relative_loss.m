% October 23, 2024
% relative ratio with respect to the optimal leading bias (K=n)
% it consider varphi1 = varphi2
% Relative loss by not using the optimal K = n

clear all; clc; close all;
 
folds = [2 5 10 15 20 25 30]';  
 n = 1000;
%% Case 1: low varphi1  

varphi1 = 0.25;

aux1 = (1 + 1./(folds-1)).^(2*varphi1);
aux2 = (1 + 1./(n-1)).^(2*varphi1);

Y1   = 100*aux1./aux2-100;

%% Case 2: high varphi1  
varphi1 = 0.5;

aux1 = (1 + 1./(folds-1)).^(2*varphi1);
aux2 = (1 + 1./(n-1)).^(2*varphi1);

Y2   = 100*aux1./aux2-100;

%% Plot
 
figure(1);
plot(folds, Y1, '-o', 'LineWidth', 2, 'MarkerSize', 6, 'DisplayName', 'slow conv. rate');
hold on;
plot(folds, Y2, '-s', 'LineWidth', 2, 'MarkerSize', 6, 'DisplayName', 'fast conv. rate');
hold off;
xlabel('K');
ylabel('Relative Loss (in \%)', 'Interpreter', 'latex');
legend show;
grid on;

ylim([-10, 100]);

xticks(folds);  % Ensure x-ticks include all values in x_values

set(gcf, 'PaperUnits', 'inches');
set(gcf, 'PaperPosition', [0 0 6 4]);  % [left bottom width height]

print('relative_loss_SO_bias', '-djpeg', '-r300');  % '-r300' sets the resolution to 300 DPI
