% October 23, 2024
% relative ratio with respect to the optimal SO MSE (K=n)
% it consider varphi1 = varphi2
% Relative loss on SO MSE terms by not using the optimal K = n
% consider upsilon positive, and the worst case based on upsilon

clear all; clc; close all;
 
folds = [2 5 10 15 20 25 30]';  
n =1000;

%% Case 1: low varphi1 & low upsilon 

varphi1 = 0.26;
zeta    = 2*varphi1 - 1/2;
% upsilon = 2; % G_b / sigma^2  

aux1 =  ((1 + 1./(folds-1)).^(zeta))*n^(-zeta);
aux2 =  ((1 + 1./(n-1)).^(zeta))*n^(-zeta);
 

Y1   = 100*aux1./aux2-100;

%% Case 2: high varphi1 & low upsilon
varphi1 = 0.49;
zeta    = 2*varphi1 - 1/2;
% upsilon = 2; % G_b / sigma^2  

aux1 =   ((1 + 1./(folds-1)).^(zeta));
aux2 =   ((1 + 1./(n-1)).^(zeta));
 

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

ylim([-2, 40]);

xticks(folds);  % Ensure x-ticks include all values in x_values

set(gcf, 'PaperUnits', 'inches');
set(gcf, 'PaperPosition', [0 0 6 4]);  % [left bottom width height]

print('relative_loss_SO_MSE_worst_case', '-djpeg', '-r300');  % '-r300' sets the resolution to 300 DPI
