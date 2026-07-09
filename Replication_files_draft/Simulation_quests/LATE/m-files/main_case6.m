% October 22, 2024
% The DGP is based on simulations presented in Hong and Nekipelov (2010,QE)
% It modify lambda1 
% goal: compute finite sample distribution of DML estimator using different number of folds 
%
% CASES ON BANDIWDHTS CAPTURE BY CONSTANT C_band
%
% Case 1:  0.1;
% Case 2:  0.3; %baseline case using rule-of-thumbs, since 0.3 approx 1/sqrt(12)
% Case 3:  0.5; 
% Case 4:  0.7; 
% Case 5:  0.9; 
% Case 6:  1.1; 
% Case 7:  1.3; 

clear all; %clc;  close all;

%% 1 DGP

dgp = struct;

dgp.n = 3000;
dgp.d = 1;
dgp.gamma0 = -0.5;
dgp.gamma1 = 1;
dgp.delta  = 1;
dgp.beta0  = 0; % 1 in overleaf
dgp.beta1  = 0.5; % 0.5 in overleaf 
dgp.beta2  = 1;
dgp.lambda_AT = 2; 
dgp.lambda_NT = 1;
dgp.theta0    = 0; %2.18766583489156;%2.18766583489156;
dgp.sigma2    = 128.6399; %447.920881053809; %sigma = 11.3420 
dgp.Lambda0   = 7.9704;


settings         = struct;
settings.K_folds = [2 5 10 15 20 25 30]; 
settings.C_band  = 1.06*[1.1 1.1 1.1 1.1 1.1 1.1];
% settings.C_band  = [1.25 1.75 0.75 0.75 0.75 1.25];
settings.order_kernel = 2; % 2: gaussian kernel, 4: higher-order based on gaussian kernel or 6

sim              = struct;
sim.num_sim      = 5000;
sim.rng_seed     = 08262022;
sim.num_workers  = 28; % quest
sim.sim_name     = 'sim_10222024_late_NW_case6';          % File name

results          = struct; % here i need to save MSE, theta_n-theta, std. errors 

%% Step 2: computations
tic
rng(sim.rng_seed, 'twister');                   % Set RNG seed

i_rand_seeds = randi(2^32-1,1,sim.num_sim); 

if sim.num_workers > 0    
    delete(gcp); % Stop parallel workers
    parpool('local',sim.num_workers)
    % poolobj = parpool(sim.num_workers);                                         
end

n       = dgp.n; % Number of samples
d       = dgp.d; 
gamma0  = dgp.gamma0;
gamma1  = dgp.gamma1;
delta   = dgp.delta;
beta0   = dgp.beta0;
beta1   = dgp.beta1;
beta2   = dgp.beta2;
lambda_AT = dgp.lambda_AT; 
lambda_NT = dgp.lambda_NT;

% numbers come from computation_Lambda0.m 

theta0 = dgp.theta0; 
sigma2 = dgp.sigma2;

% cross-fitting 
K_vec     = settings.K_folds; %

salida = nan(size(K_vec,2),8);

theta_dml1_mat = nan(sim.num_sim,2,size(K_vec,2));
theta_dml2_mat = nan(sim.num_sim,2,size(K_vec,2));

sigma_dml1_mat = nan(sim.num_sim,2,size(K_vec,2));
sigma_dml2_mat = nan(sim.num_sim,2,size(K_vec,2));


for kk0 = 1:size(K_vec,2)

K         = K_vec(kk0)     
C_band    = settings.C_band;
vector    = 1:n;
n_k       = n/K;
n0        = (K-1)*n_k;
s_k       = settings.order_kernel;

aux_rate  = 1/(2*settings.order_kernel + dgp.d); %for nonparametric estimator for eta0
% aux_rate  = 2/(2*settings.order_kernel + 3*dgp.d); %for nonparametric estimator for theta0
h0        = n0^(-aux_rate);
varphi1   = (1 - aux_rate)/2
varphi2   = s_k*aux_rate
index_K   =  reshape(vector, [n_k, K]);

h  = h0;
h1 = C_band(1)*h; h2 = C_band(2)*h; h3 = C_band(3)*h; h4 = C_band(4)*h; h5 = C_band(5)*h; h6= C_band(6)*h;  

[h1 h2 h3 h4 h5 h6]

theta_dml1          = nan(sim.num_sim,2); % (feasible DML1, oracle DML1)
theta_dml2          = nan(sim.num_sim,2); % (feasible DML2, oracle DML2)

sigma_dml1           = nan(sim.num_sim,2); % (feasible DML1, oracle DML1)
sigma_dml2           = nan(sim.num_sim,2); % (feasible DML2, oracle DML2)

eta_error            = nan(sim.num_sim,6); 
 

parfor(sim0=1:sim.num_sim, sim.num_workers)
% for sim0 =1:sim.num_sim    

    rng(i_rand_seeds(sim0), 'twister');

    X    =   rand(n, 1);
    V    = randn(n, 1);
    
    
    % potential decisions
    D1  = 1*(gamma0 + X*gamma1 + delta   >= V); 
    D0  = 1*(gamma0 + X*gamma1   >= V ); 
    
    % potential outcomes
    lambda1 = exp(beta0+ X*beta1);
    lambda2 = exp(X*beta1); 
    % keyboard
    Xi1 = poissrnd(lambda1, n, 1); 
    Xi2 = poissrnd(lambda2, n, 1); 
    Xi3 = poissrnd(lambda_AT, n, 1);
    Xi4 = poissrnd(lambda_NT, n, 1);

    Y1  = Xi1 + Xi3.*(1*(D1==1).*(D0==1)) + Xi4.*(1*(D1==0).*(D0==0));
    Y0  = Xi2 + Xi3.*(1*(D1==1).*(D0==1)) + Xi4.*(1*(D1==0).*(D0==0));

    % instrument
    V2  = randn(n, 1);
    A   = 1*(  X*beta2 -0.5 >= V2); 

    % Observable treatment status and outcomes
    D   = D1.*A + D0.*(1-A);
    Y   = Y1.*D + Y0.*(1-D);

    % the data
    W = [Y, D, A, X];

    % true nuisance parameter

    eta3 = normcdf(gamma0+X*gamma1 + delta); % E[ D | X, A = 1]
    eta4 = normcdf(gamma0+X*gamma1); % E[ D | X, A = 0]
    
    eta5 = 1./(normcdf( X*beta2-0.5)); % ( E[A | X] )^(-1)
    eta6 = 1./(1-normcdf( X*beta2-0.5));  % ( E[1 -A | X] )^(-1)
    
    Y1_C  = exp(beta0+ X*beta1);
    Y0_C  = exp(X*beta1);
    Y1_AT = lambda_AT;
    Y0_NT = lambda_NT;    
    
    eta1 = Y1_C.*(eta3-eta4) + Y1_AT.*eta3 + Y0_NT.*(1-eta4);
    eta2 = Y0_C.*(eta3-eta4) + Y1_AT.*eta3 + Y0_NT.*(1-eta4);

    eta = [eta1 eta2 eta3 eta4 eta5 eta6];  % as in draft

    % Initialize array to store ATT estimates from each fold
    theta_tilde     = nan(K,2);
        
    eta_hat   = nan(n,6); % to compute estimates of the nuisance parameter

    for k0 = 1:K
            % auxiliary sample (outside the k0-fold)
            index_aux = index_K;
            index_testing  = index_aux(:,k0);
    
            if k0 == 1
                index_aux = index_aux(:,2:end);            
            elseif (k0 > 1) && (k0 < K)
                index_aux = [index_aux(:,1:k0-1) index_aux(:,k0+1:end)];
            elseif k0 == K
                index_aux = index_aux(:,1:end-1);
            end
    
            index_aux = reshape(index_aux,[(K-1)*n_k, 1]); 
 
            Y_aux = Y(index_aux);
            D_aux = D(index_aux);
            A_aux = A(index_aux);
            X_aux = X(index_aux);

           
            W_test = W(index_testing,:);
            X_test = X(index_testing,:);
            
            
            % eta_hat calculation 
            eta_hat(index_testing,1) =        reg_out_hat(X_test,Y_aux,A_aux,X_aux,h1,s_k);
            eta_hat(index_testing,2) =        reg_out_hat(X_test,Y_aux,1-A_aux,X_aux,h2,s_k);
            eta_hat(index_testing,3) =        reg_out_hat(X_test,D_aux,A_aux,X_aux,h3,s_k);
            eta_hat(index_testing,4) =        reg_out_hat(X_test,D_aux,1-A_aux,X_aux,h4,s_k);
            eta_hat(index_testing,5) = 1./(prop_score_hat(X_test,A_aux,X_aux,h5,s_k));
            eta_hat(index_testing,6) = 1./(prop_score_hat(X_test,1-A_aux,X_aux,h6,s_k));             

            eta_test =  eta_hat(index_testing,:); 
            eta_test2 = eta(index_testing,:); 

        
            % LATE theta tilde

            theta_tilde(k0,1) = mean(psi_b_LATE(W_test,eta_test))/mean(psi_a_LATE(W_test,eta_test)); % feasible nonlinear
            theta_tilde(k0,2) = mean(psi_b_LATE(W_test,eta_test2))/mean(psi_a_LATE(W_test,eta_test2)); % oracle nonlinear
    
    end
    % keyboard
    
    theta_dml1(sim0,:) = mean(theta_tilde); 

    theta_dml2(sim0,:) = [mean(psi_b_LATE(W,eta_hat))/mean(psi_a_LATE(W,eta_hat)) ,  mean(psi_b_LATE(W,eta))/mean(psi_a_LATE(W,eta))];

    aux1               =  mean(theta_tilde);
    
    sigma_dml1(sim0,:) = [std_DML(W,aux1(1),eta_hat) std_DML(W,aux1(2),eta)] ;

    aux1               = [mean(psi_b_LATE(W,eta_hat))/mean(psi_a_LATE(W,eta_hat)) mean(psi_b_LATE(W,eta))/mean(psi_a_LATE(W,eta))];
    
    sigma_dml2(sim0,:) = [std_DML(W,aux1(1),eta_hat) std_DML(W,aux1(2),eta)] ;

    error1 = norm(eta(:,1) - eta_hat(:,1) ); % sqrt(x_1^2 + x_2^2+...+x_n^2)  
    error2 = norm(eta(:,2) - eta_hat(:,2) );
    error3 = norm(eta(:,3) - eta_hat(:,3) );
    error4 = norm(eta(:,4) - eta_hat(:,4) );
    error5 = norm(eta(:,5) - eta_hat(:,5) );
    error6 = norm(eta(:,6) - eta_hat(:,6) );

    eta_error(sim0,:) = [error1 error2 error3 error4 error5 error6]/n^(0.25); % sqrt(x_1^2 + x_2^2+...+x_n^2)/n^(1/4) \sim n^{1/4-min(varphi1,varphi2)}
 
end
toc

theta_dml1_mat(:,:,kk0) = theta_dml1;
theta_dml2_mat(:,:,kk0) = theta_dml2;

sigma_dml1_mat(:,:,kk0) = sigma_dml1;
sigma_dml2_mat(:,:,kk0) = sigma_dml2;

%% complaires  
 
condition1 = abs(theta_dml1(:,1))<1.5*max(abs(theta_dml2(:,1)));
condition2 = abs(theta_dml1(:,2))<1.5*max(abs(theta_dml2(:,2)));

[mean(condition1) mean(condition2)]*100


% theta_dml1v2    = theta_dml1;
theta_dml1_hat = theta_dml1(condition1,1);
theta_dml1_oracle = theta_dml1(condition2,2);

sigma_dml1_hat    =  sigma_dml1(condition1,1);
sigma_dml1_oracle =  sigma_dml1(condition2,2);

theta_dml2_hat = theta_dml2(:,1); % theta_dml2(condition1,1);
theta_dml2_oracle = theta_dml2(:,2); %theta_dml2(condition2,2);

sigma_dml2_hat    = sigma_dml2(:,1);
sigma_dml2_oracle = sigma_dml2(:,2);

[mean(theta_dml1_hat) mean(theta_dml1_oracle)]

[mean(theta_dml2_hat) mean(theta_dml2_oracle)]

quantile(eta_error,0.95)
 

figure(1)
% histogram(theta_dml1v2(:,1),'Normalization','pdf')
histogram((theta_dml1_hat - theta0),'Normalization','pdf')
hold on
histogram( (theta_dml2_hat-theta0),'Normalization','pdf')

figure(2)
histogram((theta_dml1_oracle - theta0),'Normalization','pdf')
hold on
histogram( (theta_dml2_oracle-theta0),'Normalization','pdf')

xx  =sqrt(n)*( theta_dml2(:,1) - theta_dml2(:,2));

quantile(abs(xx),0.95)

figure(3)
histogram(xx)

% K bias mc2 coverage 
 
alpha0  = 0.05; z_alpha = norminv(1-alpha0/2);

% n (sample size), K (numb of folds), sqrt(n) x bias for DML1 and DML2, n x MSE for DML1 and DML2, coverage (in %) for DML1 and DML2

salida(kk0,:) = [n, K, sqrt(n)*(mean(theta_dml1_hat) - theta0), sqrt(n)*(mean(theta_dml2_hat) - theta0),...
    n*mean( (theta_dml1_hat-theta0).^2),  n*mean( (theta_dml2_hat-theta0).^2), ...
    100 - 100*mean(abs( sqrt(n)*(theta_dml1_hat - theta0)./sqrt(sigma2) )>z_alpha), 100 - 100*mean(abs( sqrt(n)*(theta_dml2_hat - theta0)/sqrt(sigma2) )>z_alpha) ]

% n (sample size), K (numb of folds), sqrt(n) x bias for DML1 and DML2, n x MSE for DML1 and DML2, coverage (in %) for DML1 and DML2

salidaV2(kk0,:) = [n, K, sqrt(n)*(mean(theta_dml1_hat) - theta0), sqrt(n)*(mean(theta_dml2_hat) - theta0),...
    n*mean( (theta_dml1_hat-theta0).^2),  n*mean( (theta_dml2_hat-theta0).^2), ...
    100 - 100*mean(abs( sqrt(n)*(theta_dml1_hat - theta0)./sigma_dml1_hat )>z_alpha), 100 - 100*mean(abs( sqrt(n)*(theta_dml2_hat - theta0)./(sigma_dml2_hat) )>z_alpha) ]

% n (sample size), K (numb of folds), sqrt(n) x bias for DML1 and DML2, n x MSE for DML1 and DML2, coverage (in %) for DML1 and DML2

salida_oracle(kk0,:) = [n, K, sqrt(n)*(mean(theta_dml1_oracle) - theta0), sqrt(n)*(mean(theta_dml2_oracle) - theta0),...
    n*mean( (theta_dml1_oracle-theta0).^2),  n*mean( (theta_dml2_oracle-theta0).^2),...
    100 - 100*mean(abs( sqrt(n)*(theta_dml1_oracle - theta0)/sqrt(sigma2) )>z_alpha), 100 - 100*mean(abs( sqrt(n)*(theta_dml2_oracle - theta0)/sqrt(sigma2) )>z_alpha) ]

end

results.theta_dml1 = theta_dml1_mat;
results.theta_dml2 = theta_dml2_mat;
results.sigma_dml1 = sigma_dml1_mat;
results.sigma_dml2 = sigma_dml2_mat;

results.salida = salida;
results.salidaV2 = salidaV2;
results.salida_oracle = salida_oracle;
% 
save(strcat(sim.sim_name,'.mat'),'dgp','settings', 'sim', 'results'); % one more time save all