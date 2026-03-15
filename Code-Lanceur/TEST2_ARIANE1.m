clc; 
clear all;
close all;

%% ================== PARTIE UTILISATEUR ==================

% Point initial
x0 = [100000; 50000; 5000];
lambda0 = 0;

% Pas différences finies
h = 1e-3 * ones(3,1);

% Hessien initial
H0 = eye(3);

% Choix mise à jour Hessienne
init_method = 1;   % 1 = BFGS et 2 = SR1

% Paramètre pénalisation
rho = 1;

% Bornes sur les variables
bornes_inf = [0; 0; 0];
bornes_sup = [Inf; Inf; Inf];

% Critères d'arrêt
max_iter  = 50; % maximum d'itérations
max_evals = 500; % maximum d'évaluations
global tol_dx;
tol_dx = 1e-6; % pour le déplacement
global tol_fx;
tol_fx = 1e-6; % pour l'amélioration de f

%% ================== APPEL SQP ==================

[x_opt, lambda_opt, iter] = SQP( ...
    x0, lambda0, @fc_Ariane1, h, H0, init_method, rho, ...
    max_iter, max_evals, bornes_inf, bornes_sup);

%% ================== RÉSULTATS ==================

[f_opt, c_opt] = fc_Ariane1(x_opt);

fprintf('\n=== RÉSULTATS FINAUX ===\n');
fprintf('Masses optimales : [%.0f %.0f %.0f] kg\n', x_opt);
fprintf('Masse totale    : %.0f kg\n', f_opt);