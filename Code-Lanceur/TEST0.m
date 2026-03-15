clc; 
clear all; 
close all;

%% ================== PARTIE UTILISATEUR ==================

% Point initial
x0 = [2; 1];
lambda0 = 0;

% Pas différences finies
h = 1e-6 * ones(length(x0),1);

% Hessien initial
H0 = eye(length(x0));

% Choix mise à jour Hessienne
init_method = 1;   % 1 = BFGS et 2 = SR1

% Paramètre pénalisation 
rho = 1;

% Bornes sur les variables
bornes_inf = [-Inf; -Inf];
bornes_sup = [ Inf;  Inf];

% Critères d'arrêt
max_iter  = 50;
max_evals = 200;
global tol_dx;
tol_dx = 1e-6; % pour le déplacement
global tol_fx;
tol_fx = 1e-6; % pour l'amélioration de f

%% ================== APPEL SQP ==================

[x_opt, lambda_opt, info] = SQP( ...
    x0, lambda0, @f0, h, H0, init_method, rho, ...
    max_iter, max_evals ,bornes_inf, bornes_sup);

%% ================== RÉSULTATS ==================

[f_opt, c_opt] = f0(x_opt);

fprintf('\n=== RÉSULTATS FINAUX ===\n');
fprintf('x* = [%.6f %.6f]\n', x_opt);
fprintf('f(x*) = %.6f\n', f_opt);
fprintf('c(x*) = %.2e\n', c_opt);
fprintf('lambda* = %.6f\n', lambda_opt);