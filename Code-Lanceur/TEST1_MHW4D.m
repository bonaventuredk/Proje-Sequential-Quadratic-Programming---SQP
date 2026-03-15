clc; 
clear all; 
close all;

%% ================== PARTIE UTILISATEUR ==================

% Point initial
x0 = [-1; 2; 1; -2; -2];
lambda0 = [0; 0; 0];

% Pas différences finies
h = 1e-6 * ones(5,1);

% Hessien initial
H0 = eye(5);

% Choix mise à jour Hessienne
init_method = 1;   % 1 = BFGS et 2 = SR1

% Paramètre pénalisation 
rho = 10;

% Bornes sur les variables
bornes_inf = [-2; 1; 0; -3; -3];
bornes_sup = [ 0; 3; 2;  0;  1];

% Critères d'arrêt
max_iter  = 20;
max_evals = 300;
global tol_dx;
tol_dx = 1e-6; % pour le déplacement
global tol_fx;
tol_fx = 1e-6; % pour l'amélioration de f

%% ================== APPEL SQP ==================

[x_opt, lambda_opt, iter] = SQP( ...
    x0, lambda0, @fc_MHW4D, h, H0, init_method, rho, ...
    max_iter, max_evals, bornes_inf, bornes_sup);

%% ================== RÉSULTATS ==================

[f_opt, c_opt] = fc_MHW4D(x_opt);

fprintf('\n=== RÉSULTATS FINAUX ===\n');
fprintf('Solution x* = [');
fprintf('%.4f ', x_opt);
fprintf(']\n');
fprintf('f(x*) = %.4f\n', f_opt);
fprintf('Contraintes c(x*) = [');
fprintf('%.2e ', c_opt);
fprintf(']\n');
fprintf('Multiplicateurs λ* = [');
fprintf('%.4f ', lambda_opt);
fprintf(']\n');