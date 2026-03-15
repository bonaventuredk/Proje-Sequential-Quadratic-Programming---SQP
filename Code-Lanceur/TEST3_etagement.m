%% ========================================================================
%  PROJET OPTIMISATION LANCEUR SPATIAL
%  PARTIE 1 : OPTIMISATION DE L'ÉTAGEMENT (RÉPARTITION DES MASSES)
% ========================================================================
%
%  Description :
%     Ce script met en œuvre une optimisation numérique du problème
%     d'étagement d'un lanceur spatial à trois étages.
%     L'objectif est de déterminer la répartition optimale des masses
%     d'ergols afin de minimiser la masse totale au décollage tout en
%     respectant une contrainte de vitesse orbitale (Delta-V imposé).
%
%  Remarque :
%     La solution numérique est comparée ultérieurement à une solution
%     analytique obtenue par la méthode de Newton, servant de référence.
% ========================================================================
clc; 
clear all; 
close all;

%% ================== PARTIE UTILISATEUR ==================

% Point initial
x0 = [30000; 10000; 5000];
lambda0 = 0;

% Pas différences finies
h = [1e-3; 1e-3;1e-3];

% Hessien initial
H0 = eye(3);

% Choix mise à jour Hessienne
init_method = 1;   % 1 = BFGS et 2 = SR1

% Paramètre pénalisation
rho = 1;

% Critères d'arrêt (choisis par l'utilisateur)
max_evals = 1000;
max_iter = 100;

% Bornes sur les variables
bornes_inf = [0; 0; 0];
bornes_sup = [Inf; Inf; Inf];
global tol_dx;
tol_dx = 1e-6; % pour le déplacement
global tol_fx;
tol_fx = 1e-6; % pour l'amélioration de f


%% ================== APPEL SQP ==================
global nfonc;
nfonc = 0;
[x_opt, lambda_opt, iter] = SQP( ...
    x0, lambda0, @fc_etagement, h, H0, init_method, rho, ...
    max_iter, max_evals, bornes_inf, bornes_sup);
%% ================== RÉSULTATS ==================

% Recalcul objectif et contrainte
[f_opt, c_opt] = fc_etagement(x_opt);

% Données structurelles (doivent être cohérentes avec la fonction objectif)
k = [0.10; 0.15; 0.20];

% Masses d'ergols optimales
m_e1 = x_opt(1);
m_e2 = x_opt(2);
m_e3 = x_opt(3);

% Masses structurelles
m_s1 = k(1) * m_e1;
m_s2 = k(2) * m_e2;
m_s3 = k(3) * m_e3;

fprintf('\n=== RÉSULTATS FINAUX ===\n');

fprintf('Masses d''ergols optimales :\n');
fprintf('  m_e1 = %.0f kg\n', m_e1);
fprintf('  m_e2 = %.0f kg\n', m_e2);
fprintf('  m_e3 = %.0f kg\n', m_e3);

fprintf('\nMasses structurelles :\n');
fprintf('  m_s1 = %.0f kg\n', m_s1);
fprintf('  m_s2 = %.0f kg\n', m_s2);
fprintf('  m_s3 = %.0f kg\n', m_s3);

fprintf('\nMasse totale au décollage : %.0f kg\n', f_opt);
fprintf('Violation de contrainte   : %.3e\n', c_opt);
