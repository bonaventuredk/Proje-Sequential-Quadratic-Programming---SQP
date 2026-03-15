function [Alt, Vr, V] = rejouer_simu(x)
% REJOUER_SIMU Simule le vol d'une fusée à plusieurs étages
%
% Entrées :
%   x : vecteur des paramètres d'angle [theta_initial; theta_etage2; theta_etage3; ...]
%       - x(1) : angle initial de lancement (rad)
%       - x(2:4) : angles de poussée pour les étages 1 à 3 (rad)
%
% Sorties :
%   Alt : altitude finale par rapport au rayon terrestre (m)
%   Vr  : vitesse radiale finale (m/s)
%   V   : vitesse finale totale (m/s)
%
% Variables globales utilisées :
%   masses_ergols     : vecteur des masses de carburant pour chaque étage
%   masses_structure  : vecteur des masses structurelles pour chaque étage
%   mu                : masse de la charge utile
%   Ve                : vecteur des vitesses d'éjection des gaz pour chaque étage
%   Rt                : rayon terrestre

global masses_ergols masses_structure mu Ve Rt

% Initialisation des coefficients alpha pour la poussée de chaque étage
alpha_init = [15; 10; 10];

% Pré-allocation des vecteurs pour les calculs
T = zeros(3,1);     % poussée de chaque étage
q = zeros(3,1);     % débit massique
tc = zeros(3,1);    % temps de combustion de chaque étage
M = zeros(3,1);     % masse totale de l'étage

% Calcul des masses, poussées, débits et durées de combustion pour chaque étage
M(1) = sum(masses_ergols) + sum(masses_structure) + mu;
T(1) = alpha_init(1) * M(1);
q(1) = T(1) / Ve(1);
tc(1) = masses_ergols(1) / q(1);

M(2) = M(1) - (masses_ergols(1) + masses_structure(1));
T(2) = alpha_init(2) * M(2);
q(2) = T(2) / Ve(2);
tc(2) = masses_ergols(2) / q(2);

M(3) = M(2) - (masses_ergols(2) + masses_structure(2));
T(3) = alpha_init(3) * M(3);
q(3) = T(3) / Ve(3);
tc(3) = masses_ergols(3) / q(3);

% Conditions initiales : position (X,Y), vitesse (Vx, Vy), masse totale
V0 = 100;  % vitesse initiale du corps (m/s)
Y = [0; Rt; V0*sin(x(1)); V0*cos(x(1)); M(1)]; % [X; Y; Vx; Vy; M]
t = 0;  % temps initial

% Boucle sur les 3 étages
for j = 1:3
    % Création de la structure params pour l'étage j
    p.T = T(j);          % poussée de l'étage
    p.q = q(j);          % débit massique
    p.theta = x(j+1);    % angle de poussée pour cet étage

    % Options pour l'ODE solver
    opt = odeset('RelTol',1e-5,'AbsTol',1e-5); 

    % Résolution des équations du mouvement avec ode45
    % On utilise une fonction anonyme pour passer la structure p
    [~, y] = ode45(@(tk, yk) Eq_Mouvement(tk, yk, p), [t t+tc(j)], Y, opt);

    % Mise à jour de l'état final de l'étage pour le suivant
    Y = y(end, :)';
    t = t + tc(j);       % mise à jour du temps
    if j < 3
        Y(5) = Y(5) - masses_structure(j);  % séparation de la structure de l'étage
    end
end

% Calcul de l'altitude finale, vitesse radiale et vitesse totale
R = norm(Y(1:2));       % distance au centre de la Terre
V = norm(Y(3:4));       % vitesse totale
Alt = R - Rt;            % altitude par rapport à la surface
Vr = (Y(1)*Y(3) + Y(2)*Y(4)) / R;  % vitesse radiale
end
