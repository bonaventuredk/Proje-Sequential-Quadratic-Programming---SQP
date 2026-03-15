function [T_total, Y_total, tc] = simuler_trajectoire_complete(x)
% SIMULER_TRAJECTOIRE_COMPLETE Simule la trajectoire complète d'une fusée multi-étages
%
% Entrées :
%   x : vecteur des angles [theta_initial; theta_etage2; theta_etage3; ...]
%       - x(1) : angle initial de lancement (rad)
%       - x(2:4) : angles de poussée pour chaque étage (rad)
%
% Sorties :
%   T_total : vecteur temps complet de la simulation (s)
%   Y_total : matrice des états complets à chaque instant
%             colonnes : [X, Y, Vx, Vy, M]
%   tc      : vecteur des durées de combustion pour chaque étage (s)
%
% Variables globales utilisées :
%   masses_ergols     : vecteur des masses de carburant pour chaque étage
%   masses_structure  : vecteur des masses structurelles pour chaque étage
%   mu                : masse de la charge utile
%   Ve                : vitesses d'éjection des gaz pour chaque étage
%   Rt                : rayon terrestre

global masses_ergols masses_structure mu Ve Rt

% Coefficients alpha pour la poussée des étages
alpha_init = [15; 10; 10];

% Pré-allocation des vecteurs pour calculs
T = zeros(3,1);     % poussée
q = zeros(3,1);     % débit massique
tc = zeros(3,1);    % temps de combustion
M = zeros(3,1);     % masse totale

% Calcul des masses, poussées, débits et temps de combustion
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
V0 = 100;  % vitesse initiale
Y = [0; Rt; V0*sin(x(1)); V0*cos(x(1)); M(1)]; % [X; Y; Vx; Vy; M]
t = 0;  % temps initial

% Initialisation des vecteurs de sortie
T_total = [];
Y_total = [];

% Boucle sur les 3 étages
for j = 1:3
    % Création de la structure params pour l'étage j
    p.T = T(j);       % poussée de l'étage
    p.q = q(j);       % débit massique
    p.theta = x(j+1); % angle de poussée pour cet étage

    % Options pour l'ODE solver
    opt = odeset('RelTol', 1e-5, 'AbsTol', 1e-5); 

    % Intégration des équations du mouvement pour l'étage j
    [t_seg, y_seg] = ode45(@(tk, yk) Eq_Mouvement(tk, yk, p), [t t+tc(j)], Y, opt);

    % Concaténation des résultats (éviter les doublons de points)
    if j == 1
        T_total = t_seg;
        Y_total = y_seg;
    else
        T_total = [T_total; t_seg(2:end)];
        Y_total = [Y_total; y_seg(2:end,:)];
    end

    % Mise à jour de l'état final de l'étage pour le suivant
    Y = y_seg(end,:)';
    t = t + tc(j);

    % Séparation de la structure (sauf pour le dernier étage)
    if j < 3
        Y(5) = Y(5) - masses_structure(j);
    end
end

end
