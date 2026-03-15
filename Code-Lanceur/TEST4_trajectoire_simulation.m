%% ========================================================================
%  PROJET OPTIMISATION LANCEUR SPATIAL
%  PARTIE 2 : SIMULATION DE TRAJECTOIRE (DYNAMIQUE DU VOL)
% =========================================================================
%
%  Description :
%     Ce script récupère la configuration du lanceur issue de la Partie 1
%     et effectue une simulation  (intégration ODE) avec des angles thetas donnés.
%     Il permet de valider le modèle physique avant optimisation et surtout
%     de constater que la masse finale obtenue correspond bien à la charge utile.
%
%  Entrées :
%     - Masses calculées dans la Partie 1
%     - Paramètres propulsifs (Ve, alpha_init)
%
%  Sorties :
%     - Graphes de l'état du lanceur (Altitude, Vitesse, Masse, Position)
% =========================================================================

clear all; clc; close all;

fprintf('==========================================================\n');
fprintf('        PARTIE 2 : SIMULATION DE TRAJECTOIRE (TEST)       \n');
fprintf('==========================================================\n');

%% 1. CHARGEMENT DE LA CONFIGURATION (Issue de la Partie 1)
%  --------------------------------------------------------
global Ve

% Données physiques
Ve = [2600; 3000; 4400];      % m/s
Rt = 6378137;                 % Rayon Terrestre
mu_pay = 1250;                % Charge utile

% Masses optimales (Résultat de l'analyse étagement ~43.6 tonnes)
masses_ergols    = [22484.55; 10586.30; 4596.51]; 
masses_structure = [ 2248.45; 1587.94;  919.30];

fprintf('Configuration chargée : Masse au décollage ~%.2f tonnes\n', ...
    (sum(masses_ergols)+sum(masses_structure)+mu_pay)/1000);

%% 2. PARAMÈTRES DE LA SIMULATION
%  ------------------------------

% Paramètres propulsifs (Accélérations initiales fixées)
alpha_init = [25; 10; 10]; 

% Loi de commande TEST (Angles d'incidence theta en radians)
% C'est ce vecteur que le SQP optimisera dans la Partie 3.
% Ici, on met des valeurs fixes pour tester la physique.
theta_deg = [20; -10; 20; 10];
theta_commande = deg2rad(theta_deg);

% Calcul des caractéristiques propulsives pour chaque étage
T = zeros(3,1); q = zeros(3,1); tc = zeros(3,1); M_allumage = zeros(3,1);

% --- Calcul séquentiel ---
% Etage 1
M_allumage(1) = sum(masses_ergols) + sum(masses_structure) + mu_pay;
T(1)  = alpha_init(1) * M_allumage(1); 
q(1)  = T(1) / Ve(1); 
tc(1) = masses_ergols(1) / q(1);

% Etage 2
M_allumage(2) = M_allumage(1) - (masses_ergols(1) + masses_structure(1));
T(2)  = alpha_init(2) * M_allumage(2); 
q(2)  = T(2) / Ve(2); 
tc(2) = masses_ergols(2) / q(2);

% Etage 3
M_allumage(3) = M_allumage(2) - (masses_ergols(2) + masses_structure(2));
T(3)  = alpha_init(3) * M_allumage(3); 
q(3)  = T(3) / Ve(3); 
tc(3) = masses_ergols(3) / q(3);

fprintf('\n--- Séquence de Vol ---\n');
for j=1:3
    fprintf('Etage %d : Poussée = %8.0f N | Durée = %6.2f s\n', j, T(j), tc(j));
end

%% 3. INTÉGRATION NUMÉRIQUE
%  ------------------------
V0 = 100; % Vitesse initiale post-décollage vertical
% Etat initial [Rx, Ry, Vx, Vy, Masse]
Y0 = [0; Rt; V0*sin(theta_commande(1)); V0*cos(theta_commande(1)); M_allumage(1)];

T_total = []; 
Y_total = []; 
t_debut = 0; 
CurrentY = Y0;

fprintf('\nLancement de la simulation (ode45)...\n');
M_avant_sep = zeros(3,1);   % fin combustion (avant largage)
M_apres_sep = zeros(3,1);   % après séparation

t_sep = zeros(3,1);         % Temps de séparation

for j = 1:3
    % Paramètres pour la fonction dérivée
    params.T = T(j);
    params.q = q(j);
    params.theta = theta_commande(j+1); % Theta 1, 2, 3
    
    % Options d'intégration
    options = odeset('RelTol', 1e-5, 'AbsTol', 1e-5);
    
    % Appel du solveur
    [t_out, y_out] = ode45(@(t,y) Eq_Mouvement(t,y,params), [t_debut t_debut+tc(j)], CurrentY, options);
    
    % Stockage
    T_total = [T_total; t_out];
    Y_total = [Y_total; y_out];
    
    % Gestion de la séparation
    Y_fin = y_out(end, :)';

    % Masse en fin de combustion
    M_avant_sep(j) = Y_fin(5);
    t_sep(j) = t_debut + tc(j);
    
    t_debut = t_debut + tc(j);
    
    if j < 3
        % Séparation
        CurrentY = Y_fin;
        CurrentY(5) = Y_fin(5) - masses_structure(j);
    
        % Masse après séparation
        M_apres_sep(j) = CurrentY(5);
    
        fprintf('  -> Séparation Etage %d à t=%.1f s | Masse après sep = %.2f t\n', ...
            j, t_debut, M_apres_sep(j)/1000);
    else
        % Dernier étage : pas de séparation
        M_apres_sep(j) = Y_fin(5)- masses_structure(j);

    end

   

end
fprintf('Simulation terminée.\n');

%% 4. ANALYSE ET TRACÉS
%  --------------------
Alt_finale = norm(Y_fin(1:2)) - Rt;
V_finale = norm(Y_fin(3:4));

fprintf('\nRésultat (Commande non-optimisée) :\n');
fprintf('Altitude finale : %.2f km\n', Alt_finale/1000);
fprintf('Vitesse finale  : %.2f m/s\n', V_finale);

figure('Name', 'Simulation Trajectoire (Test)', 'Color', 'white', 'Position', [100 100 1000 700]);

% Altitude
subplot(2,2,1);
plot(T_total, (sqrt(sum(Y_total(:,1:2).^2,2))-Rt)/1000, 'LineWidth', 2);
grid on; xlabel('Temps (s)'); ylabel('Altitude (km)'); title('Altitude');
yline(200, '--r', 'Cible 200km');

% Vitesse
subplot(2,2,2);
plot(T_total, sqrt(sum(Y_total(:,3:4).^2,2)), 'LineWidth', 2);
grid on; xlabel('Temps (s)'); ylabel('Vitesse (m/s)'); title('Vitesse');
yline(7784, '--r', 'Cible ');

% Masse
subplot(2,2,3);
plot(T_total, Y_total(:,5)/1000, 'Color', 'k');
grid on; xlabel('Temps (s)'); ylabel('Masse (t)'); title('Masse');
yline(1.25, '--r', 'Cible 1.25 t');
% Trajectoire 2D
subplot(2,2,4);
plot(Y_total(:,1)/1000, Y_total(:,2)/1000, 'LineWidth', 2);
axis equal; grid on; xlabel('X (km)'); ylabel('Y (km)'); title('Trajectoire 2D');
ang=0:0.01:pi; hold on; fill(Rt/1000*cos(ang), Rt/1000*sin(ang), [0.8 0.9 1], 'EdgeColor', 'none');

% Bilan des masses 
fprintf('\n--- Bilan de Masse (après séparations) ---\n');

for j = 1:3
    fprintf('Etage %d :\n', j);
    fprintf('  Fin combustion : %.2f t\n', M_avant_sep(j)/1000);
    fprintf('  Après séparation : %.2f t\n', M_apres_sep(j)/1000);
end

fprintf('Masse finale (orbite) : %.2f t\n', M_apres_sep(3)/1000);
fprintf('Charge utile          : %.2f t\n', mu_pay/1000);
