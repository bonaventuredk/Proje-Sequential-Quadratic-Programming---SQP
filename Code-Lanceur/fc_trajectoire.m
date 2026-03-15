function [f, c] = fc_trajectoire(x)
% FC_TRAJECTOIRE Fonction Coût et Contraintes pour l'optimisation de trajectoire
%
%   [f, c] = fc_trajectoire(x)
%
% Description :
%   Cette fonction simule la trajectoire complète du lanceur pour un jeu
%   donné d'angles de pilotage (x). Elle retourne la performance (vitesse)
%   et le respect des contraintes (altitude, vitesse verticale).
%
% Entrées :
%   x : Vecteur des variables de décision [4x1]
%       x(1) = theta_init (Angle au décollage)
%       x(2) = theta_1    (Incidence Etage 1)
%       x(3) = theta_2    (Incidence Etage 2)
%       x(4) = theta_3    (Incidence Etage 3)
%
% Sorties :
%   f : Fonction coût à minimiser (Opposé de la vitesse finale normalisée)
%   c : Vecteur des contraintes d'égalité [2x1] (Doit valoir 0)
%       c(1) = Erreur d'altitude (km)
%       c(2) = Vitesse verticale résiduelle (hm/s)
%
% =========================================================================

    %% 1. RÉCUPÉRATION DES PARAMÈTRES GLOBAUX
    %  --------------------------------------
    global masses_ergols masses_structure mu Ve Rt Hc

    %% 2. RECALCUL DES CARACTÉRISTIQUES PROPULSIVES
    %  --------------------------------------------
    %  Note : Ces calculs sont redondants avec le script principal mais
    %  nécessaires car le SQP appelle cette fonction de manière autonome.
    
    alpha_init = [15; 10; 10]; % Accélérations initiales requises (m/s²)
    
    % Initialisation des vecteurs
    T  = zeros(3,1); % Poussée (N)
    q  = zeros(3,1); % Débit (kg/s)
    tc = zeros(3,1); % Temps de combustion (s)
    M_allumage = zeros(3,1);

    % --- Etage 1 ---
    M_allumage(1) = sum(masses_ergols) + sum(masses_structure) + mu;
    T(1)  = alpha_init(1) * M_allumage(1); 
    q(1)  = T(1) / Ve(1); 
    tc(1) = masses_ergols(1) / q(1);
    
    % --- Etage 2 ---
    M_allumage(2) = M_allumage(1) - (masses_ergols(1) + masses_structure(1));
    T(2)  = alpha_init(2) * M_allumage(2); 
    q(2)  = T(2) / Ve(2); 
    tc(2) = masses_ergols(2) / q(2);
    
    % --- Etage 3 ---
    M_allumage(3) = M_allumage(2) - (masses_ergols(2) + masses_structure(2));
    T(3)  = alpha_init(3) * M_allumage(3); 
    q(3)  = T(3) / Ve(3); 
    tc(3) = masses_ergols(3) / q(3);

    %% 3. SIMULATION NUMÉRIQUE (HAUTE PRÉCISION)
    %  -----------------------------------------
    
    % Conditions initiales (Après le court décollage vertical théorique)
    V0 = 100; 
    Y_courant = [0; Rt; V0*sin(x(1)); V0*cos(x(1)); M_allumage(1)];
    t_debut = 0;
    
    % Boucle sur les 3 étages
    for j = 1:3
        t_fin = t_debut + tc(j);
        
        % Mise à jour des paramètres pour l'intégrateur
        params.theta = x(j+1); % Commande d'incidence pour l'étage j
        params.T = T(j);
        params.q = q(j);
        
        % --- PARAMÈTRES ODE CRUCIAUX ---
        % MaxStep = 1.0s force l'intégrateur à faire des petits pas.
        % Cela lisse le "bruit numérique" et permet au SQP de calculer
        % un gradient correct. Sans ça, l'optimisation échoue.
        options = odeset('RelTol', 1e-6, 'AbsTol', 1e-6, 'MaxStep', 1.0);
        
        % Intégration
        [~, y_out] = ode45(@(t,y) Eq_Mouvement(t,y,params), [t_debut t_fin], Y_courant, options);
        
        % État final de l'étage
        Y_fin = y_out(end, :)';
        t_debut = t_fin;
        
        % Gestion de la séparation (sauf après le dernier étage)
        if j < 3
            Y_courant = Y_fin;
            % On soustrait la masse de structure larguée
            Y_courant(5) = Y_courant(5) - masses_structure(j);
        end
    end

    %% 4. CALCUL DU COÛT ET DES CONTRAINTES
    %  ------------------------------------
    
    % Extraction de l'état final
    Rx = Y_fin(1); Ry = Y_fin(2);
    Vx = Y_fin(3); Vy = Y_fin(4);
    
    R_final = norm([Rx; Ry]);
    V_final = norm([Vx; Vy]);
    
    % Calcul des grandeurs physiques d'intérêt
    H_final  = R_final - Rt;                  % Altitude (m)
    Vr_final = (Rx*Vx + Ry*Vy) / R_final;     % Vitesse radiale (m/s)
    
    % --- NORMALISATION (SCALING) ---
    % Le SQP fonctionne mieux si toutes les valeurs (f et c) sont 
    % grossièrement du même ordre de grandeur (entre 1 et 100).
    
    % Fonction Coût (f) : Maximiser la vitesse tangentielle
    % On minimise l'opposé. Division par 100 pour ramener ~8000 à ~80.
    f = -V_final / 100; 
    
    % Contrainte 1 (c1) : Altitude finale = Hc
    % Division par 1000 => Erreur exprimée en km.
    c1 = (H_final - Hc) / 1000; 
    
    % Contrainte 2 (c2) : Vitesse verticale = 0 (Injection horizontale)
    % Division par 100 => Erreur exprimée en centaines de m/s.
    c2 = Vr_final / 100;
    
    % Assemblage des contraintes d'égalité
    c = [c1; c2];
    
end