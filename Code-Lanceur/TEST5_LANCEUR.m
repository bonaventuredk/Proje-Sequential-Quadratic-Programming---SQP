%% ========================================================================
%  PROJET OPTIMISATION LANCEUR SPATIAL
%  MAIN : BOUCLE DE DIMENSIONNEMENT ITÉRATIVE 
% =========================================================================
%
%  Description :
%     Ce script automatise la boucle complète 
%     1. Dimensionnement du lanceur (SQP Etagement)
%     2. Optimisation de la trajectoire (SQP Trajectoire)
%     3. Comparaison Vitesse Réelle vs Vitesse cible
%     4. Mise à jour des pertes estimées et ré-itération
%
% =========================================================================

clear all; clc; close all;

fprintf('==========================================================\n');
fprintf('        BOUCLE DE DIMENSIONNEMENT AUTOMATIQUE             \n');
fprintf('==========================================================\n');

%% 1. PARAMÈTRES GLOBAUX PARTAGÉS
global masses_ergols masses_structure mu Ve Rt Hc Vp k_struc

% Données Physiques
Ve = [2600; 3000; 4400];
k_struc = [0.10; 0.15; 0.20];
Rt = 6378137;
Hc = 200000;
mu = 1250;

% Vitesse orbitale requise (Cible physique indépassable)
Vc_cible = sqrt(3.986e14 / (Rt + Hc)); % ~7784 m/s

%% 2. INITIALISATION DE LA BOUCLE
% Estimation initiale des pertes (On part volontairement un peu bas)
pertes_estimees = 1300; 

convergence = false;
iter_boucle = 0;
max_iter_boucle = 5; % Sécurité
tol_vitesse = 10;    % On veut être précis à +/- 10 m/s près

% Historique pour le rapport
hist_M0 = [];
hist_Vfinal = [];
hist_pertes = [];
hist_Altitude = []; % Historique des altitudes finales
hist_Angles = {};   % Historique des angles theta par itération 

fprintf('Vitesse Orbitale Requise : %.2f m/s\n', Vc_cible);
fprintf('Altitude Cible : %.2f km\n', Hc/1000);
fprintf('----------------------------------------------------------\n');

%% 3. BOUCLE PRINCIPALE 
% Initialisation pour l'étagement SQP
x0_etag = [30000; 10000; 5000];  % point initial pour les masses d'ergols
lambda0_etag = 0;
h_etag = [1e-3; 1e-3; 1e-3];
H0_etag = eye(3);
init_method_etag = 1;   % BFGS
rho_etag = 1;
max_iter_etag = 100;
max_evals_etag = 1000;
bornes_inf_etag = [0; 0; 0];
bornes_sup_etag = [Inf; Inf; Inf];

while ~convergence && iter_boucle < max_iter_boucle
    iter_boucle = iter_boucle + 1;
    fprintf('\n>>> ITÉRATION GLOBALE %d\n', iter_boucle);
    
    % --- ÉTAPE A : DIMENSIONNEMENT (ÉTAGEMENT) ---
    Vp = Vc_cible + pertes_estimees;
    
    fprintf('   A. Dimensionnement pour Vp = %.2f m/s (Pertes=%.0f)...\n', Vp, pertes_estimees);
    
    % Appel SQP pour l'étagement
    [x_etag_opt, lambda_etag_opt, iter_etag] = SQP( ...
        x0_etag, lambda0_etag, @fc_etagement_boucle, h_etag, H0_etag, ...
        init_method_etag, rho_etag, max_iter_etag, max_evals_etag, ...
        bornes_inf_etag, bornes_sup_etag);
    
    % Récupération des masses d'ergols optimales
    masses_ergols = x_etag_opt;
    
    % Calcul des masses structurelles et de la masse totale
    masses_structure = k_struc .* masses_ergols;
    
    % Calcul de la masse totale au décollage (M0)
    % On remonte du dernier étage au premier
    m_pay = mu;
    for j = 3:-1:1
        m_pay = m_pay + masses_ergols(j) + masses_structure(j);
    end
    M0_actuel = m_pay;
    
    fprintf('      -> Lanceur dimensionné : M0 = %.2f tonnes\n', M0_actuel/1000);
    
    % Mise à jour du point initial pour la prochaine itération (si nécessaire)
    x0_etag = x_etag_opt;
    
    
    % --- ÉTAPE B : OPTIMISATION TRAJECTOIRE ---
    fprintf('   B. Optimisation de la trajectoire...\n');
    
    % Config SQP Trajectoire (Paramètres rapides pour la boucle)
    x0_traj = [-0.05; 0.0; 0.0; 0.0];
    % On relâche un peu la précision pour que la boucle soit rapide
    % (On remettra la haute précision pour le tir final)
    
    % Appel SQP Trajectoire
    % Note : fc_trajectoire utilise automatiquement les 'masses_ergols' globales qu'on vient de mettre à jour
    [x_traj_opt, ~, ~] = SQP(x0_traj, [0;0], @fc_trajectoire, 1e-2*ones(4,1), eye(4), 1, 50, 40, 300, -0.6*ones(4,1), 0.6*ones(4,1));
    
    % Stockage des angles optimisés pour cette itération
    angles_opt = x_traj_opt;
    hist_Angles{iter_boucle} = angles_opt;
    
    % --- ÉTAPE C : SIMULATION FINALE POUR MESURE ---
    % On relance une simu précise pour mesurer la vraie vitesse finale
    [~, c_res] = fc_trajectoire(x_traj_opt);
    % Rappel : f = -V_final/100 dans fc_trajectoire
    % Mais on peut recalculer proprement :
    [Altitude_finale, ~, V_simulee_finale] = rejouer_simu(x_traj_opt);
    
    fprintf('      -> Vitesse finale atteinte : %.2f m/s\n', V_simulee_finale);
    fprintf('      -> Altitude finale : %.2f km (cible: %.2f km)\n', Altitude_finale/1000, Hc/1000);
    fprintf('      -> Angles optimisés (rad): θ0=%.3f, θ1=%.3f, θ2=%.3f, θ3=%.3f\n', ...
        angles_opt(1), angles_opt(2), angles_opt(3), angles_opt(4));
    fprintf('      -> Angles optimisés (deg): θ0=%.1f°, θ1=%.1f°, θ2=%.1f°, θ3=%.1f°\n', ...
        rad2deg(angles_opt(1)), rad2deg(angles_opt(2)), rad2deg(angles_opt(3)), rad2deg(angles_opt(4)));
    
    % --- ÉTAPE D : MISE À JOUR ET TEST ---
    ecart = V_simulee_finale - Vc_cible;
    fprintf('   C. Bilan : Ecart = %+.2f m/s\n', ecart);
    
    hist_M0 = [hist_M0; M0_actuel];
    hist_Vfinal = [hist_Vfinal; V_simulee_finale];
    hist_pertes = [hist_pertes; pertes_estimees];
    hist_Altitude = [hist_Altitude; Altitude_finale];
    
    if abs(ecart) < tol_vitesse
        fprintf('\n>>> CONVERGENCE ATTEINTE ! Le lanceur est adapté.\n');
        convergence = true;
        
        % Sauvegarde des résultats de la trajectoire convergée pour les graphiques
        [T_total, Y_total, tc] = simuler_trajectoire_complete(x_traj_opt);
        fprintf('      -> Temps total de vol : %.2f s\n', T_total(end));
        
        % Affichage des temps de combustion
        fprintf('      -> Temps de combustion: Etage 1: %.1f s, Etage 2: %.1f s, Etage 3: %.1f s\n', ...
            tc(1), tc(2), tc(3));
    else
        % Correction des pertes estimées pour le prochain tour
        
        pertes_estimees = pertes_estimees - 0.8 * ecart;
        
        % Sécurité : Pertes ne peuvent pas être négatives
        pertes_estimees = max(100, pertes_estimees);
        
        fprintf('      -> Ajustement des pertes estimées à %.2f m/s\n', pertes_estimees);
    end
end

%% 4. AFFICHAGE FINAL
fprintf('\n==========================================================\n');
fprintf('        RÉSULTATS DE LA BOUCLE DE DIMENSIONNEMENT         \n');
fprintf('==========================================================\n');
fprintf('Iter |  Pertes Est. |  Masse M0 (t) | Vitesse Fin. | Altitude (km) | Ecart Vit.\n');
for i=1:length(hist_M0)
    fprintf(' %2d  |   %7.2f    |    %6.2f     |   %7.2f    |   %8.2f   | %+.2f\n', ...
        i, hist_pertes(i), hist_M0(i)/1000, hist_Vfinal(i), hist_Altitude(i)/1000, hist_Vfinal(i)-Vc_cible);
end

% Affichage des écarts d'altitude
fprintf('\nÉcarts d''altitude par rapport à la cible (%.2f km):\n', Hc/1000);
for i=1:length(hist_Altitude)
    ecart_alt = (hist_Altitude(i) - Hc)/1000; % en km
    fprintf('  Itération %d: %+.2f km (altitude finale: %.2f km)\n', ...
        i, ecart_alt, hist_Altitude(i)/1000);
end

% Affichage détaillé des angles theta par itération
fprintf('\n==========================================================\n');
fprintf('              ANGLES THETA OPTIMISÉS PAR ITÉRATION        \n');
fprintf('==========================================================\n');
fprintf('Note: θ0 = angle de lancement, θ1-θ3 = angles de poussée par étage\n');
fprintf('Iter |   θ0 (rad)   |   θ1 (rad)   |   θ2 (rad)   |   θ3 (rad)   |   θ0 (°)   |   θ1 (°)   |   θ2 (°)   |   θ3 (°)   \n');
fprintf('----------------------------------------------------------------------------------------------------------------------\n');
for i=1:length(hist_Angles)
    angles = hist_Angles{i};
    fprintf(' %2d  |  %+8.4f   |  %+8.4f   |  %+8.4f   |  %+8.4f   |  %+7.1f   |  %+7.1f   |  %+7.1f   |  %+7.1f   \n', ...
        i, angles(1), angles(2), angles(3), angles(4), ...
        rad2deg(angles(1)), rad2deg(angles(2)), rad2deg(angles(3)), rad2deg(angles(4)));
end

% Affichage des angles de la dernière itération (la plus optimale)
fprintf('\n>>> ANGLES OPTIMAUX DE LA DERNIÈRE ITÉRATION (Itération %d):\n', iter_boucle);
if convergence
    fprintf('    CONVERGENCE ATTEINTE - Ce sont les angles retenus pour la mission\n');
end
angles_finaux = hist_Angles{end};
fprintf('    θ0 (angle initial) : %.4f rad (%.1f°)\n', angles_finaux(1), rad2deg(angles_finaux(1)));
fprintf('    θ1 (étage 1)       : %.4f rad (%.1f°)\n', angles_finaux(2), rad2deg(angles_finaux(2)));
fprintf('    θ2 (étage 2)       : %.4f rad (%.1f°)\n', angles_finaux(3), rad2deg(angles_finaux(3)));
fprintf('    θ3 (étage 3)       : %.4f rad (%.1f°)\n', angles_finaux(4), rad2deg(angles_finaux(4)));

% Analyse de l'évolution des angles
if length(hist_Angles) > 1
    fprintf('\n>>> ÉVOLUTION DES ANGLES AU COURS DES ITÉRATIONS:\n');
    fprintf('    Variations entre première et dernière itération:\n');
    angles_init = hist_Angles{1};
    angles_final = hist_Angles{end};
    for i=1:4
        delta_rad = angles_final(i) - angles_init(i);
        delta_deg = rad2deg(delta_rad);
        fprintf('    θ%d: %.4f → %.4f rad (Δ=%+.4f rad, %+.1f°)\n', ...
            i-1, angles_init(i), angles_final(i), delta_rad, delta_deg);
    end
end

%% 5. TRACÉS GRAPHIQUES (SI CONVERGENCE ATTEINTE)
%  --------------------
if convergence && exist('T_total', 'var') && exist('Y_total', 'var')
    Vc_theorique = sqrt(3.986e14 / (Rt + Hc)); % Recalcul pour les graphiques
    
    figure('Name', 'Optimisation Trajectoire Lanceur - Résultats Finaux', 'Color', 'white', 'Position', [100 100 1000 700]);

    % 1. Altitude
    subplot(2,2,1);
    plot(T_total, (sqrt(sum(Y_total(:,1:2).^2,2))-Rt)/1000, 'LineWidth', 2, 'Color', 'b');
    yline(Hc/1000, '--r', sprintf('Cible %.0f km', Hc/1000), 'LineWidth', 1.5);
    grid on; xlabel('Temps (s)'); ylabel('Altitude (km)');
    title('Profil d''Altitude');
    legend('Trajectoire', 'Cible', 'Location', 'SouthEast');
    
    % Ajout des marqueurs de séparation d'étages
    hold on;
    t_separation = cumsum(tc);
    for i = 1:length(t_separation)
        xline(t_separation(i), '--k', sprintf('Sep. Etage %d', i), 'LineWidth', 1, 'Alpha', 0.5);
    end
    hold off;

    % 2. Vitesse
    subplot(2,2,2);
    plot(T_total, sqrt(sum(Y_total(:,3:4).^2,2)), 'LineWidth', 2, 'Color', [0 0.5 0]);
    yline(Vc_theorique, '--r', 'Vitesse Orbitale', 'LineWidth', 1.5);
    grid on; xlabel('Temps (s)'); ylabel('Vitesse (m/s)');
    title('Profil de Vitesse');
    
    % Ajout des marqueurs de séparation d'étages
    hold on;
    for i = 1:length(t_separation)
        xline(t_separation(i), '--k', sprintf('Sep. Etage %d', i), 'LineWidth', 1, 'Alpha', 0.5);
    end
    hold off;

    % 3. Masse
    subplot(2,2,3);
    plot(T_total, Y_total(:,5)/1000, 'LineWidth', 2, 'Color', 'k');
    grid on; xlabel('Temps (s)'); ylabel('Masse (tonnes)');
    title('Evolution de la Masse');
    
    % Annotation des séparations
    hold on;
    for i = 1:length(t_separation)
        xline(t_separation(i), '--k', sprintf('Sep. Etage %d', i), 'LineWidth', 1, 'Alpha', 0.5);
    end
    hold off;
    
    % Calcul et affichage des masses par étage
    fprintf('\n>>> RÉCAPITULATIF DES MASSES:\n');
    fprintf('    Masse totale initiale M0: %.2f tonnes\n', M0_actuel/1000);
    for i = 1:3
        fprintf('    Etage %d: %.2f t ergols + %.2f t structure\n', ...
            i, masses_ergols(i)/1000, masses_structure(i)/1000);
    end
    fprintf('    Masse utile: %.2f tonnes\n', mu/1000);

    % 4. Trajectoire 2D Géocentrique (zoomée)
    subplot(2,2,4);
    plot(Y_total(:,1)/1000, Y_total(:,2)/1000, 'LineWidth', 2, 'Color', 'm');
    hold on; axis equal; grid on;
    xlabel('Distance Sol X (km)'); ylabel('Distance Sol Y (km)');
    title('Trajectoire dans le plan orbital');

    % Remplissage complet de la Terre (demi-cercle)
    ang = linspace(0, pi, 100); 
    fill(Rt/1000*cos(ang), Rt/1000*sin(ang), [0.2 0.5 1], 'EdgeColor', 'none', 'FaceAlpha', 0.7);

    % Cercle de l'orbite cible (200 km)
    R_orbite = Rt + Hc; % rayon orbite = rayon Terre + altitude cible
    theta = linspace(0, 2*pi, 200);
    plot(R_orbite/1000*cos(theta), R_orbite/1000*sin(theta), '--r', 'LineWidth', 1.5);
    text(R_orbite/1000, 0, sprintf('Orbite %.0f km', Hc/1000), 'Color', 'r', 'HorizontalAlignment', 'left');

    % Définition d'un zoom centré sur la trajectoire
    x_min = min(Y_total(:,1))/1000 - 500; % marge de 500 km
    x_max = max(Y_total(:,1))/1000 + 500;
    y_min = Rt/1000 - 500; % marge proche du sol
    y_max = max(Y_total(:,2))/1000 + 500;
    xlim([x_min x_max]);
    ylim([y_min y_max]);
    
    % Ajout du point de départ
    plot(0, Rt/1000, 'ko', 'MarkerSize', 8, 'MarkerFaceColor', 'y', 'DisplayName', 'Départ');
    
    % Ajout du point d'arrivée
    plot(Y_total(end,1)/1000, Y_total(end,2)/1000, 'go', 'MarkerSize', 8, 'MarkerFaceColor', 'g', 'DisplayName', 'Arrivée');
    
    % Ajout de la légende
    legend('Trajectoire', 'Terre', 'Orbite cible', 'Départ', 'Arrivée', 'Location', 'southeast');
    
    hold off;
    
    % Titre général pour la figure
    sgtitle(sprintf('Résultats de l''Optimisation - Itération %d (Convergence atteinte)', iter_boucle), 'FontSize', 14, 'FontWeight', 'bold');
    
    fprintf('\n>>> GRAPHIQUES GÉNÉRÉS AVEC SUCCÈS\n');
else
    fprintf('\n>>> ATTENTION: Pas de convergence atteinte ou données manquantes pour les graphiques.\n');
end

