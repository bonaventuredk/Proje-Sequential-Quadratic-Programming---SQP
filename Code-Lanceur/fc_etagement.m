function [f, c] = fc_etagement(x)
% fc_etagement
% ------------------------------------------------------------
% Fonction objectif et contrainte pour le problème d'étagement
% d'un lanceur spatial à trois étages.
%
% Entrée :
%   x = [m_e1; m_e2; m_e3]
%       m_ej : masse d'ergols de l'étage j (kg)
%
% Sorties :
%   f : fonction objectif (masse totale au décollage)
%   c : contrainte d'égalité (delta-V imposé)
% ------------------------------------------------------------

    %% Variables de décision
    % Masses d'ergols de chaque étage
    m_e1 = x(1);
    m_e2 = x(2);
    m_e3 = x(3);

    %% Données physiques du problème
    % Coefficients structurels des étages
    k = [0.10; 0.15; 0.20];

    % Vitesses d'éjection effectives (m/s)
    v_e = [2600; 3000; 4400];

    % Masse utile (kg)
    m_u = 1250;

    %% Calcul des masses (du dernier étage vers le premier)
    % Étape 4 : charge utile
    M_i4 = m_u;

    % Étape 3
    M_r3 = M_i4 + k(3) * m_e3;   % masse résiduelle après combustion
    M_i3 = M_r3 + m_e3;         % masse initiale de l'étage 3

    % Étape 2
    M_r2 = M_i3 + k(2) * m_e2;
    M_i2 = M_r2 + m_e2;

    % Étape 1
    M_r1 = M_i2 + k(1) * m_e1;
    M_i1 = M_r1 + m_e1;

    %% Fonction objectif
    % Minimisation de la masse totale au décollage
    f = M_i1;

    %% Calcul du delta-V total (équation de Tsiolkovski)
    delta_v1 = v_e(1) * log(M_i1 / M_r1);
    delta_v2 = v_e(2) * log(M_i2 / M_r2);
    delta_v3 = v_e(3) * log(M_i3 / M_r3);

    delta_v = delta_v1 + delta_v2 + delta_v3;

    %% Contrainte d'égalité
    % Delta-V requis pour la mission
    delta_v_req = 7784 * 1.2;   % (m/s)

    % Contrainte : c(x) = 0
    c = delta_v - delta_v_req;

end
