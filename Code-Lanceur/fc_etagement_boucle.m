function [f, c] = fc_etagement_boucle(x)
% fc_etagement_boucle
% ------------------------------------------------------------
% Fonction objectif et contrainte pour le problème d'étagement
% d'un lanceur spatial à trois étages (version utilisée dans la boucle
% finale)
%
% Entrée :
%   x = [m_e1; m_e2; m_e3]
%       m_ej : masse d'ergols de l'étage j (kg)
%
% Sorties :
%   f : fonction objectif (masse totale au décollage)
%   c : contrainte d'égalité (delta-V imposé)
% ------------------------------------------------------------

    global Ve k_struc mu Vp

    % Masses d'ergols
    m_e1 = x(1);
    m_e2 = x(2);
    m_e3 = x(3);

    % Coefficients structurels
    k1 = k_struc(1);
    k2 = k_struc(2);
    k3 = k_struc(3);

    % Masse utile
    m_u = mu;

    % Calcul des masses (du dernier étage vers le premier)
    M_i4 = m_u;  % après le dernier étage, on a la charge utile

    % Étape 3
    M_r3 = M_i4 + k3 * m_e3;
    M_i3 = M_r3 + m_e3;

    % Étape 2
    M_r2 = M_i3 + k2 * m_e2;
    M_i2 = M_r2 + m_e2;

    % Étape 1
    M_r1 = M_i2 + k1 * m_e1;
    M_i1 = M_r1 + m_e1;

    % Fonction objectif : masse totale au décollage
    f = M_i1;

    % Calcul du delta-V
    delta_v1 = Ve(1) * log(M_i1 / M_r1);
    delta_v2 = Ve(2) * log(M_i2 / M_r2);
    delta_v3 = Ve(3) * log(M_i3 / M_r3);

    delta_v_total = delta_v1 + delta_v2 + delta_v3;

    % Contrainte : delta_v_total doit égaler Vp
    c = delta_v_total - Vp;
end