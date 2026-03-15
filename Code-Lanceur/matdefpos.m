function Hm = matdefpos(H)
% matdefpos: Rend une matrice symétrique définie positive
%
%   Hm = matdefpos(H)
%
% Entrées :
%   H  - Matrice carrée (supposée proche de symétrique)
%
% Sortie :
%   Hm - Matrice symétrique et définie positive
%
    % Symétrisation pour éviter les erreurs numériques
    H = (H + H') / 2;

    % Calcul des valeurs propres
    [~, D] = eig(H);
    lambda_min = min(diag(D));

    % Si la plus petite valeur propre <= 0, rendre H définie positive
    if lambda_min <= 0
        tau = -lambda_min + 1e-6;       % petit décalage pour la positivité
        Hm = H + tau * eye(size(H));    % ajustement sur la diagonale
    else
        Hm = H;                         % déjà définie positive
    end
end