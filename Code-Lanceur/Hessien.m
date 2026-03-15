function Hk = Hessien(gradfk1, gradfk, gradck1, gradck, Hk1, init, lambdak, xk, xk1)
% HESSIEN Met à jour l'approximation de Hessien pour l'optimisation SQP
%
%   Hk = HESSIEN(gradfk1, gradfk, gradck1, gradck, Hk1, init, lambdak, xk, xk1)
%
% Entrées :
%   gradfk1  - Gradient de la fonction objectif au pas k-1
%   gradfk   - Gradient de la fonction objectif au pas k
%   gradck1  - Gradient des contraintes au pas k-1 (matrice)
%   gradck   - Gradient des contraintes au pas k (matrice)
%   Hk1      - Hessien approximatif au pas k-1
%   init     - Indicateur de la méthode de mise à jour
%              1 : BFGS
%              2 : SR1
%   lambdak  - Multiplicateurs de Lagrange au pas k
%   xk       - Point courant
%   xk1      - Point précédent
%
% Sortie :
%   Hk       - Nouvelle approximation de Hessien
%
% Description :
%   Cette fonction met à jour l'approximation de Hessien utilisée dans
%   l'optimisation séquentielle quadratique (SQP). Selon le paramètre
%   'init', elle utilise soit la mise à jour BFGS soit la mise à jour SR1.
%
%   On calcule les vecteurs d = xk - xk1 et
%   y = (gradfk + gradck' * lambdak) - (gradfk1 + gradck1' * lambdak)
%   puis on applique la formule de mise à jour choisie.

    % Différences entre itérations
    d = xk - xk1;
    y = (gradfk + gradck' * lambdak) - (gradfk1 + gradck1' * lambdak);

    % Mise à jour selon la méthode choisie
    if init == 1 % BFGS
        den2 = y' * d;
        den1 = d' * Hk1 * d;

        if den2 > 1e-10 && abs(den1) > 1e-12
            % Formule BFGS
            Hk = Hk1 - (Hk1 * d * d' * Hk1) / den1 + (y * y') / den2;
        else
            Hk = Hk1; % Pas de mise à jour si condition de positivité / num. violée
        end

    elseif init == 2 % SR1
        s = y - Hk1 * d;
        den = d' * s;

        if abs(den) > 1e-8
            % Formule SR1
            Hk = Hk1 + (s * s') / den;
        else
            Hk = Hk1; % Pas de mise à jour si dénominateur trop petit
        end
    else
        Hk = Hk1; % Valeur par défaut si init mal renseigné
    end

    % Symétrisation pour éviter les erreurs numériques
    Hk = (Hk + Hk') / 2;
end