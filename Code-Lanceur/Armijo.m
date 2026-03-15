function [x_new, indicateur] = Armijo(xk, ck, dQP, fc, gradfk, rho)
% Armijo: Ligne de recherche et contrôle de direction descendante
%
%   [x_new, indicateur] = Armijo(xk, ck, dQP, fc, gradfk, rho)
%
% Entrées :
%   xk      - Point courant
%   ck      - Valeur des contraintes au point courant
%   dQP     - Direction proposée par le sous-problème QP
%   fc      - Handle de fonction renvoyant [fx, cx] pour un point donné
%   gradfk  - Gradient de la fonction objectif en xk
%   rho     - Paramètre de pénalisation des contraintes
%
% Sorties :
%   x_new       - Nouveau point après Armijo / ligne de recherche
%   indicateur  - Indicateur de validité de la direction
%                 0 : direction descendante acceptée
%                 1 : direction non descendante OU recherche linéaire échouée
%

    % --- GLOBALISATION option A : bornes récupérées via global (pour garder la même signature)
    global bornes_inf_global bornes_sup_global
    % -------------------------------------------------------------------------------

    % Vérification de la direction descendante
    F_prime = gradfk' * dQP - rho * norm(ck, 1);
    indicateur = 0;  % 0 = OK, 1 = échec

    % Petite tolérance plus fine (robuste numériquement en fin d'optimisation)
    if F_prime > 1e-12
        x_new = xk;      % Il n'y a pas de déplacement
        indicateur = 1;
        return;
    else
        % Choix du paramètre Armijo
        c1 = 1e-1;
        % ================================================

        % Ligne de recherche Armijo
        s = 1.0;                 % pas initial
        max_iter_armijo = 50;    % nombre max d'itérations
        F_courant = Merite(fc, xk, rho);  % valeur actuelle de la fonction de mérite
        iter = 0;

        % --- GLOBALISATION option A : on projette AVANT de tester Armijo
        x_trial = ProjectionBornes(xk + s * dQP, bornes_inf_global, bornes_sup_global);

        % Si la projection annule le pas (point inchangé), on déclare échec
        if norm(x_trial - xk, Inf) < 1e-12
            x_new = xk;
            indicateur = 1;
            return;
        end

        F_trial = Merite(fc, x_trial, rho);
        % -----------------------------------------------------------------

        while (F_trial > F_courant + c1 * s * F_prime) && (iter < max_iter_armijo)
            s = s / 2;           % réduction du pas
            iter = iter + 1;

            % --- projection à chaque essai de pas
            x_trial = ProjectionBornes(xk + s * dQP, bornes_inf_global, bornes_sup_global);

            % Si la projection annule le pas, on déclare échec
            if norm(x_trial - xk, Inf) < 1e-12
                x_new = xk;
                indicateur = 1;
                return;
            end

            F_trial = Merite(fc, x_trial, rho);
        end

        % Si on a trouvé un pas acceptable
        x_new = x_trial;

        % Si Armijo échoue (pas accepté après max itérations) : on signale un échec au SQP
        if iter == max_iter_armijo
            warning('Armijo: maximum d''itérations Armijo atteint.');
            x_new = xk;
            indicateur = 1;
            return;
        end
    end
end