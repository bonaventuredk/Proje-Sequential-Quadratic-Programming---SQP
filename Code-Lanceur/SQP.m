function [xk, lambdaQP, iter] = SQP(xk, lambdak, fc, h, Hk, init, rho, iterSQP, max_evals, bornes_inf, bornes_sup)
% SQP Implémentation d'une méthode SQP pour l'optimisation sous contraintes
%
%   [xk, lambdaQP, iter] = SQP(xk, lambdak, fc, h, Hk, init, rho, iterSQP, max_evals, bornes_inf, bornes_sup)
%
% Entrées :
%   xk          - Point initial
%   lambdak     - Multiplicateurs de Lagrange initiaux
%   fc          - Handle de fonction renvoyant [f(x), c(x)]
%   h           - Pas pour le calcul des gradients numériques
%   Hk          - Hessien initial (approximatif)
%   init        - Méthode de mise à jour du Hessien (1 = BFGS, 2 = SR1)
%   rho         - Paramètre de pénalisation pour les contraintes
%   iterSQP     - Nombre maximal d'itérations SQP
%   max_evals   - Nombre maximal d'évaluations de la fonction fc
%   bornes_inf  - Bornes inférieures pour xk
%   bornes_sup  - Bornes supérieures pour xk
%
% Sorties :
%   xk          - Solution optimale approchée
%   lambdaQP    - Multiplicateurs de Lagrange associés
%   iter        - Nombre d'itérations effectuées
%

    iter = 0;
    tol = 1e-6; 
    n = length(xk); 
    global nfonc;
    nfonc = 0; % compteur des évaluations de fc

    
    global bornes_inf_global bornes_sup_global
    bornes_inf_global = bornes_inf;
    bornes_sup_global = bornes_sup;
    
    % Tolérances (petite correction : valeurs par défaut si globals non définies)
    tol_grad = 1e-6;
    tol_c    = 1e-6;
    global tol_dx;
    global tol_fx;
    if isempty(tol_dx), tol_dx = 1e-8; end
    if isempty(tol_fx), tol_fx = 1e-12; end

    % Initialisations pour la mise à jour du Hessien
    xk_old = xk;
    gradfk_old = [];
    gradck_old = [];

    % Affichage entête
    T = table( ...
    'Size',[0 7], ...
    'VariableTypes',{'double','double','string','double','string','string','double'}, ...
    'VariableNames',{'Iter','nfonc','xk','f(xk)','ck','lambda_k','norm_gradL'});



    while iter < iterSQP && nfonc < max_evals
        % 1) Calcul des gradients et valeurs de la fonction et contraintes
        [gradfk, gradck] = Gradient(fc, xk, h);
        [fk, ck] = fc(xk);
        nfonc = nfonc + 1;

        % 2) Mise à jour du Hessien
        if iter > 0
            Hk = Hessien(gradfk_old, gradfk, gradck_old, gradck, Hk, init, lambdak, xk, xk_old);
        end

        % 3) Stabilisation du Hessien
        Hk = matdefpos(Hk);

        % 4) Résolution du problème QP
        [lambdaQP, dQP] = SolutionPQ(ck, gradck, gradfk, Hk);

        % 5) Armijo 
        reussite = false;
        tentative = 0;
        rho_max = 1e12;

        while ~reussite && rho < rho_max
            [x_new, indicateur] = Armijo(xk, ck, dQP, fc, gradfk, rho);

            if indicateur == 0
                reussite = true;
            else
                % Hessien identité
                Hk = eye(length(xk));

                % Nouveau QP
                [lambdaQP, dQP] = SolutionPQ(ck, gradck, gradfk, Hk);
                
                % ---- PT/ODE : limiter la taille du pas pour éviter échecs Armijo coûteux
                if max(abs(bornes_sup - bornes_inf)) <= 200
                   dmax = 2*ones(size(dQP));
                   dQP = max(-dmax, min(dmax, dQP));
                end
                % ---------------------------------------------------------------

                % Retest de la direction
                [x_new, indicateur] = Armijo(xk, ck, dQP, fc, gradfk, rho);

                if indicateur == 0
                    reussite = true;
                else
                    rho = rho * 2;  % on augmente rho
                    tentative = tentative + 1;
                end
            end
        end

        if ~reussite
            fprintf('rho trop grand (%.3e)', rho);
            break;
        end

        % 6) Calcul des nouveaux gradients et du gradient de Lagrangien
        [gradfk_new, gradck_new] = Gradient(fc, x_new, h);
        gradL_new = gradfk_new + gradck_new' * lambdaQP;

        % 7) Affichage de l'état (tableau bien formaté)

        T(end+1,:) = { ...
            iter, ...
            nfonc, ...
            string(['[', sprintf(' %.6f', xk), ' ]']), ...
            fk, ...
            string(['[', sprintf(' %.6f', ck), ' ]']), ...       
            string(['[', sprintf(' %.6f', lambdaQP), ' ]']), ... 
            norm(gradL_new) };

        

        % 8) Test de convergence (petite correction : compter nfonc + tester contraintes)
        [f_new, c_new] = fc(x_new);
        nfonc = nfonc + 1;

        assert(isscalar(norm(x_new(:) - xk(:), Inf)))
        assert(isscalar(norm(gradL_new(:), 1)))
        assert(isscalar(norm(f_new(:) - fk(:), Inf)))

        if ( max(abs(x_new - xk)) < tol_dx || ...
             norm(gradL_new, 1) < tol_grad || ...
             abs(f_new - fk) < tol_fx ) ...
           && ( norm(c_new, Inf) < tol_c )   % <-- ajout du test de faisabilité
            fprintf('Convergence atteinte après %d itérations\n', iter );
            xk = x_new;
            break;
        end

        % 9) Mise à jour des variables pour l'itération suivante
        xk_old = xk;
        gradfk_old = gradfk;
        gradck_old = gradck;

        xk = x_new;
        lambdak = lambdaQP;
        iter = iter + 1;
        
    end

    % Affichage final
    fprintf('----------------------------------------------------------------------------------------------\n');
    if iter == iterSQP
        fprintf('Maximum d''itérations atteint (%d)\n', iterSQP);
    end
    fprintf('x* = ['); fprintf('%.6f ', xk); fprintf(']\n');
    fprintf('Multiplicateurs lambda = ['); fprintf('%.6f ', lambdaQP); fprintf(']\n');
    disp(T)
end