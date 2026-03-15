function [lambdaQP, dQP] = SolutionPQ(ck, gradck, gradfk, H)
% SolutionPQ Résolution analytique d'un sous-problème QP linéairement contraint
%
% Entrées :
%   ck       - Valeur des contraintes au point courant
%   gradck   - Matrice des gradients des contraintes
%   gradfk   - Gradient de la fonction objectif
%   H        - Hessien (SPD de préférence)
%
% Sorties :
%   lambdaQP - Multiplicateurs de Lagrange
%   dQP      - Direction QP

    % Résoudre H * X = gradck'
    Hinv_gradcT = H \ gradck';

    % Matrice de Schur
    S = gradck * Hinv_gradcT;

    % Second membre
    rhs = gradck * (H \ gradfk) - ck;

    % Multiplicateurs de Lagrange
    lambdaQP = - S \ rhs;

    % Direction QP
    dQP = - H \ (gradck' * lambdaQP + gradfk);

end
