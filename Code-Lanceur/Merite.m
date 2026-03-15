function F = Merite(fc, xk, rho)
% Merite Fonction de mérite pour l'optimisation SQP
%
%   F = Merite(fc, xk, rho)
%
% Entrées :
%   fc   - Handle de fonction renvoyant [fx, cx], où :
%          fx : valeur de la fonction objectif en xk
%          cx : vecteur des contraintes en xk
%   xk   - Point courant (vecteur)
%   rho  - Paramètre de pénalisation pour les contraintes
%
% Sortie :
%   F    - Valeur de la fonction de mérite

    % Évaluation de la fonction objectif et des contraintes
    [fx, cx] = fc(xk);
    global nfonc;
    nfonc = nfonc + 1;  % Compte l'évaluation
    % Calcul de la fonction de mérite avec pénalisation L1 sur les contraintes
    F = fx + rho * sum(abs(cx));
end
