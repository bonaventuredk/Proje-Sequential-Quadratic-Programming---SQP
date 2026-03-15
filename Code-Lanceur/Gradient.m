function [gradf, gradc] = Gradient(fc, x, h)
    % Gradient:  Calcule le gradient de la fonction objectif et des contraintes
    %       par différences finies.
    %
    %   Entrées :
    %       fc : fonction renvoyant [f(x), c(x)]
    %       x  : vecteur des variables
    %       h  : incréments pour les différences finies
    %
    %   Sorties :
    %       gradf : gradient de la fonction objectif
    %       gradc : gradient des contraintes

    % Évaluation de f(x) et c(x) au point actuel
    [fx, cx] = fc(x);
    global nfonc;
    nfonc = nfonc + 1;

    % Initialisation des matrices de gradients
    gradf = zeros(length(x), 1);
    gradc = zeros(length(cx), length(x));

    % Boucle de calcul des gradients
    for i = 1:length(x)
        xh = x;                 % Copie de x
        xh(i) = xh(i) + h(i);   % Modification de la i-ème composante

        [fxh, cxh] = fc(xh);    % Évaluation en x modifié
        nfonc = nfonc + 1;
        gradf(i) = (fxh - fx) / h(i);    % Gradient de f
        gradc(:, i) = (cxh - cx) / h(i); % Gradient de c
    end
end