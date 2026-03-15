function x_proj = ProjectionBornes(x, bornes_inf, bornes_sup)
    % ProjectionBornes:  Projette chaque composante de x dans les bornes
    %  
    %   Entrées :
    %       x          : vecteur à projeter
    %       bornes_inf : bornes inférieures
    %       bornes_sup : bornes supérieures
    %
    %   Sortie :
    %       x_proj     : vecteur projeté dans les bornes

    % Initialisation
    x_proj = zeros(size(x));

    % Projection composante par composante
    for i = 1:length(x)
        x_proj(i) = max(bornes_inf(i), min(bornes_sup(i), x(i)));
    end
end