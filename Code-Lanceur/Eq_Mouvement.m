function dY = Eq_Mouvement(t, Y, params)
% Eq_Mouvement:  Modèle dynamique du lanceur (Equations du Mouvement)
%
%   dY = derivee(t, Y, params)
%
% Description :
%   Calcule les dérivées temporelles de l'état du lanceur en prenant en
%   compte la Gravité, la Traînée atmosphérique et la Poussée orientable.
%   Cette fonction est appelée par ode45.
%
% Entrées :
%   t      : Temps actuel (s)
%   Y      : Vecteur d'état [5x1]
%            Y(1) = Rx (Position X géocentrique)
%            Y(2) = Ry (Position Y géocentrique)
%            Y(3) = Vx (Vitesse X)
%            Y(4) = Vy (Vitesse Y)
%            Y(5) = M  (Masse instantanée)
%   params : Structure des commandes
%            params.T     : Poussée (N)
%            params.q     : Débit massique (kg/s)
%            params.theta : Angle d'incidence commandé (rad)
%
% Sortie :
%   dY     : Vecteur dérivée [5x1] (Vx, Vy, ax, ay, dM/dt)
%
% =========================================================================

    %% 1. EXTRACTION DE L'ÉTAT
    %  -----------------------
    Rx = Y(1);
    Ry = Y(2);
    Vx = Y(3);
    Vy = Y(4);
    M  = Y(5);

    % Normes
    R_vec = [Rx; Ry];
    R = norm(R_vec);
    V_vec = [Vx; Vy]; 
    V = norm(V_vec);

    %% 2. MODÈLE ENVIRONNEMENTAL
    %  -------------------------
    mu_terre = 3.986e14;  % Constante gravitationnelle (m3/s2)
    Rt       = 6378137;   % Rayon terrestre (m)
    H        = R - Rt;    % Altitude (m)
    
    % Modèle Atmosphère Exponentiel
    rho0 = 1.225;         % Densité sol
    Hs   = 7000;          % Hauteur d'échelle
    if H > 0
        rho = rho0 * exp(-H/Hs);
    else
        rho = rho0;
    end

    %% 3. CALCUL DES FORCES
    %  --------------------
    
    % A) Gravité (attraction centrale)
    % W = -mu * M / R^2 * (R/R)
    W_vec = - (mu_terre / R^3) * R_vec * M;

    % B) Traînée Aérodynamique
    % D = -0.5 * rho * S * Cx * V * V_vec
    % Ici groupé dans un coefficient 'cx' global
    cx_global = 0.1;
    D_vec = -cx_global * rho * V * V_vec;

    % C) Poussée Propulsive
    % Définition du repère local (Freinet)
    er = R_vec / R;           % Verticale locale
    eh = [-Ry; Rx] / R;       % Horizontale locale
    
    % Calcul de la pente de vitesse (Gamma)
    if V > 1e-3
        sin_gamma = dot(R_vec, V_vec) / (R * V);
        sin_gamma = max(-1, min(1, sin_gamma)); % Protection numérique
        gamma = asin(sin_gamma);
    else
        gamma = pi/2; % Vertical au décollage
    end
    
    % Direction de Poussée u = Gamma + Theta (Incidence)
    angle_poussee = gamma + params.theta;
    u_vec = eh * cos(angle_poussee) + er * sin(angle_poussee);
    
    T_vec = params.T * u_vec;
    
    %% 4. PRINCIPE FONDAMENTAL DE LA DYNAMIQUE
    %  ---------------------------------------
    % Somme des Forces = M * Accélération
    Accel = (T_vec + W_vec + D_vec) / M;
    
    % Construction de la dérivée
    dY = zeros(5, 1);
    dY(1) = Vx;           % Vitesse X
    dY(2) = Vy;           % Vitesse Y
    dY(3) = Accel(1);     % Accélération X
    dY(4) = Accel(2);     % Accélération Y
    dY(5) = -params.q;    % Variation de Masse (Débit sortant)
end