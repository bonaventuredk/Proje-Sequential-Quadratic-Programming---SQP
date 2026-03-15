function [f, c] = fc_Ariane1(x)
        m_e1 = x(1); m_e2 = x(2); m_e3 = x(3);
        
        % Données
        k = [0.1101; 0.1532; 0.2154];
        v_e = [2647.2; 2922.4; 4344.3];
        m_u = 1700;
        
        % Calcul des masses
        M_i4 = m_u;
        M_r3 = M_i4 + k(3) * m_e3;
        M_i3 = M_r3 + m_e3;
        
        M_r2 = M_i3 + k(2) * m_e2;
        M_i2 = M_r2 + m_e2;
        
        M_r1 = M_i2 + k(1) * m_e1;
        M_i1 = M_r1 + m_e1;
        
        % Fonction objectif: masse totale
        f = M_i1;
        
        % Calcul du ΔV
        delta_v1 = v_e(1) * log(M_i1 / M_r1);
        delta_v2 = v_e(2) * log(M_i2 / M_r2);
        delta_v3 = v_e(3) * log(M_i3 / M_r3);
        delta_v = delta_v1 + delta_v2 + delta_v3;
        
        % Contrainte: ΔV = 11527 m/s
        c = delta_v - 11527;
end