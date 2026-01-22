function [eta_horaire, sensibilite] = Rendement(T_fluide, T_amb, U_eff, P_global)
    F_r = 0.85;   % Facteur de forme/récupération
    tau_alpha = 0.75; % Transmission-Absorption produit (approx pour double vitrage)
    
    if P_global < 10
        eta_horaire = 0;
    else
        % Equation d'Hottel-Whillier-Bliss
        eta_horaire = F_r * (tau_alpha - (U_eff * (T_fluide - T_amb) / P_global));
    end
    
    eta_horaire = max(0, eta_horaire); % Pas de rendement négatif
    sensibilite = -F_r * U_eff;
    
    fprintf("G = %.1f W/m2 | DT = %.1f K | eta = %.3f\n", P_global, (T_fluide - T_amb), eta_horaire);
end