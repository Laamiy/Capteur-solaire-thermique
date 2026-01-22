function [hrc, hci, hv, hcv, hrvn, hca, hvvn, hrvv] = resistance(epvitre, episol, eplamair, Tvc, Tv1e, Tv1i, Tv2e, Tv2i, Tn, Vv, Lcapt)
    sigma = 5.67e-8;
    ev = 0.9; en = 0.95;
    lamdav = 1.2; lamdai = 0.04; lamdaa = 0.026;
    
    % Sécurité : Empêcher les calculs avec des valeurs proches de zéro ou négatives (Kelvin)
    Tv1e = max(Tv1e, 270); Tn = max(Tn, 270); 
    
    % 1. Radiation vers le ciel (Correction de la puissance 4)
    % On utilise une approche plus stable pour hrc
    hrc = sigma * ev * (Tv1e^2 + Tvc^2) * (Tv1e + Tvc);
    
    % 2. Radiation entre surfaces (Double Vitrage)
    % Formule standard pour cavités entre plaques infinies
    hrvv = sigma * (Tv2e^2 + Tv1i^2) * (Tv2e + Tv1i) / (1/ev + 1/ev - 1);
    hrvn = sigma * (Tn^2 + Tv2i^2) * (Tn + Tv2i) / (1/en + 1/ev - 1);
    
    % 3. Convection et Conduction
    hv = 5.7 + 3.8 * Vv; 
    hcv = lamdav / epvitre;
    hci = lamdai / episol;
    
    % 4. Convection Naturelle dans la lame d'air (Nu stable)
    dT = max(0.5, abs(Tn - Tv2i));
    Tm = (Tn + Tv2i) / 2;
    beta = 1/Tm;
    Ra = (9.81 * beta * dT * (eplamair^3)) / (15e-6 * 22e-6); % Approx nu et alpha
    
    % Nusselt simplifié pour éviter les oscillations
    Nu = 1 + 1.44 * max(0, 1 - 1708/Ra); 
    hvvn = Nu * lamdaa / eplamair;
    hca = lamdaa / eplamair; % Conduction pure
end