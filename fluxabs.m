function [Pv1, Pv2, Pn] = fluxabs(an1, an2, ak, epvitre, surf, ainc, Pdir1, Pdiftot)
    % Modèle pour Vitre 1, Vitre 2 et Absorbeur
    % theta_diffuse = 60 deg est une approximation standard
    teta_diff = 60 * pi / 180;
    
    % Calcul des propriétés pour un seul vitrage (Transmissivité tau, Réflectivité rho)
    [tau_dir, rho_dir, alpha_dir] = single_glaze_optics(ainc, an1, an2, ak, epvitre);
    [tau_dif, rho_dif, alpha_dif] = single_glaze_optics(teta_diff, an1, an2, ak, epvitre);

    % Système à double vitrage (Multi-réflexions entre les deux vitres)
    % Formule simplifiée pour double vitrage identique
    tau_double_dir = (tau_dir^2) / (1 - rho_dir^2);
    tau_double_dif = (tau_dif^2) / (1 - rho_dif^2);
    
    % Absorption par vitre (V1 capte le direct, V2 capte ce qui traverse V1)
    alpha_v1_dir = alpha_dir * (1 + (tau_dir * rho_dir) / (1 - rho_dir^2));
    alpha_v2_dir = (alpha_dir * tau_dir) / (1 - rho_dir^2);
    
    alpha_v1_dif = alpha_dif * (1 + (tau_dif * rho_dif) / (1 - rho_dif^2));
    alpha_v2_dif = (alpha_dif * tau_dif) / (1 - rho_dif^2);

    % Flux finaux
    Pv1 = (Pdir1 * alpha_v1_dir + Pdiftot * alpha_v1_dif) * surf;
    Pv2 = (Pdir1 * alpha_v2_dir + Pdiftot * alpha_v2_dif) * surf;
    
    % Absorbeur
    alphan = 0.95;
    Pn = (Pdir1 * tau_double_dir + Pdiftot * tau_double_dif) * alphan * surf;
end

function [tau, rho, alpha] = single_glaze_optics(theta1, n1, n2, ak, ep)
    if theta1 >= pi/2, tau=0; rho=1; alpha=0; return; end
    theta2 = asin(n1/n2 * sin(theta1));
    % Fresnel (moyenne des polarisations)
    r_par = (tan(theta1-theta2)/tan(theta1+theta2))^2;
    r_per = (sin(theta1-theta2)/sin(theta1+theta2))^2;
    r = 0.5 * (r_par + r_per);
    
    % Absorption (Loi de Bouguer)
    a = exp(-ak * ep / cos(theta2));
    
    % Combinaison réflexion/absorption
    rho = r * (1 + (a^2 * (1-r)^2) / (1 - r^2 * a^2));
    tau = (a * (1-r)^2) / (1 - r^2 * a^2);
    alpha = 1 - rho - tau;
end