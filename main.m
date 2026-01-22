%% Simulation de Capteur Solaire Thermique à Double Vitrage
clear; clc; close all;
format compact;

%% 1. Configuration des Paramètres
L = -15*pi/180; jo = 247; xmois = 10; xjour = 1;
orient = 20; ic = 20; 
an1 = 1; an2 = 1.5; ak = 10; 

epvitre = 0.005; eplamair = 0.02; episol = 0.05;
Lcapt = 1.0; lcapt = 0.5; surf = Lcapt * lcapt;

% Propriétés Thermophysiques
Mv = surf * epvitre * 2210; 
Mn = surf * 0.001 * 7850;   
Mf = 1.293 * surf * 0.01;   
Mi = surf * episol * 200;   
Cv = 840; Cn = 860; Cf = 1000; Ci = 670;
Q  = 0.02; 
deltat = 3600; 

%% 2. Données Environnementales
T_ambient = [22, 22.5, 23.7, 25.6, 26.9, 27.5, 27.8, 28.1, 28, 27.7] + 273.15;
Vit_vent  = [1.5, 1.6, 1.5, 1.8, 2, 2.6, 3.1, 2.8, 2.9, 3.2];
jmax      = 1;   

%% 3. Initialisation
n_ech = length(T_ambient);
T_results = zeros(n_ech, 8); 
rendement_vec = zeros(1, n_ech);
sensibilite_vec = zeros(1, n_ech);
T_node = ones(8,1) * T_ambient(1); % Initialisation à l'ambiante

%% 4. Boucle Temporelle
for j = 1:jmax
    fprintf('Simulation Jour %d...\n', j);
    for t_idx = 1:n_ech
        Tsv = t_idx + 6; 
        Tamb = T_ambient(t_idx);
        Vv = Vit_vent(t_idx);
        
        % Température de la voûte céleste (Calcul dynamique)
        Tvc = 0.0552 * (Tamb^1.5); 
        
        % --- Calcul du Rayonnement et Flux ---
        [P_total, ainc, Pdir1, Pdiftot] = irradiation(L, jo, xmois, xjour, orient, ic, Tsv);
        [Pv1, Pv2, Pn] = fluxabs(an1, an2, ak, epvitre, surf, ainc, Pdir1, Pdiftot);
        
        % --- Boucle de Convergence ---
        eps_tol = 1e-4; % Tolérance plus stricte pour la thèse
        err = 1; iter = 0;
        
        while err > eps_tol && iter < 150
            T_old = T_node;
            
            % 1. Coefficients de transfert (Vitrages et pertes)
            [hrc, hci, hv, hcv, hrvn, hca, hvvn, hrvv] = resistance(...
                epvitre, episol, eplamair, Tvc, T_node(1), T_node(2), ...
                T_node(3), T_node(4), T_node(5), Vv, Lcapt);
            
            % 2. Calcul du coefficient de convection forcée (Canal d'air)
            % Pour l'air dans un conduit, hf est plus élevé que la convection naturelle
            ep_canal = 0.02; % Hauteur du canal d'air (m)
            v_fluide = Q / (lcapt * ep_canal);
            % Corrélation classique pour l'air (Duffie & Beckman)
            % hf =  5.7 + 3.8 * v_fluide; 
            hf = 15 + 5 * v_fluide; 
            A = zeros(8,8); C = zeros(8,1);
            
            % Termes capacitifs (M*Cp / (Surf * dt))
            TR_v = (Mv*Cv)/(2*surf*deltat);
            TR_n = (Mn*Cn)/(surf*deltat);
            TR_f = (Mf*Cf)/(surf*deltat);
            TR_i = (Mi*Ci)/(2*surf*deltat);
            
            % --- CONSTRUCTION DE LA MATRICE (ÉQUILIBRE ÉNERGÉTIQUE) ---
            
            % Node 1: Vitre 1 Ext
            A(1,1) = TR_v + hv + hrc + hcv; A(1,2) = -hcv;
            C(1)   = TR_v*T_old(1) + (Pv1/(2*surf)) + hv*Tamb + hrc*Tvc;
            
            % Node 2: Vitre 1 Int
            A(2,1) = -hcv; A(2,2) = TR_v + hcv + hrvv; A(2,3) = -hrvv;
            C(2)   = TR_v*T_old(2) + (Pv1/(2*surf));
            
            % Node 3: Vitre 2 Ext
            A(3,2) = -hrvv; A(3,3) = TR_v + hrvv + hcv; A(3,4) = -hcv;
            C(3)   = TR_v*T_old(3) + (Pv2/(2*surf));
            
            % Node 4: Vitre 2 Int
            A(4,3) = -hcv; A(4,4) = TR_v + hcv + hrvn + hvvn; A(4,5) = -(hrvn + hvvn);
            C(4)   = TR_v*T_old(4) + (Pv2/(2*surf));
            
            % Node 5: Absorbeur (Cœur du système)
            A(5,4) = -(hrvn + hvvn); 
            A(5,5) = TR_n + (hrvn + hvvn) + hf; 
            A(5,6) = -hf;
            C(5)   = TR_n*T_old(5) + (Pn/surf);
            
            % Node 6: Fluide (Caloporteur)
            A(6,5) = -hf; 
            A(6,6) = TR_f + hf + hf + (Q*Cf/surf); 
            A(6,7) = -hf; 
            C(6)   = TR_f*T_old(6) + (Q*Cf*Tamb)/surf;
            
            % Node 7: Isolant Int (Face chaude)
            A(7,6) = -hf; A(7,7) = TR_i + hf + hci; A(7,8) = -hci;
            C(7)   = TR_i*T_old(7);
            
            % Node 8: Isolant Ext (Face froide)
            A(8,7) = -hci; A(8,8) = TR_i + hci + hv;
            C(8)   = TR_i*T_old(8) + hv*Tamb;
            
            % Résolution et Clamping physique
            T_node = A \ C;
            T_node = max(T_node, Tvc); 
            
            err = max(abs(T_node - T_old));
            iter = iter + 1;
        end
        
        T_results(t_idx, :) = T_node';
        
        % Rendement Instantané
        U_eff = 1 / (1/(hv+hrc) + 1/hrvv + 1/hrvn);
        [rendement_vec(t_idx), sensibilite_vec(t_idx)] = Rendement(T_node(6), Tamb, U_eff, P_total);
    end
end

%% 5. Affichage des Résultats
axe_temps = 7:16;
T_deg = T_results - 273.15; % Conversion globale en Celsius

% --- FIGURE 1: Évolution des Températures de tous les Noeuds ---
figure('Name', 'Profils de Température', 'Color', 'w', 'Position', [100, 100, 900, 600]);
plot(axe_temps, T_deg(:,1), '--', 'DisplayName', 'Vitre 1 Ext'); hold on;
plot(axe_temps, T_deg(:,2), ':',  'DisplayName', 'Vitre 1 Int');
plot(axe_temps, T_deg(:,3), '--', 'DisplayName', 'Vitre 2 Ext');
plot(axe_temps, T_deg(:,4), ':',  'DisplayName', 'Vitre 2 Int');
plot(axe_temps, T_deg(:,5), 'r-s', 'LineWidth', 2, 'DisplayName', 'Absorbeur (Plate)');
plot(axe_temps, T_deg(:,6), 'b-o', 'LineWidth', 2, 'DisplayName', 'Fluide (Air)');
plot(axe_temps, T_deg(:,7), '-.', 'DisplayName', 'Isolant Int');
plot(axe_temps, T_deg(:,8), 'k-',  'DisplayName', 'Isolant Ext');
plot(axe_temps, T_ambient - 273.15, 'k--', 'LineWidth', 1.5, 'DisplayName', 'Ambiante');

grid on;
title(['Variation des Températures (8 Noeuds) - ', date]);
xlabel('Temps (Heures du jour)');
ylabel('Température (°C)');
legend('Location', 'eastoutside');
set(gca, 'FontSize', 11, 'TickDir', 'out');



% --- FIGURE 2: Rendement et Sensibilité ---
figure('Name', 'Performance du Capteur', 'Color', 'w', 'Position', [150, 150, 800, 600]);

subplot(2,1,1);
plot(axe_temps, rendement_vec * 100, 'g-d', 'MarkerFaceColor', 'g', 'LineWidth', 1.5);
grid on;
title('Rendement Thermique Horaire (\eta)');
ylabel('Rendement (%)');
ylim([min(rendement_vec*100)-5 100]);

subplot(2,1,2);
plot(axe_temps, sensibilite_vec, 'm-x', 'LineWidth', 1.5);
grid on;
title('Sensibilité du Capteur (Facteur de Perte)');
ylabel('U_{eff} (W/m²K)');
xlabel('Temps (Heures)');



% --- FIGURE 3: Analyse de l'Échange Thermique (Espace de Transfert) ---
% --- FIGURE 3: Analyse de l'Échange Thermique (Espace de Transfert) ---
figure('Name', 'Analyse du Gradient Profond', 'Color', 'w', 'Position', [200, 200, 800, 500]);

% 1. Données
T_abs = T_deg(:,5);
T_flu = T_deg(:,6);

% 2. Zone de transfert : Teinte bleutée très propre
fill([axe_temps, fliplr(axe_temps)], [T_abs', fliplr(T_flu')], [0.0 0.7 1.0], ...
    'FaceAlpha', 0.15, 'EdgeColor', 'none', 'HandleVisibility', 'off'); 
hold on;

% 3. Lignes de Température (Plus épaisses pour le contraste)
p1 = plot(axe_temps, T_abs, 'Color', [0.8 0.0 0.0], 'LineWidth', 3, ...
    'Marker', 's', 'MarkerSize', 7, 'MarkerFaceColor', 'w', 'DisplayName', 'T_{abs} (Plaque)');
p2 = plot(axe_temps, T_flu, 'Color', [0.0 0.3 0.7], 'LineWidth', 3, ...
    'Marker', 'o', 'MarkerSize', 7, 'MarkerFaceColor', 'w', 'DisplayName', 'T_{flu} (Air)');

% 4. Flèches de Flux (Correction des têtes de flèches)
% On dessine les flèches de l'air vers la plaque pour montrer l'extraction de chaleur
for i = 1:length(axe_temps)
    % quiver(x, y, dx, dy, scale)
    q = quiver(axe_temps(i), T_flu(i), 0, T_abs(i)-T_flu(i), 0);
    q.Color = [0.2 0.2 0.2]; % Gris foncé net
    q.LineWidth = 1.0;
    q.MaxHeadSize = 0.08;   % <--- TÊTE RÉDUITE POUR PLUS D'ÉLÉGANCE
    q.HandleVisibility = 'off';
end

% 5. Esthétique des axes
grid on;
set(gca, 'GridLineStyle', ':', 'GridAlpha', 0.6, 'FontSize', 11, 'LineWidth', 1.2);
ax = gca;
ax.XAxis.Label.FontWeight = 'bold';
ax.YAxis.Label.FontWeight = 'bold';

% 6. Titre et Légende
title({'Analyse du Transfert d''Énergie', 'Écart Thermique entre l''Absorbeur et le Fluide'}, ...
    'FontSize', 13, 'FontWeight', 'bold');
xlabel('Heure de la journée [h]');
ylabel('Température [°C]');
legend('Location', 'northeast', 'EdgeColor', 'none', 'FontSize', 10);

% 7. Note Statistique (Moyenne)
moyenne_dt = mean(T_abs - T_flu);
text(axe_temps(1)+0.5, max(T_abs), sprintf('\\DeltaT_{moyen} = %.1f °C', moyenne_dt), ...
    'FontSize', 11, 'FontWeight', 'bold', 'Color', [0.3 0.3 0.3], ...
    'BackgroundColor', [1 1 1 0.7]);

ylim([min(T_flu)-10, max(T_abs)+15]);
hold off;
% --- TABLEAU RÉCAPITULATIF ---
Table_Final = table(axe_temps', T_deg(:,5), T_deg(:,6), rendement_vec', ...
    'VariableNames', {'Heure', 'T_Absorbeur_C', 'T_Fluide_C', 'Rendement'});
disp('--- Résumé de la Simulation ---');
disp(Table_Final);

%% 6. Journaux de Bord (Logs)
sep = repmat('=', 1, 80);
fprintf('\n%s\n', sep);
fprintf('LOGS DE SIMULATION : TEMPÉRATURES PAR NOEUD (°C)\n');
fprintf('%s\n', sep);

% Noms des colonnes
Noms_Noeuds = {'Heure', 'V1_Ext', 'V1_Int', 'V2_Ext', 'V2_Int', ...
               'Absorbeur', 'Fluide', 'Isol_Int', 'Isol_Ext'};

% Création de la table
Logs_Temperature = table(axe_temps', T_deg(:,1), T_deg(:,2), T_deg(:,3), ...
    T_deg(:,4), T_deg(:,5), T_deg(:,6), T_deg(:,7), T_deg(:,8), ...
    'VariableNames', Noms_Noeuds);

disp(Logs_Temperature);
fprintf('%s\n', sep);
exporter_logs('Simulation_Standard_J1.txt', axe_temps, T_deg, rendement_vec);