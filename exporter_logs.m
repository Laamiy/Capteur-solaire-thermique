function exporter_logs(filename, axe_temps, T_deg, rendement_vec)
    % EXPORTER_LOGS Enregistre les résultats de simulation dans un fichier texte
    % Usage: exporter_logs('Resultats_Jour1.txt', axe_temps, T_deg, rendement_vec)

    moyenne_dt = mean(T_deg(:,5) - T_deg(:,6));
    fid = fopen(filename, 'w'); 

    if fid ~= -1
        fprintf(fid, '============================================================\n');
        fprintf(fid, 'RAPPORT DE SIMULATION : CAPTEUR SOLAIRE THERMIQUE\n');
        fprintf(fid, 'Date de génération : %s\n', datestr(now, 'dd-mmm-yyyy HH:MM:ss'));
        fprintf(fid, '============================================================\n\n');
        
        % Section 1: Résumé Performance
        fprintf(fid, '--- RÉSUMÉ DES PERFORMANCES ---\n');
        fprintf(fid, 'Gradient moyen (Absorbeur - Fluide) : %.2f °C\n', moyenne_dt);
        fprintf(fid, 'Rendement moyen journalier          : %.2f %%\n', mean(rendement_vec)*100);
        fprintf(fid, 'Température maximale Absorbeur      : %.2f °C\n\n', max(T_deg(:,5)));
        
        % Section 2: Table des températures
        fprintf(fid, '--- LOGS DÉTAILLÉS DES TEMPÉRATURES (°C) ---\n');
        fprintf(fid, '%-6s %-8s %-8s %-8s %-8s %-10s %-8s %-8s %-8s\n', ...
            'Heure', 'V1_Ext', 'V1_Int', 'V2_Ext', 'V2_Int', 'Absorbeur', 'Fluide', 'Isol_I', 'Isol_E');
        fprintf(fid, '--------------------------------------------------------------------------------\n');
        
        for i = 1:size(T_deg, 1)
            fprintf(fid, '%-6d %-8.2f %-8.2f %-8.2f %-8.2f %-10.2f %-8.2f %-8.2f %-8.2f\n', ...
                axe_temps(i), T_deg(i,1), T_deg(i,2), T_deg(i,3), T_deg(i,4), ...
                T_deg(i,5), T_deg(i,6), T_deg(i,7), T_deg(i,8));
        end
        
        fprintf(fid, '\n========================= FIN DU RAPPORT =========================');
        fclose(fid);
        fprintf('[LOG] Fichier généré avec succès : %s\n', filename);
    else
        warning('Impossible de créer le fichier %s. Vérifiez les permissions.', filename);
    end
end