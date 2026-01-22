function [P, ainc, Pdir1, Pdiftot] = irradiation(L, jo, xmois, xjour, orient, ic, Tsv)
    % Constantes
    Eo = 1353;
    orient = orient * pi/180;
    ic = ic * pi/180;
    
    % Déclinaison et correction de distance terre-soleil
    Es = Eo * (1 + 0.033 * cos(2 * pi * jo / 365));
    delta = asin(0.3978 * sin(pi * (0.985 * jo - 80) / 180));
    
    % Angle horaire
    w = (15 * (Tsv - 12)) * pi / 180;
    
    % Hauteur du soleil (h)
    h = asin(sin(L) * sin(delta) + cos(L) * cos(delta) * cos(w));
    
    if h <= 0
        P = 0; ainc = pi/2; Pdir1 = 0; Pdiftot = 0;
        return;
    end
    
    % Azimut du soleil (a) - Correction atan2 pour les quadrants
    a = atan2(cos(delta) * sin(w), (cos(L) * sin(delta) - sin(L) * cos(delta) * cos(w)));
    
    % Angle d'incidence sur le capteur incliné
    inc = cos(h) * sin(ic) * cos(a - orient) + sin(h) * cos(ic);
    inc = max(0, min(1, inc)); % On ne peut pas avoir une incidence négative
    ainc = acos(inc);
    
    % Modèle de Hottel pour atmosphère claire
    C = 1 + 0.034 * cos(((30 * xmois - 1) + xjour) * pi / 180);
    % Correction pour éviter division par zéro si h est très petit
    Pdir = Eo * C * 0.88 * exp(-0.26 / max(sin(h), 0.01));
    Pdir1 = Pdir * inc;
    
    % Rayonnement diffus
    Pdif = Eo * C * sin(h) * (0.271 - 0.2639 * 0.88 * exp(-0.26 / max(sin(h), 0.01)));
    Pdvc = Pdif * (1 + cos(ic)) / 2;
    Pds  = 0.2 * ((1 - cos(ic)) / 2) * (Pdir * sin(h) + Pdif);
    
    Pdiftot = Pdvc + Pds;
    P = Pdir1 + Pdiftot;
end