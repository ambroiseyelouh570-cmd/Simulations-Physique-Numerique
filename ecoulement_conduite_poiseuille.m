%% ============================================================
%  PROJET 2 : Écoulements visqueux en conduite et pertes de charge
%  -----------------------------------------------------------
%  Auteur : Fafadji Ambroise YELOUH  |  Janvier – mars 2025, revu décembre 2026
%  Outil  : MATLAB (compatible GNU Octave)
%  -----------------------------------------------------------
%  Contenu :
%   1) Profil de Poiseuille par différences finies en coordonnées
%      cylindriques, comparé à la solution exacte
%   2) Débit (Hagen-Poiseuille) et nombre de Reynolds
%   3) Colebrook-White résolu par Newton-Raphson sur x = 1/sqrt(f)
%   4) Diagramme de Moody reconstruit par le calcul
%   5) Pertes de charge régulières et singulières (Darcy-Weisbach)
%  ============================================================
clear; close all; clc;

%% ------- Paramètres (eau à 20 °C dans une conduite) -------
R   = 0.05;      % rayon [m]
D   = 2*R;       % diamètre [m]
L   = 10.0;      % longueur [m]
mu  = 1.0e-3;    % viscosité dynamique [Pa.s]
rho = 1000;      % masse volumique [kg/m^3]
dP  = 0.05;      % pression motrice [Pa] (écoulement laminaire)
g   = 9.81;      % pesanteur [m/s^2]
G   = dP/L;      % gradient de pression [Pa/m]

%% ============================================================
%  1) PROFIL DE POISEUILLE PAR DIFFÉRENCES FINIES
%  (mu/r) d/dr( r dv/dr ) = -G,  dv/dr(0) = 0 (symétrie),  v(R) = 0
%  Solution exacte : v(r) = G/(4 mu) (R^2 - r^2)
%  ============================================================
N  = 11;                 % 12 nœuds : r_0 = 0 (axe) ... r_N = R (paroi)
h  = R/N;
r  = (0:N)'*h;
A  = zeros(N+1);
b  = -G/mu*ones(N+1, 1);
% Axe (r = 0) : par symétrie, (1/r)(r v')' -> 2 v''(0), d'où 4 (v_1 - v_0)/h^2
A(1,1) = -4/h^2;  A(1,2) = 4/h^2;
% Nœuds intérieurs : schéma conservatif avec r_{i+1/2} et r_{i-1/2}
for i = 2:N
    rp = r(i) + h/2;  rm = r(i) - h/2;
    A(i,i-1) = rm/(r(i)*h^2);
    A(i,i)   = -(rp + rm)/(r(i)*h^2);
    A(i,i+1) = rp/(r(i)*h^2);
end
% Paroi : adhérence v(R) = 0
A(N+1,:) = 0;  A(N+1,N+1) = 1;  b(N+1) = 0;
v_num   = A\b;
v_exact = G/(4*mu)*(R^2 - r.^2);
fprintf('--- Profil de Poiseuille (%d nœuds) ---\n', N+1);
fprintf('  écart max |v_num - v_exact| / v_max = %.1e\n', ...
        max(abs(v_num - v_exact))/max(v_exact));
fprintf('  (schéma d''ordre 2 exact pour une parabole : dérivée 4e nulle)\n');

%% ============================================================
%  2) DÉBIT ET NOMBRE DE REYNOLDS
%  Q = pi R^4 G /(8 mu)  ;  Q numérique = int_0^R 2 pi r v(r) dr
%  ============================================================
Q_th  = pi*R^4*G/(8*mu);
Q_num = trapz(r, 2*pi*r.*v_num);
V_moy = Q_th/(pi*R^2);
Re    = rho*V_moy*D/mu;
fprintf('\n  Q théorique = %.4e m^3/s | Q numérique = %.4e m^3/s\n', Q_th, Q_num);
fprintf('  (écart de %.1e dû à la méthode des trapèzes sur 12 points)\n', ...
        abs(Q_num - Q_th)/Q_th);
fprintf('  V_moyen = %.4f m/s = V_max/2 ; Re = %.0f', V_moy, Re);
if Re < 2300, fprintf(' -> régime laminaire, f = 64/Re = %.4f\n', 64/Re);
else, fprintf(' -> régime non laminaire\n'); end

%% ============================================================
%  3) COLEBROOK-WHITE PAR NEWTON-RAPHSON
%  1/sqrt(f) = -2 log10( epsD/3.7 + 2.51/(Re sqrt(f)) )
%  Avec x = 1/sqrt(f) : F(x) = x + 2 log10(epsD/3.7 + 2.51 x/Re) = 0
%  ============================================================
Re_t = 1e5;  epsD_t = 1e-4;
F  = @(x, Re, e) x + 2*log10(e/3.7 + 2.51*x/Re);
dF = @(x, Re, e) 1 + (2/log(10)) * (2.51/Re) ./ (e/3.7 + 2.51*x/Re);
x = 1/sqrt(0.02);                      % estimation initiale : f = 0,02
fprintf('\n--- Newton-Raphson, Re = %.0e, epsilon/D = %.0e ---\n', Re_t, epsD_t);
residus = max(abs(F(x, Re_t, epsD_t)), eps);   % résidu de l'estimation initiale
fprintf('  départ      : f = %.6f, résidu = %.1e\n', 1/x^2, residus(1));
for it = 1:20
    x = x - F(x, Re_t, epsD_t)/dF(x, Re_t, epsD_t);
    residus(end+1) = max(abs(F(x, Re_t, epsD_t)), eps);   % eps : précision machine
    fprintf('  itération %d : f = %.6f, résidu = %.1e\n', it, 1/x^2, residus(end));
    if residus(end) <= eps, break; end
end
fprintf('  -> précision machine atteinte après %d corrections de Newton\n', it);

% Fonction réutilisable (vectorisée) pour le diagramme de Moody
colebrook = @(Re, e) newton_colebrook(Re, e, F, dF);

%% ============================================================
%  4) DIAGRAMME DE MOODY
%  ============================================================
Re_lam = logspace(3, log10(2300), 50);
Re_tur = logspace(log10(4000), 8, 200);
epsD_list = [0 1e-5 1e-4 5e-4 1e-3 5e-3 1e-2];
figure('Position', [100 100 1000 420]);
subplot(1, 2, 1);
loglog(Re_lam, 64./Re_lam, 'k-', 'LineWidth', 2); hold on;
for e = epsD_list
    loglog(Re_tur, colebrook(Re_tur, e), 'LineWidth', 1.2);
end
xlabel('Nombre de Reynolds Re'); ylabel('Coefficient de frottement f');
title('Diagramme de Moody (calculé)'); grid on; xlim([1e3 1e8]);
subplot(1, 2, 2);
semilogy(0:numel(residus)-1, residus, 'o-', 'LineWidth', 1.4);
xlabel('Itération de Newton (0 = estimation initiale)'); ylabel('Résidu |F(x)|');
title('Convergence quadratique de Newton'); grid on;
if ~exist('figures', 'dir'), mkdir('figures'); end
print('-dpng', '-r150', fullfile('figures', 'projet2_moody_newton.png'));

%% ============================================================
%  5) PERTES DE CHARGE (exemple : 100 m de conduite, V = 1,5 m/s)
%  régulière : dh = f (L/D) V^2/(2g) ; singulière : dh = K V^2/(2g)
%  ============================================================
L_res = 100;  V = 1.5;  epsD = 1e-4;  K_total = 2.5;   % 2 coudes + 1 vanne (ordre de grandeur)
Re_res = rho*V*D/mu;
f_res  = colebrook(Re_res, epsD);
dh_reg = f_res*(L_res/D)*V^2/(2*g);
dh_sing = K_total*V^2/(2*g);
fprintf('\n--- Pertes de charge (L = %g m, V = %g m/s, Re = %.2e) ---\n', L_res, V, Re_res);
fprintf('  f = %.4f\n  perte régulière  = %.2f m de colonne d''eau\n', f_res, dh_reg);
fprintf('  perte singulière = %.2f m\n  total            = %.2f m\n', dh_sing, dh_reg + dh_sing);

%% ------- Fonction : Colebrook par Newton, pour un vecteur de Re -------
function f = newton_colebrook(Re, e, F, dF)
    f = zeros(size(Re));
    for k = 1:numel(Re)
        x = 1/sqrt(0.02);
        for it = 1:50
            dx = F(x, Re(k), e)/dF(x, Re(k), e);
            x  = x - dx;
            if abs(dx) < 1e-14*abs(x), break; end
        end
        f(k) = 1/x^2;
    end
end
