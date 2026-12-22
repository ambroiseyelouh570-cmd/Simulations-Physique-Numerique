%% ============================================================
%  PROJET 1 : Résolution spectrale d'un puits de potentiel infini
%  -----------------------------------------------------------
%  Auteur : Fafadji Ambroise YELOUH  |  Septembre – décembre 2025, revu décembre 2026
%  Outil  : MATLAB (compatible GNU Octave)
%  -----------------------------------------------------------
%  Équation de Schrödinger stationnaire, unités réduites (hbar = m = L = 1) :
%      -(1/2) psi''(x) + V(x) psi(x) = E psi(x),   psi(0) = psi(L) = 0
%  Solution exacte pour V = 0 : E_n = n^2 pi^2 / 2,  psi_n ~ sin(n pi x)
%
%  Méthode : différences finies centrées (ordre 2) sur N points
%  intérieurs -> problème aux valeurs propres H psi = E psi,
%  H tridiagonale symétrique (stockée en matrice creuse).
%
%  Sorties :
%    1) tableau E_n numérique / exact pour N = 400
%    2) ordre de convergence mesuré sur E_1
%    3) figure : états propres + courbe de convergence
%  ============================================================
clear; close all; clc;

L = 1;                    % largeur du puits
V = @(x) 0*x;             % potentiel : nul dans le puits infini
                          % (essayer par exemple V = @(x) 50*(x-0.5).^2)
nb_etats = 5;             % nombre de niveaux étudiés

%% ---------- 1) Calcul pour N = 400 ----------
N = 400;
[E, psi, x] = resoudre_puits(N, L, V, nb_etats);
n = (1:nb_etats)';
E_exact = n.^2 * pi^2 / (2*L^2);
err = abs(E - E_exact) ./ E_exact;

fprintf('Puits infini, N = %d points intérieurs\n', N);
fprintf('  n    E exacte    E numérique   erreur relative\n');
for k = 1:nb_etats
    fprintf('  %d   %9.4f    %9.4f     %.1e\n', k, E_exact(k), E(k), err(k));
end
fprintf('Loi théorique de l''erreur : (n pi h)^2/12 = %.1e pour n = 1\n', ...
        (pi*L/(N+1))^2/12);

%% ---------- 2) Ordre de convergence sur E_1 ----------
Ns = [25 50 100 200 400 800 1600];
h  = L ./ (Ns + 1);
err1 = zeros(size(Ns));
for k = 1:numel(Ns)
    E1 = resoudre_puits(Ns(k), L, V, 1);
    err1(k) = abs(E1 - pi^2/2) / (pi^2/2);
end
p = polyfit(log(h), log(err1), 1);
fprintf('\nOrdre de convergence mesuré : %.2f (théorie : 2)\n', p(1));

%% ---------- 3) Figures ----------
figure('Position', [100 100 1000 420]);
subplot(1, 2, 1); hold on;
for k = 1:4
    dens = psi(:, k).^2;
    dens = dens / max(dens) * 0.6 * E_exact(1) * 2;   % mise à l'échelle pour l'affichage
    plot(x, E(k) + dens, 'LineWidth', 1.4);
    plot([0 L], [E(k) E(k)], 'k:');
end
xlabel('Position x / L'); ylabel('Énergie (unités réduites)  &  |\psi|^2');
title('Quatre premiers états propres (N = 400)'); box on;

subplot(1, 2, 2);
loglog(h, err1, 'o-', 'LineWidth', 1.4); hold on;
loglog(h, err1(end) * (h / h(end)).^2, 'k--');
xlabel('Pas d''espace h'); ylabel('|E_1 num - E_1 exact| / E_1');
legend('Erreur relative sur E_1', 'Pente théorique 2', 'Location', 'northwest');
title(sprintf('Pente mesurée = %.2f', p(1))); grid on;

if ~exist('figures', 'dir'), mkdir('figures'); end
print('-dpng', '-r150', fullfile('figures', 'projet1_puits_quantique.png'));

%% ---------- Fonction de résolution ----------
function [E, psi, x] = resoudre_puits(N, L, V, nb)
    % Grille : N points intérieurs, bords exclus (psi = 0 aux parois)
    h = L / (N + 1);
    x = (1:N)' * h;
    % H = -(1/2) d2/dx2 + V : diagonale 1/h^2 + V, sous/sur-diagonales -1/(2h^2)
    e = ones(N, 1);
    H = spdiags([-e/(2*h^2), e/h^2 + V(x), -e/(2*h^2)], -1:1, N, N);
    [vecs, vals] = eig(full(H));          % matrice symétrique : valeurs propres réelles
    [E, idx] = sort(diag(vals));
    E   = E(1:nb);
    psi = vecs(:, idx(1:nb)) / sqrt(h);   % normalisation : somme |psi|^2 h = 1
end
