function plot_fig3_v8_4_corrected(e,M,fig)
% Generates the corrected Figure 3 for keplerian_egg v8.4 in focus-referenced
% perifocal (x, y) coordinates (F = [0, 0], C = [-a*e, 0], a = 1, e = 0.6).
%
% Demonstrates that the polar line ell = Q * P:
%   1. Intersects the true-anomaly secant at H, the harmonic conjugate of P
%      with (P, H; B1, B2) = -1 (whereas (F, H; B1, B2) = -0.4287 != -1).
%   2. Runs parallel to the conjugate diameter of the mean-anomaly ray through C.
%
% Self-contained: no external toolboxes required.

%% 1. Orbital parameters
%e = 0.6;
a = 1.0;
b = a * sqrt(1.0 - e^2);
%M = -0.35;  % Mean anomaly (rad)

%% 2. Solve Kepler's equation E - e*sin(E) = M via Newton-Raphson
E = M;
for iter = 1:50
    f  = E - e * sin(E) - M;
    fp = 1.0 - e * cos(E);
    dE = -f / fp;
    E  = E + dE;
    if abs(dE) < 1e-14
        break;
    end
end

% True anomaly nu
nu = 2.0 * atan2(sqrt(1.0 + e) * sin(E / 2.0), ...
                 sqrt(1.0 - e) * cos(E / 2.0));

%% 3. Focus-referenced perifocal coordinates: F = (0,0), C = (-a*e, 0)
F = [0.0, 0.0];
C = [-a * e, 0.0];

% Intersection P of C-ray (slope tan(M)) and F-ray (slope tan(nu))
denom = sin(nu - M);
if abs(denom) < 1e-12
    nu_dot = sqrt(1.0 - e^2) / (1.0 - e * cos(E))^2;
    xP = a * e * (1.0 / (nu_dot - 1.0));
    yP = 0.0;
else
    % Ray from C: C + s_C * [cos(M), sin(M)] = s_F * [cos(nu), sin(nu)]
    s_C = a * e * sin(nu) / denom;
    P = C + s_C * [cos(M), sin(M)];
    xP = P(1);
    yP = P(2);
end
P = [xP, yP];

%% 4. Projective conic matrix Q in focus-referenced P^2:
%     ((x + a*e)/a)^2 + (y/b)^2 - 1 = 0
Q = [1.0 / a^2,  0.0,       e / a;
     0.0,        1.0 / b^2, 0.0;
     e / a,      0.0,       e^2 - 1.0];

P_hom = [xP; yP; 1.0];
ell   = Q * P_hom;  % ell(1)*x + ell(2)*y + ell(3) = 0

%% 5. Intersections B1, B2, and H along the true-anomaly secant F + lam * d_nu
d_nu = [cos(nu), sin(nu)];
F_hom = [F(1); F(2); 1.0];
d_hom = [d_nu(1); d_nu(2); 0.0];

c2 = d_hom.' * Q * d_hom;
c1 = 2.0 * (F_hom.' * Q * d_hom);
c0 = F_hom.' * Q * F_hom;
disc = sqrt(max(0.0, c1^2 - 4.0 * c2 * c0));

lam_B1 = (-c1 + disc) / (2.0 * c2);  % > 0: physical spacecraft position
lam_B2 = (-c1 - disc) / (2.0 * c2);  % < 0: opposite conic intersection
lam_H  = -(ell.' * F_hom) / (ell.' * d_hom);

B1 = F + lam_B1 * d_nu;
B2 = F + lam_B2 * d_nu;
H  = F + lam_H  * d_nu;

%% 6. Cross-ratio and conjugate-diameter slope verification
t_P  = dot(P  - F, d_nu);
t_H  = dot(H  - F, d_nu);
t_B1 = lam_B1;
t_B2 = lam_B2;

CR_P = ((t_P - t_B1) * (t_H - t_B2)) / ((t_P - t_B2) * (t_H - t_B1));
CR_F = ((0.0 - t_B1) * (t_H - t_B2)) / ((0.0 - t_B2) * (t_H - t_B1));

slope_ell  = -ell(1) / ell(2);
slope_conj = -(1.0 - e^2) / tan(M);

fprintf('P  = (%.6f, %.6f)\n', P(1),  P(2));
fprintf('H  = (%.6f, %.6f)\n', H(1),  H(2));
fprintf('B1 = (%.6f, %.6f)\n', B1(1), B1(2));
fprintf('B2 = (%.6f, %.6f)\n', B2(1), B2(2));
fprintf('(P, H; B1, B2) = %.12f\n', CR_P);
fprintf('(F, H; B1, B2) = %.12f\n', CR_F);
fprintf('slope(ell) = %.10f, slope(conj) = %.10f\n', slope_ell, slope_conj);

%% 7. Build figure matching corrected Figure 3 layout
col_blue   = [0.000, 0.447, 0.698];  % Okabe-Ito blue
col_amber  = [0.902, 0.624, 0.000];  % Okabe-Ito orange/amber
col_teal   = [0.000, 0.620, 0.451];  % Okabe-Ito bluish green
col_verm   = [0.835, 0.369, 0.000];  % Okabe-Ito vermillion
col_sky    = [0.337, 0.706, 0.914];  % Okabe-Ito sky blue
col_gray   = [0.550, 0.550, 0.550];
col_ink    = [0.133, 0.133, 0.133];

set(fig,'WindowStyle','Docked');
ax = axes('Parent', fig);
hold(ax, 'on');

% Orbital ellipse and auxiliary circle
th = linspace(0, 2*pi, 600);
h_ellip = plot(ax, C(1) + a*cos(th), C(2) + b*sin(th), '-', ...
               'Color', col_blue, 'LineWidth', 2.2, ...
               'DisplayName', sprintf('Orbital ellipse (e = %.1f)', e));
h_circ  = plot(ax, C(1) + a*cos(th), C(2) + a*sin(th), '--', ...
               'Color', col_gray, 'LineWidth', 1.2, ...
               'DisplayName', sprintf('Auxiliary circle (a = %.0f)', a));

% Conjugate diameter through C (parallel to ell)
x_conj = [-1.6, 0.4];
y_conj = C(2) + slope_conj * (x_conj - C(1));
h_conj = plot(ax, x_conj, y_conj, ':', ...
              'Color', col_amber, 'LineWidth', 2.0, ...
              'DisplayName', 'Conjugate diameter (parallel to l)');

% Mean-anomaly ray from C through P
s_ray = [-0.4, 1.15];
h_mray = plot(ax, C(1) + s_ray*cos(M), C(2) + s_ray*sin(M), '-', ...
              'Color', col_ink, 'LineWidth', 1.5, ...
              'DisplayName', 'Mean-anomaly ray (from C)');

% True-anomaly secant (B1 - F - P - B2) and extension (B2 - H)
h_sec = plot(ax, [B1(1), B2(1)], [B1(2), B2(2)], '-', ...
             'Color', col_verm, 'LineWidth', 2.2, ...
             'DisplayName', 'True-anomaly secant (B1-F-P-B2)');
plot(ax, [B2(1), H(1)], [B2(2), H(2)], ':', ...
     'Color', col_sky, 'LineWidth', 1.8, 'HandleVisibility', 'off');

% Polar line ell = Q * P
x_pol = [-0.2, 1.45];
y_pol = -(ell(1) * x_pol + ell(3)) / ell(2);
h_pol = plot(ax, x_pol, y_pol, '--', ...
             'Color', col_verm, 'LineWidth', 2.2, ...
             'DisplayName', 'Polar line l = Q P');

% Key points
h_F  = plot(ax, F(1), F(2), 'p', 'MarkerSize', 14, ...
            'MarkerFaceColor', col_verm, 'MarkerEdgeColor', col_verm, ...
            'DisplayName', 'Focus F (origin)');
h_C  = plot(ax, C(1), C(2), 'o', 'MarkerSize', 8, ...
            'MarkerFaceColor', col_ink, 'MarkerEdgeColor', col_ink, ...
            'DisplayName', sprintf('Center C (%.1f, %.0f)', C(1), C(2)));
h_P  = plot(ax, P(1), P(2), 'o', 'MarkerSize', 9, ...
            'MarkerFaceColor', col_teal, 'MarkerEdgeColor', col_teal, ...
            'DisplayName', 'Egg point P');
plot(ax, [B1(1), B2(1)], [B1(2), B2(2)], 'o', 'MarkerSize', 7, ...
     'MarkerFaceColor', col_blue, 'MarkerEdgeColor', col_blue, ...
     'HandleVisibility', 'off');
h_H  = plot(ax, H(1), H(2), 's', 'MarkerSize', 9, ...
            'MarkerFaceColor', col_sky, 'MarkerEdgeColor', col_sky, ...
            'DisplayName', 'Harmonic conjugate of P (H)');

% Point annotations
text(ax, C(1) - 0.08, C(2) - 0.11, 'C', 'FontWeight', 'bold', 'FontSize', 11, 'Color', col_ink);
text(ax, F(1) - 0.11, F(2) - 0.09, 'F', 'FontWeight', 'bold', 'FontSize', 11, 'Color', col_verm);
text(ax, P(1) + 0.06, P(2) + 0.04, 'P', 'FontWeight', 'bold', 'FontSize', 11, 'Color', col_teal);
text(ax, B1(1) - 0.15, B1(2) + 0.05, 'B1', 'FontWeight', 'bold', 'FontSize', 11, 'Color', col_blue);
text(ax, B2(1) - 0.15, B2(2) - 0.05, 'B2', 'FontWeight', 'bold', 'FontSize', 11, 'Color', col_blue);
text(ax, H(1) + 0.06, H(2) - 0.04, 'H (harm. conj. of P)', ...
     'FontWeight', 'bold', 'FontSize', 10.5, 'Color', col_blue);

%{
% Verification summary box
info_str = sprintf(['(P, H; B1, B2) = %.6f\n', ...
                    'slope(l) = slope(conj.) = %.4f'], ...
                   CR_P, CR_F, slope_ell);
text(ax, -2.08, -1.40, info_str, 'FontSize', 9.5, 'VerticalAlignment', 'bottom', ...
     'BackgroundColor', [0.97, 0.97, 0.97], 'EdgeColor', [0.75, 0.75, 0.75], ...
     'Margin', 5);
%}

% Axes formatting & titles
axis(ax, 'equal');
xlim(ax, [-2.2, 1.5]);
ylim(ax, [-1.5, 1.5]);
grid(ax, 'on');
ax.GridColor = [0.88, 0.88, 0.88];
ax.Box = 'off';
ax.FontSize = 10.5;
xlabel(ax, 'Perifocal x (focus at origin, a = 1)', 'FontSize', 11.5);
ylabel(ax, 'Perifocal y (a = 1)', 'FontSize', 11.5);

title(ax, {'Polar Line l = Q P Divides the Secant Harmonically at P', ...
           sprintf('(e = %.1f, a = %.0f) with (P, H; B1, B2) = -1', e, a)}, ...
      'FontSize', 12, 'FontWeight', 'bold');

% Two-column legend below plot
leg = legend(ax, [h_ellip, h_circ, h_conj, h_mray, h_sec, h_pol, h_F, h_C, h_P, h_H], ...
             'NumColumns', 2, 'Location', 'southoutside', 'Box', 'off', 'FontSize', 9.5);

% Export high-resolution PNG (use saveas on MATLAB releases prior to R2020a)
exportgraphics(fig, 'fig3_v8_4_polar_ell_qp_corrected.png', 'Resolution', 200);
fprintf('Saved fig3_v8_4_polar_ell_qp_corrected.png\n');
