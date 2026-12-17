%% verify_keplerian_egg_cross_ratio.m
% Vectorized MATLAB driver script that sweeps mean anomaly M in [0, 2*pi]
% across multiple eccentricities e in (0, 1) to verify:
%   1. Exact harmonic cross-ratio (P, H; B1, B2) = -1 along the true-anomaly secant
%   2. Exact parallelism between polar line ell = Q*P and the conjugate diameter
%   3. Contrast with (F, H; B1, B2), which is NOT -1 in general
%
% Self-contained: includes vectorized local helpers for (P, H, B1, B2) and CR.

clear; clc;

e_list = [0.05, 0.20, 0.40, 0.60, 0.80, 0.90, 0.95];
N_M    = 720;
M_grid = linspace(0, 2*pi, N_M + 1);
M_grid = M_grid(1:end-1);  % exclude duplicate 2*pi endpoint

fprintf('=== Vectorized Keplerian Egg Cross-Ratio Sweep (N_M = %d) ===\n', N_M);
fprintf('%-6s | %-14s | %-14s | %-24s\n', ...
        'e', 'max |CR_P + 1|', 'max |dSlope|', 'range of (F, H; B1, B2)');
fprintf('%s\n', repmat('-', 1, 68));

for k = 1:numel(e_list)
    e = e_list(k);
    [P, H, B1, B2, ell] = keplerian_egg_points_vec(e, M_grid);

    cr_P = cross_ratio_2d_vec(H, P, B1, B2);
    F_pts = repmat([e, 0.0], N_M, 1);
    cr_F = cross_ratio_2d_vec(H, F_pts, B1, B2);

    % Conjugate-diameter slope check (skip M = 0, pi where slope -> Inf)
    valid = abs(sin(M_grid)) > 1e-10;
    slope_ell  = -ell(valid, 1) ./ ell(valid, 2);
    slope_conj = -(1.0 - e^2) ./ tan(M_grid(valid)).';
    max_dslope = max(abs(slope_ell - slope_conj));

    fprintf('%-6.2f | %-14.3e | %-14.3e | [%.6f, %.6f]\n', ...
            e, max(abs(cr_P + 1.0)), max_dslope, min(cr_F), max(cr_F));
end

%% Diagnostic plot for e = 0.60
e_plot = 0.60;
[P_p, H_p, B1_p, B2_p, ~] = keplerian_egg_points_vec(e_plot, M_grid);
cr_P_p = cross_ratio_2d_vec(H_p, P_p, B1_p, B2_p);
cr_F_p = cross_ratio_2d_vec(H_p, repmat([e_plot, 0.0], N_M, 1), B1_p, B2_p);

figure('Color', 'w', 'Position', [100, 100, 1000, 420]);

subplot(1, 2, 1);
semilogy(M_grid, max(abs(cr_P_p + 1.0), 1e-16), 'b-', 'LineWidth', 1.5);
grid on;
xlim([0, 2*pi]);
xlabel('Mean Anomaly M (rad)');
ylabel('| (P, H; B_1, B_2) + 1 |');
title(sprintf('Exact Harmonic Conjugation at P (e = %.2f)', e_plot));

subplot(1, 2, 2);
plot(M_grid, cr_F_p, 'r-', 'LineWidth', 1.8); hold on;
yline(-1.0, 'k--', 'LineWidth', 1.2);
grid on;
xlim([0, 2*pi]);
xlabel('Mean Anomaly M (rad)');
ylabel('(F, H; B_1, B_2)');
title(sprintf('Cross-Ratio Using Focus F vs. -1 (e = %.2f)', e_plot));
legend('(F, H; B_1, B_2)', 'Harmonic value (-1)', 'Location', 'south');

%% ========================================================================
%  Vectorized Local Functions
%  ========================================================================

function [P, H, B1, B2, ell] = keplerian_egg_points_vec(e, M)
%KEPLERIAN_EGG_POINTS_VEC Vectorized computation of P, H, B1, B2, ell from (e, M).
%   M may be a scalar or vector of length N. Returns N-by-2 arrays P, H, B1, B2
%   and N-by-3 array ell in normalized center-referenced perifocal coordinates (a=1).

    M = mod(M(:), 2*pi);
    N = numel(M);

    % 1. Vectorized Newton-Raphson for E - e*sin(E) = M
    if e < 0.8
        E = M;
    else
        E = pi * ones(N, 1);
    end
    for iter = 1:50
        f  = E - e * sin(E) - M;
        fp = 1.0 - e * cos(E);
        dE = -f ./ fp;
        E  = E + dE;
        if max(abs(dE)) < 1e-14
            break;
        end
    end

    % 2. True anomaly nu
    nu = 2.0 * atan2(sqrt(1.0 + e) * sin(E / 2.0), ...
                     sqrt(1.0 - e) * cos(E / 2.0));

    % 3. Egg point P via singularity-free sin(nu - M) formula + apsidal limit
    denom = sin(nu - M);
    apsidal = abs(denom) < 1e-12;

    xP = zeros(N, 1);
    yP = zeros(N, 1);

    idx = ~apsidal;
    s = e * sin(nu(idx)) ./ denom(idx);
    xP(idx) = s .* cos(M(idx));
    yP(idx) = s .* sin(M(idx));

    if any(apsidal)
        nu_dot = sqrt(1.0 - e^2) ./ (1.0 - e * cos(E(apsidal))).^2;
        xP(apsidal) = e * nu_dot ./ (nu_dot - 1.0);
        yP(apsidal) = 0.0;
    end
    P = [xP, yP];

    % 4. Polar line ell = Q * P for Q = diag([1, 1/(1-e^2), -1])
    inv_b2 = 1.0 / (1.0 - e^2);
    ell = [xP, inv_b2 * yP, -ones(N, 1)];

    % 5. Intersect true-anomaly secant F + lam * d_nu with conic Q
    cn = cos(nu);
    sn = sin(nu);
    c2 = cn.^2 + inv_b2 * sn.^2;
    c1 = 2.0 * e * cn;
    c0 = e^2 - 1.0;
    disc = sqrt(max(0.0, c1.^2 - 4.0 * c2 * c0));

    lam1 = (-c1 + disc) ./ (2.0 * c2);  % > 0: physical position B1
    lam2 = (-c1 - disc) ./ (2.0 * c2);  % < 0: opposite intersection B2

    B1 = [e + lam1 .* cn, lam1 .* sn];
    B2 = [e + lam2 .* cn, lam2 .* sn];

    % 6. Intersect polar line ell = Q*P with true-anomaly secant
    ell_dot_F = ell(:, 1) * e + ell(:, 3);
    ell_dot_d = ell(:, 1) .* cn + ell(:, 2) .* sn;
    lamH = -ell_dot_F ./ ell_dot_d;
    H = [e + lamH .* cn, lamH .* sn];
end

function cr = cross_ratio_2d_vec(H, P, B1, B2)
%CROSS_RATIO_2D_VEC Vectorized cross-ratio (P, H; B1, B2) for N-by-2 arrays.
    d   = B2 - B1;
    len = vecnorm(d, 2, 2);
    u   = d ./ len;

    t_P  = sum((P  - B1) .* u, 2);
    t_H  = sum((H  - B1) .* u, 2);
    t_B2 = len;

    cr = (t_P .* (t_H - t_B2)) ./ ((t_P - t_B2) .* t_H);
end
