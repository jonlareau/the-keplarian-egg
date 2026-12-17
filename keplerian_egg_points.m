function [P, H, B1, B2, ell, E, nu] = keplerian_egg_points(e, M, a, origin, E)
% KEPLERIAN_EGG_POINTS Compute P, H, B1, B2, and polar line ell = Q*P from
% (e, M). This utilizes Newton-Raphson solver.
%
%   [P, H, B1, B2, ell] = KEPLERIAN_EGG_POINTS(e, M)
%   [P, H, B1, B2, ell] = KEPLERIAN_EGG_POINTS(e, M, a, origin, E)
%
%   Inputs:
%     e      - Orbital eccentricity (0 < e < 1)
%     M      - Mean anomaly in radians
%     a      - (Optional) Semi-major axis (default = 1.0)
%     origin - (Optional) 'center' (default, C=(0,0), F=(a*e,0)) or
%                         'focus'  (F=(0,0), C=(-a*e,0))
%
%   Outputs (1x2 row vectors [x, y] in perifocal coordinates):
%     P   - Keplerian egg point (intersection of C-ray and F-ray)
%     H   - Intersection of polar line ell = Q*P with the true-anomaly secant
%     B1  - Orbit intersection along +nu (physical spacecraft position)
%     B2  - Opposite orbit intersection along the true-anomaly secant
%     ell - Homogeneous polar line coefficients [A; B; C] such that A*x + B*y + C = 0
%     E   - The computed eccentric anomaly angle
%     nu  - That calculated true anomaly angle
%
%   Note: By projective polarity, (P, H; B1, B2) = -1 identically.

    if nargin < 3 || isempty(a)
        a = 1.0;
    end
    if nargin < 4 || isempty(origin)
        origin = 'center';
    end

    if numel(M) > 1
        P = zeros(3,numel(M));
        H = zeros(3,numel(M));
        B1 = zeros(3,numel(M));
        B2 = zeros(3,numel(M));
        ell = zeros(3,numel(M));
        E = zeros(1,numel(M));
        nu = zeros(1,numel(M));
        for i = 1:numel(M)
            [P(:,i), H(:,i), B1(:,i), B2(:,i), ell(:,i), E(i), nu(i)] = ...
                keplerian_egg_points(e, M(i), a, origin);
        end
        return
    end

    if ~(e > 0 && e < 1)
        error('Eccentricity e must satisfy 0 < e < 1 for an elliptical orbit.');
    end

    if nargin < 5 || iselpty(E)
        % 1. Solve Kepler's equation E - e*sin(E) = M via Newton-Raphson
        M_wrap = mod(M, 2*pi);
        if e < 0.8
            E = M_wrap;
        else
            E = pi;
        end
        for iter = 1:50
            f  = E - e .* sin(E) - M_wrap;
            fp = 1.0 - e .* cos(E);
            dE = -f ./ fp;
            E  = E + dE;
            if all(abs(dE) < 1e-14)
                break;
            end
        end
    end

    % 2. True anomaly nu (half-angle formula avoids quadrant ambiguity)
    nu = 2.0 * atan2(sqrt(1.0 + e) .* sin(E ./ 2.0), ...
                     sqrt(1.0 - e) .* cos(E ./ 2.0));
    
    % 3. Egg point P in normalized center-referenced frame (a = 1, C = [0,0], F = [e,0])
    %    Using sin(nu - M) instead of tan(nu) - tan(M) avoids 90-deg singularities.
    denom = sin(nu - M_wrap);
    if abs(denom) < 1e-12
        % Analytical L'Hopital limit at periapsis (M = 0) and apoapsis (M = pi)
        nu_dot = sqrt(1.0 - e^2) / (1.0 - e * cos(E))^2;
        xP_norm = e * nu_dot / (nu_dot - 1.0);
        yP_norm = 0.0;
    else
        s = e * sin(nu) / denom;
        xP_norm = s * cos(M_wrap);
        yP_norm = s * sin(M_wrap);
    end

    % 4. Conic matrix Q in normalized center-referenced P^2: x^2 + y^2/(1-e^2) - 1 = 0
    Q = diag([1.0, 1.0 / (1.0 - e^2), -1.0]);
    P_hom = [xP_norm; yP_norm; 1.0];
    ell_norm = Q * P_hom;

    % 5. Intersect true-anomaly secant F + lambda * d_nu with conic Q
    F_hom = [e; 0.0; 1.0];
    d_hom = [cos(nu); sin(nu); 0.0];

    c2 = d_hom.' * Q * d_hom;
    c1 = 2.0 * (F_hom.' * Q * d_hom);
    c0 = F_hom.' * Q * F_hom;
    disc = sqrt(max(0.0, c1^2 - 4.0 * c2 * c0));

    lam1 = (-c1 + disc) / (2.0 * c2);  % > 0: physical position B1
    lam2 = (-c1 - disc) / (2.0 * c2);  % < 0: opposite intersection B2

    B1_norm = [e, 0.0] + lam1 * d_hom(1:2).';
    B2_norm = [e, 0.0] + lam2 * d_hom(1:2).';

    % 6. Intersect polar line ell = Q*P with the true-anomaly secant
    lamH = -(ell_norm.' * F_hom) / (ell_norm.' * d_hom);
    H_norm = [e, 0.0] + lamH * d_hom(1:2).';

    % 7. Scale by semi-major axis a and shift if focus-referenced origin requested
    P  = a * [xP_norm, yP_norm];
    H  = a * H_norm;
    B1 = a * B1_norm;
    B2 = a * B2_norm;

    if strcmpi(origin, 'focus')
        shift = [a * e, 0.0];
        P  = P  - shift;
        H  = H  - shift;
        B1 = B1 - shift;
        B2 = B2 - shift;
        % Transform line ell: [A; B; C_focus] where C_focus = C_center + A*(a*e)
        ell = [ell_norm(1); ell_norm(2); a * (ell_norm(3) + ell_norm(1) * e)];
    elseif strcmpi(origin, 'center')
        ell = [ell_norm(1); ell_norm(2); a * ell_norm(3)];
    else
        error('Unknown origin "%s". Use ''center'' or ''focus''.', origin);
    end

    P(3)  = 1;
    H(3)  = 1;
    B1(3)  = 1;
    B2(3)  = 1;
end
