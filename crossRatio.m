function cr = crossRatio(P,H,B1,B2)
%% crossRatio.m
% Computes the projective cross-ratio (P, H; B1, B2) for four collinear
% 2D points in perifocal (x, y) coordinates.
%
% Convention:
%   (P, H; B1, B2) = ((t_P - t_B1) * (t_H - t_B2)) / ((t_P - t_B2) * (t_H - t_B1))
%   Returns -1 when H is the harmonic conjugate of P with respect to B1, B2.
%   Note: (H, P; B1, B2) = 1 / (P, H; B1, B2), which is also -1 at harmonic division.

% --- Example input (e = 0.6, a = 1, M = -0.35 rad) ---
if nargin ==0
    P  = [ 0.051804, -0.237927, 1]';
    H  = [ 0.258099, -1.185406, 1]';
    B1 = [-0.156081,  0.716853, 1]';
    B2 = [ 0.120745, -0.554561, 1]';
end

% Unit direction vector along the secant B1 -> B2
d = B2 - B1;
len = sqrt(sum(d.^2));
u = d ./ len;

% Signed 1D coordinates along u (with t_B1 = 0, t_B2 = len)
t_B1 = zeros(1,numel(len));
t_P  = sum((P  - B1).*u);
t_H  = sum((H  - B1).*u);
t_B2 = len;

% We arrange the colinear points in order of increasing parameterization
% term
t = [t_B1; t_P; t_B2; t_H];
t = sort(t);

denom = (t(2,:) - t(3,:)) .* (t(4,:) - t(1,:));
cr = ((t(2,:) - t(1,:)) .* (t(4,:) - t(3,:))) ./ denom;
cr(denom==0) = Inf;