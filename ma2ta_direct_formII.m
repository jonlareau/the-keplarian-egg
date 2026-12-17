function [ta, ta_res, t, ri] = ...
    ma2ta_direct_formII(e,M,c04,c13,c03,c22,c12,c02,c31,c21,...
    c11,c01,c40,c30,c20,c10,c00)
% Perform a direct form calculation of the true anomaly given a mean
% anomaly and the quartic coefficients for a given eccentricity.

if nargin == 3
    obs = c04;

    c04 = obs(1);
    c13 = obs(2);
    c03 = obs(3);
    c22 = obs(4);
    c12 = obs(5);
    c02 = obs(6);
    c31 = obs(7);
    c21 = obs(8);
    c11 = obs(9);
    c01 = obs(10);
    c40 = obs(11);
    c30 = obs(12);
    c20 = obs(13);
    c10 = obs(14);
    c00 = obs(15);
end

% Compute the parameterization along the mean anomaly ray that intersects
% with the Keplerian egg quartic
t = ma2t_direct_formII(M,c04,c13,c03,c22,c12,c02,c31,...
    c21,c11,c01,c40,c30,c20,c10,c00);

% Convert a mean anomaly line parameterization for the intersections on the
% Keplerian egg quartic into a true anomaly
[ta, ta_res, ri] = t2ta(e,M,t);