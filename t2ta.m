function [ta, ta_res, ri] = t2ta(e,M,t,sinm,cosm,a,b,c)
% Convert from line length along normalized mean anomaly vector to true
% anomaly angle

sqrt1me = sqrt(1-e.^2);

% Sin of the input mean anomaly
if nargin < 4 || isempty(sinm)
    sinm = sin(M);
end
% Cos of the input mean anomaly
if nargin < 5 || isempty(cosm)
    cosm = cos(M);
end
% Semi-major axis
if nargin < 6 || isempty(a)
    a = 1;
end
% Scaled semi-minor axis
if nargin < 7 || isempty(b)
    b = a.*sqrt1me;
end
% Scaled focus offset
if nargin < 8 || isempty(c)
    c = sqrt(a^2-b^2);
end

% %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Now to move from the line parameterization term t_res to the true anomaly
% we first compute the x y position of the orbiting body

% Parameterized solution for Px for each equation.
Px_res = t.*cosm; 
% Parameterized solution for Py for each equation.
Py_res = t.*sinm; 

% Use atan2 to find true anomaly, remember to subtract off
% the focus x value, as the true anomaly vector is
% measured at the focus and the mean anomaly vector is
% measured at the center.  The point P makes a triangle
% between the center and the focus.
ta_res = atan2(Py_res,Px_res-c); 

% Radius along true anomaly ray to point P
%r = a.*(1-e.^2)./(1+e.*cos(t));

% Now compute the the eccentric anomaly for the computed
% true anomaly
ea_res = atan2(sqrt1me.*sin(ta_res),e + cos(ta_res));

% and finally the computed mean anomaly from the eccentric
% anomaly
ma_res = ea_res - e.*sin(ea_res);

% And the computed area swept out by the computed mean anomaly
% area_computed = a * b / 2 * ma_res;

% Vs the actual area swept out based on the input mean anomaly
% area_ma = a * b / 2 * M;

% Among the four solutions, what is the solution with the
% closest area to the area for the input mean anomaly
dp = a.*b./2.*abs(M-ma_res);

% /return the solution that has the minimum error.
[~,ri] = min(dp);
ta = ta_res(sub2ind(size(ta_res),ri,1:size(ta_res,2)));
ta = mod(ta,2*pi);