function ea = ta2ea(e,ta)
% ta = true anomaly
% e = eccentricity

% https://en.wikipedia.org/wiki/Eccentric_anomaly
%ea = atan(sqrt((1-e)./(1+e)).*tan(ta/2))*2;
ea = atan2(sqrt(1-e.^2).*sin(ta),e + cos(ta));
