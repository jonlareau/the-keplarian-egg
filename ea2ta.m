function ta = ea2ta(e,ea)
% ea = eccentric anomaly
% e = eccentricity
%

% https://en.wikipedia.org/wiki/Eccentric_anomaly
%ta = atan(sqrt((1+e)./(1-e)).*tan(ea/2))*2;

% True anomaly nu (half-angle formula avoids quadrant ambiguity)
ta = 2.0 * atan2(sqrt(1.0 + e) * sin(ea / 2.0), ...
    sqrt(1.0 - e) * cos(ea / 2.0));