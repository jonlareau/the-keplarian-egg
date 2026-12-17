function ma = ea2ma(e,ea)
% e - eccentricity
% ea = eccentric anomaly
% ma = mean anomaly

% see: https://en.wikipedia.org/wiki/Kepler%27s_equation
ma = ea - e.*sin(ea); %"Keplers equation"