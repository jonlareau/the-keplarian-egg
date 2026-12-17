function ma = ta2ma(e,ta)
% e - eccentricity
% v = true anomaly
% ma = mean anomaly

ma = ea2ma(e,ta2ea(e,ta));