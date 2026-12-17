function [E, n] = ma2ea(e,M,method)
% [E, n] = ma2ea(e,M)
% [E, n] = ma2ea(e,M,'iterative') (default)
% [E, n] = ma2ea(e,M,'taylor')
%
% Compute the Eccentric anomaly from the mean anomaly. 
% 
% e = eccentricity
% M = mean anomaly
% E = Eccentric anomaly 
% n = number of iterations
% method = 'iterative' or 'taylor'
%
% see https://www.csun.edu/~hcmth017/master/node16.html
% see https://en.wikipedia.org/wiki/Mean_anomaly

if nargin < 3
    method = 'iterative';
end

if strcmpi(method,'taylor')
    % see https://en.wikipedia.org/wiki/Mean_anomaly
    [ta, n] = ma2ta(e,M,'taylor');
    E  = ta2ea(e,ta);
else
    % Solve Kepler's equation E - e*sin(E) = M via Newton-Raphson
    M_wrap = mod(M, 2*pi);
    if e < 0.8
        E = M_wrap;
    else
        E = pi;
    end
    n = 1;
    while n < 50 
        f  = E - e .* sin(E) - M_wrap;
        fp = 1.0 - e .* cos(E);
        dE = -f ./ fp;
        E  = E + dE;
        n = n+1;
        if abs(dE) < 1e-14
            break;
        end
    end
    E = mod(E,2*pi);
end