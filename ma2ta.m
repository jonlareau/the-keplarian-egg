function [ta, n] = ma2ta(e,Ma,method)
% [ta, n] = ma2ta(e,M,method)
%
% Compute the true anomaly from the mean anomaly. 
%
% e = eccentricity
% ta = true anomaly
% M = mean anomaly
% n = number of iterations
% method = 'iterative' or 'taylor'
%
% see https://www.csun.edu/~hcmth017/master/node16.html
% see https://en.wikipedia.org/wiki/Mean_anomaly

if nargin < 3 || isempty(method)
    method = 'iterative';
end

if strcmpi(method,'taylor')
    % https://en.wikipedia.org/wiki/Mean_anomaly#cite_note-7
    % Vallado, David A. (2001). Fundamentals of Astrodynamics and
    % Applications (2nd ed.). El Segundo, California: Microcosm Press. pp.
    % 53–54.
    ta = Ma+...
        (2.*e-1./4.*e.*e.*e).*sin(Ma) + ...
        5./4.*e.*e.*sin(2.*Ma)+...
        13./12.*e.*e.*e.*sin(3.*Ma);
    n = 4;
else 
    % https://www.csun.edu/~hcmth017/master/node16.html
    [E, n] = ma2ea(e,Ma,'iterative');
    ta = ea2ta(e,E);
    ta = mod(ta,2*pi);
end