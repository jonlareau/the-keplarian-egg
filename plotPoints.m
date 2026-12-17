function plotPoints(X,c)
%Plot the points in matrix X with
%
%plotPoints(X)
%plotPoints(X,c)
%   c is a standard MATLAB plot formatting string
%

if nargin < 2
    c = 'w.';
end
if size(X,1)==2
    plot(X(1,:),X(2,:),c);
elseif size(X,1) > 2
    plot3(X(1,:),X(2,:),X(3,:),c);
end
