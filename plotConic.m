function x = plotConic(C,c,s,n)
%Visualize the Conic Section C via generation of a set of lines on a 2D
%plane and intersecting those lines with the Quadric defined by the
%plane and the conic.
%
% plotConic(...)
% x = plotConic(C)
% x = plotConic(C,c)
% x = plotConic(C,c,s)
%   C - [3 x 3] matrix representation of a Conic Section
%   c - color parameter (default 'm.')
%   s - scaling factor
%   n - # of samples per dim
%   x - returns the list of valid sample points (turns off plotting)
%


if nargin==0
    C = randomConic;
    %C = calibratingConic();
end
if nargin < 2
    c = 'm.';
end
if nargin < 3
    s = 1;
end
if nargin < 4
    n = [];
end

% A conic is just a 2D quadric
x = plotQuadric(C,s,c,n);

if nargout == 0
    [ax l1 l2] = getConicAxesDirection(C);
    ct = crossMatrix(l1,l2);
    ct = ct/ct(3);
    x1 = intersectConicAndLine(C,l1);
    x2 = intersectConicAndLine(C,l2);
    cl = [x1 x2];
    
    if ~isempty(x)
        plotPoints(x(:,1:2)',c);
        hs = ishold;
        if ~hs, hold on; end
        plotPoints(ct(1:2,:),'ws');
        plotPoints(cl(1:2,:),'gs');
        if ~hs, hold off; end
        view(0,90);
        grid on;
        grid minor;
        title('Visualization of Conic Section');
    end
end
