function X = plotQuadric(Q,s,c,n)
%Visualize the Quadric Surface Q via finding intersections of lines
%perpendicular to the X Y and Z planes and Q;
%
%plotQuadric(Q)
%X = plotQuadric(Q)
%X = plotQuadric(Q,s)
%X = plotQuadric(Q,s,c)
%X = plotQuadric(Q,s,c,n)
%   Q - [4 x 4] matrix representation of a Quadric Surface
%   s - scale parameter (default := max(sqrt(1./abs(diag(Q))))*1.3 )
%   c - color parameter (default 'b.')
%   n - resolution of each axis interpolation grid (default 100)
%
%   X - returns the list of valid sample points (turns off plotting)
%

if nargin==0
    Q = randomQuadric;
end

Q0 = Q;

%Normalize quadric for best numerical accuracy...
Q = Q/norm(Q);

if nargin < 2 || isempty(s)
    s = 1.3;
end

Qd = diag(Q(:,:,1));
Qd(Qd==0) = [];
if isscalar(s)
    s = max(sqrt(1./abs(Qd(1:end-1))))*s;
end

if nargin < 3 || isempty(c);
    c = 'b.';
end

if nargin < 4 || isempty(n)
    n = 1000;
end
    
ct = getQuadricCenter(Q);
d = randn(size(Q,1)-1,n);
d(size(Q,1),:)=0;

X = intersectQuadricAndLine(Q,ct*ones(1,size(d,2)),d,'real','all');
if size(X,1) ~= size(Q0,1)
    X1 = zeros(size(Q0,1),size(X,2));
    X1(1:size(X,1),:) = X;
    X = X1;
end
X = X';

if nargout == 0    
    hs = ishold;
    plot3(X(:,1),X(:,2),X(:,3),c);
    if ~hs, hold on; end
    plot3(ct(1,:),ct(2,:),ct(3,:),'w^');
    if ~hs, hold off; end
    set(gca, 'Color', 'k');
    grid on;
    grid minor;
    title('Visualizing Quadric Surfaces');
end