function [X X1 X2 mu1 mu2] = plueckerLineIntersection(L1,L2)
%Find the intersection point of two lines l1 and l2 in 3D space.
%
%   [X X1 X2 mu1 mu2] = plueckerLineIntersection(L1,L2)
%
%   If lines do not exactly intersect, find the midpoint along the shortest
%   line that joins l1 and l2.
%
%   If input lines are 2D (3 elements each) they will be converted to 3D
%   lines in the plane z = 1.  If lines are 2D it may be more advantageous
%   to simply perform a cross product to determine x, as x := L1 x L2 for
%   2D homogeneous lines (MVGCVv2 p27).  The conversion here to 3D lines is
%   purely for uniformity and consistency.
%
%   The method used here parameterizes each 3D line as L = p0+mu*d, for
%   point p0 and direction d, and algebraically solves for the mu values
%   that minimize the distance between each line.

if nargin ==0 
    p1 = [randn(3,1); 1]; 
    p2 = [randn(3,1); 1]; 
    p3 = [randn(3,1); 1];
    p4 = [randn(3,1); 1];
    
    L1 = p1*p2'-p2*p1'; 
    L2 = p3*p4'-p4*p3' ;
end

l1 = toPlueckerVector(L1);
l2 = toPlueckerVector(L2);

pts1 = paramPointsOnLine(l1,[0 1]);
pts2 = paramPointsOnLine(l2,[0 1]);
pts = [pts1 pts2];

d = @(d1,d2,d3,d4) (pts(1,d1)-pts(1,d2))*(pts(1,d3)-pts(1,d4))+...
    (pts(2,d1)-pts(2,d2))*(pts(2,d3)-pts(2,d4))+...
    (pts(3,d1)-pts(3,d2))*(pts(3,d3)-pts(3,d4));
mu1 = (d(1,3,4,3)*d(4,3,2,1) - d(1,3,2,1)*d(4,3,4,3)) ... 
    / (d(2,1,2,1)*d(4,3,4,3)-d(4,3,2,1)*d(4,3,2,1));
mu2 = (d(1,3,4,3)+mu1*d(4,3,2,1)) ...
    / d(4,3,4,3);

if (isnan(mu1) || isnan(mu2)) 
    X1 = paramPointsOnLine(l1,0);
    X2 = paramPointsOnLine(l2,0);
    X = (X1+X2)/2;
    X(end) = 0; %Is a point at infinity...
else
    X1 = paramPointsOnLine(l1,mu1);
    X2 = paramPointsOnLine(l2,mu2);
    X = (X1+X2)/2;
end
if nargin ==0 
    mint = -2*max(abs(mu1),max(abs(mu2),5));
    maxt = 2*max(abs(mu1),max(abs(mu2),5));
    t = mint:(maxt-mint)/100:maxt;
    pts1 = paramPointsOnLine(l1,t); 
    pts2 = paramPointsOnLine(l2,t);

    plot3(pts(1,1),pts(2,1),pts(3,1),'rx');
    hold on;
    plot3(pts(1,2),pts(2,2),pts(3,2),'r^');
    plot3(pts(1,3),pts(2,3),pts(3,3),'gx');
    plot3(pts(1,4),pts(2,4),pts(3,4),'g^');
    plot3(pts1(1,:),pts1(2,:),pts1(3,:),'r-');
    plot3(pts2(1,:),pts2(2,:),pts2(3,:),'g-');
    
    if (X(4) ~= 0)
    plot3(X(1),X(2),X(3),'ks');
    plot3([X1(1) X2(1)],[X1(2) X2(2)],[X1(3) X2(3)],'ko-');
    end
    
    hold off;
    grid on;
    title('Pluecker Line Intersection');
    axis equal;
end