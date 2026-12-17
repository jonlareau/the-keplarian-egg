function [X X1 X2 mu1 mu2] = intersect2Lines(L1,L2)
%Find the intersection point of two lines l1 and l2.
%
%   [X X1 X2 mu1 mu2] = intersect2Lines(L1,L2)
%
%   If lines do not exactly intersect, find the midpoint along the shortest
%   line that joins l1 and l2.
%
%   If input lines are 2D (3 elements each) they will be converted to 3D
%   lines in the plane z = 1;
%


if nargin < 2
    X = [];
    X1 = [];
    X2 = [];
    mu1 = [];
    mu2 = [];
    for i=1:size(L1,2)
        for j=i+1:size(L1,2)
            [Xt X1t X2t mu1t mu2t] = plueckerLineIntersection(L1(:,i),L1(:,j));
            
            X(1:4,end+1) = Xt;
            X1(1:4,end+1) = X1t;
            X2(1:4,end+1) = X2t;
            mu1(end+1) = mu1t;
            mu2(end+1) = mu2t;
        end
    end
else
    [X X1 X2 mu1 mu2] = plueckerLineIntersection(L1,L2);
end

