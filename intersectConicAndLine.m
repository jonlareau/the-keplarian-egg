function [X N T L2 I] = intersectConicAndLine(C,l)
%Find the algebraic solution to the intersection of the Conic Section C
%and the set of lines L.  If the set of lines is not on the Z=0 plane, they
%will be projected to Z=0;
%
%[X N T L2 I] = intersectConicAndLine(C,L)
%
%X - Set of intersection points
%N - The normal vectors for each intersection point
%T - The parameterization term that can be used to parameterize the
%       location of each point along its line.
%L2 - The re-ordered set of input lines corresponding to each output
%       intersection point.
%I - indices into the columns of L corresponding to the output points
%

if nargin == 0
    C = randomConic;
    l = randomLine(1);
end   

[X N T L2 I] = intersectQuadricAndLine(C,l);

if nargout==0
    whitebg k
    plotConic(C);
    hold on;
    %plotLine(L,1,'r');
    plotLine(l,10,'w');
    if ~isempty(T)
        plotLine(N,10,'c-.');
        plotPoints(X(1:2,:),'wo');
    end
    hold off;
    title('Intersection of Conic and Line');
end
