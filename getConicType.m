function T = getConicType(Q)
%Classify a conic matrix as an ellipse (or circle), parabola, hyperbola, a
%point, two parallel lines, or two intersecting lines.
%

d = det(Q);
d3 = det(Q(1:end-1,1:end-1));

if d3>0 && d~=0
    T = 'Ellipse';
elseif d3 == 0 && d~=0
    T = 'Parabola';
elseif d3<0 && d~=0
    T = 'Hyperbola';
elseif d3>0 && d==0
    T = 'Point';
elseif d3 == 0 && d==0
    T = 'Parallel';
elseif d3<0 && d==0
    T = 'Intersect';
end