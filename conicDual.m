function Cd = conicDual(C) 
%Generate the dual of a conic or quadric
%

if abs(det(C)) < eps
    %Singular so we try to use the adjoint (MVGCV p73)
    Cd = adjoint(C);
else
    Cd = pinv(C);
end
