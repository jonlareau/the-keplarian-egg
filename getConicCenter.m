function x = getConicCenter(C)
%Calculate the center of the conic defined by C
%
%




%http://en.wikipedia.org/wiki/Matrix_representation_of_conic_sections

z = zeros(size(C,1),1);
z(end) = 1;
if (C(end) ~= 0)
    C = C/C(end);
end

if abs(det(C(1:end-1,1:end-1)/norm(C(1:end-1,1:end-1)))) > eps
    % it is a nondegenerate central conic
    x = pinv(C(1:end-1,1:end-1))*C(1:end-1,end)*-sign(C(end));
    %x = pinv(C(1:end-1,1:end-1))*C(1:end-1,end)*sign(det(C));
    x(end+1) = 1;
elseif (z'*C*z) == -1
    % The conic is degenerate so lets assume the zero point
    x = z;
else
    % Otherwise try using SVD decomposition
    % [U S V] = svd(C/norm(C(1:end-1,1:end-1)));
    [U S V] = svd(C);
    x = V(:,end);
    x = x/x(end);
end