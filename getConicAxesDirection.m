function [varargout] = getConicAxesDirection(C)
%Get the axes directions for the input conic or quadric
%
%[AX] = getConicAxesDirection(C)
%[AX L1 L2] = getConicAxesDirection(C)
%
%AX - is the [2 x 2] eigenvector matrix defining the conic axes.
%L1, L2 - The Pluecker Vector Lines representing the conic axes.
%
%



[ax D] = eigs(C(1:end-1,1:end-1),2);
c = getConicCenter(C);

if nargout > 0
    varargout{1} = ax;
end

ax(end+1,:) = 0;

for i = 2:nargout
    varargout{i} = crossMatrix(c,ax(1:end,i-1));
end
