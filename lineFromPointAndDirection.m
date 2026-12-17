function L = lineFromPointAndDirection(X,u)
%Generate a line from a point X and direction vector u
%  L = lineFromPointAndDirection(X,u)
%  X must be in homogeneous format (last row == 1)
%

X = bsxfun(@rdivide,X,X(end,:)+(X(end,:)==0));
u(size(X,1),:) = 0;
X1 = bsxfun(@plus,X,u);
L = lineFromPoints(X,X1);