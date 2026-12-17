function cm = crossMatrix(x,x1)
%Compute the cross matrix [X]_x of a 3 element vector
%
%>> cm = crossMatrix(x);
%   x - 3 element vector
%   cm - [ 0 -x(3) x(2); x(3) 0 -x(1); -x(2) x(1) 0];
%
%ALTERNATIVE SYNTAX:
%
%>> cm = crossMatrix(x,x1);
%   x - [3 x N] element matrix
%   x1 - [3 x N] element matrix
%   cm - [3 x N] matrix consisting of the cross product between matching
%       columns of x & x1
%



if nargin ==1
    if size(x,1) ~= 3
        x = x';
    end
    a = reshape(x(1,:),1,1,[]);
    b = reshape(x(2,:),1,1,[]);
    c = reshape(x(3,:),1,1,[]);
    z = zeros(size(c));
    cm = [ z -c  b; 
           c  z -a; 
          -b  a  z]; %MVGCV p581
elseif nargin ==2
    if numel(x) == 3 && numel(x1) == 3
        cm = [x(2).*x1(3)-x(3).*x1(2);
            x(3).*x1(1)-x(1).*x1(3);
            x(1).*x1(2)-x(2).*x1(1)];
    elseif numel(x) == 3
        cm = [x(2).*x1(3,:)-x(3).*x1(2,:);
            x(3).*x1(1,:)-x(1).*x1(3,:);
            x(1).*x1(2,:)-x(2).*x1(1,:)];
    elseif numel(x1) == 3
        cm = [x(2,:).*x1(3)-x(3,:).*x1(2);
            x(3,:).*x1(1)-x(1,:).*x1(3);
            x(1,:).*x1(2)-x(2,:).*x1(1)];
    else
        cm = [x(2,:).*x1(3,:)-x(3,:).*x1(2,:);
            x(3,:).*x1(1,:)-x(1,:).*x1(3,:);
            x(1,:).*x1(2,:)-x(2,:).*x1(1,:)];
    end
end
