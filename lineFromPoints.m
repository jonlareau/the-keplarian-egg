function L = lineFromPoints(A,B) 
%Compute the line L defined by a set of input points
%
%L = lineFromPoints(X)
%   Will compute a single line L that best fits the data in X, which is a
%   [3 x N] or [4 x N] matrix of homogeneous input points.  Algorithm uses
%   RANSAC estimation in order to find the best fit line to the data
%   points.
%
%L = lineFromPoints(X1,X2)
%   Datasets X1 and X2 must be the same size of [3 x N] or [4 x N].  With
%   this calling syntax the function will output a set of N lines
%   connecting each of the point pairs in the columns in X1 and X2. 
%


if size(A,1)==3
    %L = cross(A,B); %(MVGCV 28)
    if nargin == 1
        %We generate a single line based off of RANSAC of the points in A
        d = Inf;
        NITER = 1000;
        for i = 1:NITER
            X1 = A(:,randi(size(A,2)));
            X2 = A(:,randi(size(A,2)));
            if ~all(X1==X2)
                L1 = lineFromPoints(X1,X2);
                dt = median(sum(abs(L1'*A)));
                if (dt < d)
                    L = L1;
                    d = dt;
                end
            end
        end 
    else
        %We compute pairwise between A and B
        L = [(A(2,:).*B(3,:)-A(3,:).*B(2,:));
            (A(3,:).*B(1,:)-A(1,:).*B(3,:));
            (A(1,:).*B(2,:)-A(2,:).*B(1,:))];
    end
elseif size(A,1)==4
    if nargin ==1
        %We generate a single line based off of RANSAC of the points in A
        d = Inf;
        NITER = 1000;
        for i = 1:NITER
            X1 = A(:,randi(size(A,2)));
            X2 = A(:,randi(size(A,2)));
            if ~all(X1==X2)
                L1 = lineFromPoints(X1,X2);
                dt = median(sum(abs(plueckerMatrixDual(L1)*A)));
                if (dt < d)
                    L = L1;
                    d = dt;
                end
            end
        end  
    elseif size(A,2) >= 1
        L = zeros(4,4,max(size(A,2),size(B,2)));
        
        % Faster for larger matrices 
        %
        % [a;b;c;1]*[d e f 1]-[d;e;f;1]*[a b c 1] :=
        %
        %   [         0, a*e - b*d, a*f - c*d, a - d]
        %   [ b*d - a*e,         0, b*f - c*e, b - e]
        %   [ c*d - a*f, c*e - b*f,         0, c - f]
        %   [     d - a,     e - b,     f - c,     0]
        %
        a = A(1,:);
        b = A(2,:);
        c = A(3,:);
        d = B(1,:);
        e = B(2,:);
        f = B(3,:);
        L(1,2,:) = a.*e - b.*d;
        L(1,3,:) = a.*f - c.*d;
        L(1,4,:) = a - d;
        L(2,3,:) = b.*f - c.*e;
        L(2,4,:) = b - e;
        L(3,4,:) = c - f;
        L = L - permute(L,[2,1,3]);
    else
        L = A*B' - B*A';
    end
else
    error('Point entries must be 2Dh (3 elements) or 3Dh (4 elements)');
end

end
