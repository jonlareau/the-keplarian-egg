function pts = paramPointsOnLine(L,t,mode)
%Parameterizes the 3D points on line L using t
%
%pts = paramPointsOnLine(L,t)
%pts = paramPointsOnLine(L,t,'2D') -- Computes for 2D lines L = [3 x N]
%



if nargin < 3
    if size(L,1) == 3
        mode = '2D';
    else
        mode = '3D';
    end
end

if strcmpi(mode,'3D')
    l = toPlueckerVector(L); %make sure we've got the right format
    [ui vi] = plueckerVectorIndices;

    if size(l,2) > 1
        x = reshape(l(vi(1),:),1,1,[]);
        y = reshape(l(vi(2),:),1,1,[]);
        w = reshape(l(vi(3),:),1,1,[]);
        z = zeros(size(w));
        Cx = [z -w y; w z -x; -y x z];
        x = reshape(l(ui(1),:),1,1,[]);
        y = reshape(l(ui(2),:),1,1,[]);
        w = reshape(l(ui(3),:),1,1,[]);
        Lu = [x y w];
        Lut = [x;y;w];
        LvXLu = sum(bsxfun(@times,Cx,Lu),2);
        d = sum(Lu.*Lu,2); %dot product...
        d(d==0) = 1;

        A = bsxfun(@times,repmat(Lut,[1,numel(t),1]),t(:)');
        A = A + repmat(LvXLu,[1,numel(t),1]);
        A = bsxfun(@rdivide,A,d);
        A(4,:,:) = 1;
        pts = reshape(A,4,[]);

    elseif dot(l(ui),l(ui))==0
        %line at infinity
        pts = ([l(ui)*t(:)';zeros(1,numel(t))] + ...
            [crossMatrix(l(vi))*l(ui);1]);
    else
        %Real line in R3
        pts =([l(ui)*t(:)';zeros(1,numel(t))] + ...
            [crossMatrix(l(vi))*l(ui);dot(l(ui),l(ui))])/dot(l(ui),l(ui));

    end
    if strcmpi(mode,'2D')
        pts(3,:) = [];
    end
else
    M = -L(1,:)./L(2,:);
    B = -L(3,:)./L(2,:);
    
    x = t;
    y = M.*x+B;
    
    pts = [x(:) y(:)]'; 
    pts(3,:) = 1;
end

