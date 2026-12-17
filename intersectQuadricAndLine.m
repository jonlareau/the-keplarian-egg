function [X N T L2 I PM MU S] = intersectQuadricAndLine(Q,L,D,smode,rmode)
%Find the algebraic solution to the intersection of the quadric surface Q
%and the set of lines L. This solution runs in constant time complexity in
%the number of input lines O(1).
%
%[X N T L2 I PM MU S] = intersectQuadricAndLine(Q,L)
%[X N T L2 I PM MU S] = intersectQuadricAndLine(Q,P,D)
%[X N T L2 I PM MU S] = intersectQuadricAndLine(Q,P,D,mode)
%[X N T L2 I PM MU S] = intersectQuadricAndLine(Q,P,D,mode,rmode)
%
%Q - Quadric matrix
%L - Input Lines
%P - Input point
%D - Input direction vectors
%smode - Which solutions to supply? [('real'), 'imag', 'all']
%rmode - Which reporting mode to use? [('all'), 'first', 'last']
%
%X - Set of intersection points
%N - The normal rays (as Pluecker vectors) for each intersection point
%T - The parameterization term that can be used to parameterize the
%       location of each point along its line.
%L2 - The re-ordered set of input lines corresponding to each output
%       intersection point.
%I - indices into the columns of L corresponding to the output points
%PM - indicates which root was used (+/-1.0)
%MU - mean of the parameterization variable 
%S - standard deviation of the parameterization variable
%
%Instead of specifying the line(s) as columns of L, they can be specified
%by point(s) P and direction(s) D, both homogeneous.
%

X = [];
N = [];
T = [];
L2 = [];
I = [];
PM = [];
MU = [];
S = [];

if nargin == 0
    Q = [ 1.7718   -0.5186    0.1092   -0.1975
       -0.5186    0.3224    0.2079   -0.2500
        0.1092    0.2079    1.1504   -1.1124
       -0.1975   -0.2500   -1.1124   -1.0000]
   
    X0 = [3.5784, 2.7694, -1.3499, 1]';
	X1 = [0.7254, -0.0631, 0.7147, 1]';
    L = lineFromPoints(X0,X1)
end

if size(Q,1)==3
    mode = '2D';
elseif size(Q,1)==4
    mode = '3D';
    if (nargin < 3)
        L = toPlueckerVector(L);
    end
end

if nargin < 3 || isempty(D)
    R0 = paramPointsOnLine(L,0,mode);
    Rd = paramPointsOnLine(L,1,mode)-R0; %Direction Vector
else
    R0 = L;
    Rd = D;
    if strcmpi(mode ,'3D')
        L = toPlueckerVector(lineFromPointAndDirection(R0,Rd));
    else
        L = lineFromPointAndDirection(R0,Rd);
    end
end

if nargin < 4 || isempty(smode)
    smode = 'real';
end

if nargin < 5 || isempty(rmode)
    rmode = 'all';
end

%Rd = Rd / norm(Rd(1:3)); %Normalize to unit vector...

%Note: We don't bother normalizing to the unit vector because we want to make
%sure that when the parameterization term gets plugged into the output of
%paramPointsOnLine(), that the answers are consistent...
x = R0;
u = Rd;

%Normalize the quadratic matrix such that det(Q(1:end-1,1:end-1))>0
if abs(det(Q(1:end-1,1:end-1))) > eps
    if (Q(end)~=0)
        Q = -Q / Q(end);
    else
        Q = Q/norm(Q);
    end
    dq = det(Q(1:end-1,1:end-1));
    Q = Q*sign(dq);
end
    
a = sum(u.*(Q*u));
b = 2*sum(u.*(Q*x));
c = sum(x.*(Q*x));
mut = -b./(2*a);
st = a.^(-1/2);
ds = (b.^2-4*a.*c);
if strcmpi(smode,'real')
    ind = find(ds >= 0);
elseif strcmpi(smode,'imag')
    ind = find(ds < 0);
elseif strcmpi(smode,'all')
    ind = 1:numel(ds);
end
dis = sqrt(ds);
t0 = (-b-dis)./(2*a);
t1 = (-b+dis)./(2*a);

if ~isempty(ind)
    
    if strcmpi(rmode,'first')
        t0 = t0(ind);
        t1 = t1(ind);
    
        [T ti] = min([t0;t1]);
        PM = ti;
        PM(PM==2) = -1;
        X = bsxfun(@times,u(:,ind),T)+x(:,ind);
        L2 = L(:,ind);
        MU =  mut(ind);
        S = st(ind);
        I = ind;
        
    elseif strcmpi(rmode,'last')
        
        t0 = t0(ind);
        t1 = t1(ind);
    
        [T ti] = max([t0;t1]);
        PM = ti;
        PM(PM==2) = -1;
        X = bsxfun(@times,u(:,ind),T)+x(:,ind);
        L2 = L(:,ind);
        MU =  mut(ind);
        S = st(ind);
        I = ind;
        
    elseif strcmpi(rmode,'positive')
        
        t0 = t0(ind);
        t1 = t1(ind);
    
        %[T ti] = max([t0;t1]);
        ti = 2*ones(size(t1));
        T = t1;
        PM = ti;
        PM(PM==2) = -1;
        X = bsxfun(@times,u(:,ind),T)+x(:,ind);
        L2 = L(:,ind);
        MU =  mut(ind);
        S = st(ind);
        I = ind;
        
    elseif strcmpi(rmode,'negative')
        
        t0 = t0(ind);
        t1 = t1(ind);
    
        %[T ti] = max([t0;t1]);
        ti = ones(size(t0));
        T = t0;
        PM = ti;
        PM(PM==2) = -1;
        X = bsxfun(@times,u(:,ind),T)+x(:,ind);
        L2 = L(:,ind);
        MU =  mut(ind);
        S = st(ind);
        I = ind;
    else

        t0 = t0(ind);
        t1 = t1(ind);

        X0 = bsxfun(@times,u(:,ind),t0)+x(:,ind);
        X1 = bsxfun(@times,u(:,ind),t1)+x(:,ind);

        K = numel(t0)+numel(t1);
        X = zeros(size(u,1),K);
        T = zeros(1,K);
        I = zeros(1,K);
        PM = zeros(1,K);
        L2 = zeros(size(L,1),K);
        MU = zeros(1,K);
        S = zeros(1,K);

        PM(1:numel(t0)) = 1.0;
        PM(numel(t0)+1:K) = -1.0;
        T(1:numel(t0)) = t0;
        T(numel(t0)+1:K) = t1;
        X(:,1:numel(t0)) = X0;
        X(:,numel(t0)+1:K) = X1;
        L2(:,1:numel(t0)) = L(:,ind);
        L2(:,numel(t0)+1:K) = L(:,ind);
        MU(1:numel(t0)) = mut(ind);
        MU(numel(t0)+1:K) = mut(ind);
        S(1:numel(t0)) = st(ind);
        S(numel(t0)+1:K) = st(ind);
        I(:,1:numel(t0)) = ind;
        I(:,numel(t0)+1:K) = ind;
    end
    
    if strcmpi(mode,'2D')
        N = Q*X;
    elseif strcmpi(mode,'3D')
        N = lineFromPointAndDirection(X,planeNormal(Q*X));
        N = toPlueckerVector(N);
    end

    if nargout==0

        [Q1 H Hi dQ Qt] = getQuadricNormalForm(Q)
        %H'*(Q/norm(Q))*H
        if nargin ==0
            [Xq,Yq,Zq]=ellipsoid(0,0,0,1,1,1,20);
            Xhq = [Xq(:),Yq(:),Zq(:)]'; Xhq(4,:)=1;
            Xhq = H*Xhq ./ (H(4,:)*Xhq);
            Xq(:) = Xhq(1,:); Yq(:) = Xhq(2,:); Zq(:) = Xhq(3,:);

            surf(Xq,Yq,Zq,'LineStyle','none','FaceColor',[.5,.5,.5],'FaceAlpha',.2);
        else
            plotQuadric(Q,5,'b.',1000);
        end
        hold on;
        
        plot3(x(1,:)+MU*u(1),x(2,:)+MU*u(2),x(3,:)+MU*u(3),'ro');
        plot3(x(1,:),x(2,:),x(3,:),'ko');
        if ~isempty(X)
            plot3(X(1,:),X(2,:),X(3,:),'kx--');
            d21 = diff(X,1,2);
            plot3([d21(1)+X(1,2),X(1,2)],...
                [d21(2)+X(2,2),X(2,2)],...
                [d21(3)+X(3,2),X(3,2)],'k--');
            plot3([-d21(1)+X(1,1),X(1,1)],...
                [-d21(2)+X(2,1),X(2,1)],...
                [-d21(3)+X(3,1),X(3,1)],'k--');
        end
        hold off;
        xlabel('x');
        ylabel('y');
        zlabel('z');
        title('Intersection of Quadric and Line');
        
        figure(2)
        xp = [];
        tind = t0(1)-5:(t1(1)-t0(1)+2)/100:t1(1)+5;
        N = size(Q,1);
        x0 = bsxfun(@times,u(1:N,ind),t0(1))+x(1:N,ind);
        x1 = bsxfun(@times,u(1:N,ind),t1(1))+x(1:N,ind);
        xmu = bsxfun(@times,u(1:N,ind),mut)+x(1:N,ind);
        %zp = [];
        for ti = 1:numel(tind)
            xp(1:4,end+1) = bsxfun(@times,u(1:N,ind),tind(ti))+x(1:N,ind);
        end
        pr = mvnpdfeval(xp,Q);
        p0 = mvnpdfeval(x0,Q);
        p1 = mvnpdfeval(x1,Q);
        pmu = mvnpdfeval(xmu,Q);
        plot(tind, pr);
        hold on;
        plot([t0(1),t1(1)],[p0, p1],'r--');
        plot([t0(1),t1(1)],[p0, p1],'kx');
        plot(0,mvnpdfeval(x(:,1),Q),'ko');
        plot(mut,pmu,'ro');
        hold off;
        grid on;
        grid minor;
        xlabel('Parameterization variable t');
        ylabel('pdf along parameterized ray');
        title(['pdf(t), mu_t=',num2str(mut),', s_t=',num2str(st)]);
        drawnow;
        
    end
else
    X =[];
    N =[];
    T =[];
    L2 =[];
    I =[];
end
