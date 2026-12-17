classdef Ellipse
    %Simple Ellipse implementation that demonstrates basic relationships

    properties (Access = public)
        a; % Semi-Major Axis
        b; % Semi-Minor Axis
        H = eye(4,4); % Point Transformation
    end

    properties (Dependent, SetAccess = private)
        e; % Eccentricity
        l; % Semi-Latus Rectum
        c; % Linear Eccentricity / Distance to focus
        d; % Distance to Directrix
        f; % Flatness
        alpha; % Angular Eccentricity
        posFocus; % Positive Focus Point
        negFocus; % Negative Focus Point
        center; % Center point
        plane;
        coneApex;
    end

    methods(Static)

    end

    methods (Access = private)

    end

    methods


        function this=Ellipse(  a,   b, H)
            % this=Ellipse(  semiMajorAxis,   semiMinorAxis)

            %idxflip = a < b;
            %t = a(idxflip);
            %a(idxflip) = b(idxflip);
            %b(idxflip) = t;

            this.a = a(:)';
            this.b = b(:)';

            if nargin <3
                this.H = repmat(eye(4,4),[1,1,numel(a)]);
                ca = this.coneApex;
                for i = 1:numel(b)
                    theta = acos(dot(ca(1:3,i)/norm(ca(1:3,i)),[0;0;1]));
                    this.H(:,:,i) = makehgtform('yrotate',-theta);
                end
            else
                this.H = H;
            end
        end

        function d = get.d(this)
            % Position of the positive directrix
            d = this.a / this.e;
        end

        function c = get.c(this)
            % Linear Eccentricity
            c = sqrt(this.a.^2 - this.b.^2);
        end

        function e = get.e(this)
            % Eccentricity
            e = this.c ./ this.a;
        end

        function l = get.l(this)
            % Semi latus rectum
            l = this.a.*(1-this.e.^2);
        end

        function f = get.f(this)
            % Flattening
            f = 1-this.b./this.a;
        end

        function alpha = get.alpha(this)
            % Angular Eccentricity
            % https://en.wikipedia.org/wiki/Angular_eccentricity
            alpha = acos(this.b./this.a);
        end

        function posFocus = get.posFocus(this)
            % positive focus point
            nH = size(this.H,3);
            if nH==1
                posFocus = this.H*[this.c(:)';
                    zeros(2,numel(this.a));
                    ones(1,numel(this.a)); ];
            else
                posFocus = zeros(4,numel(this.a));
                for i=1:nH
                    posFocus(:,i) = this.H(:,:,i)*[this.c(i);0;0;1];
                end
            end
        end

        function negFocus = get.negFocus(this)
            % negative focus point
            nH = size(this.H,3);
            if nH==1
                negFocus = this.H*[-this.c(:)';
                    zeros(2,numel(this.a));
                    ones(1,numel(this.a)); ];
            else
                negFocus = zeros(4,numel(this.a));
                for i=1:nH
                    negFocus(:,i) = this.H(:,:,i)*[-this.c(i);0;0;1];
                end
            end
        end

        function plane = get.plane(this)
            plane = zeros(4,size(this.H,3));
            for i=1:size(this.H,3)
                ptb = this.H(:,:,i)*[0;this.b(i);0;1];
                pta = this.H(:,:,i)*[this.a(i);0;0;1];
                plane(:,i) = planeFromPoints([pta,...
                    this.center(:,i),ptb]);
            end
        end

        function coneApex = get.coneApex(this)

            coneApex = zeros(4,size(this.H,2));

            f1 = this.posFocus;

            % Make the 1st Dendelin Sphere
            [S1] = this.getS1();

            [A1,A2] = this.getExtrema();

            for i=1:size(this.H,3)
                U = this.H(:,:,i)*[0;0;1;1];
                D = this.H(:,:,i)*[0;0;-1;1];

                % Plane that runs through the spheres and the major axis
                Pa = planeFromPoints([U,D,A1(:,i)]);

                % %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
                % Polar plane of the perigee point, and computing the point
                % on the sphere S1.
                P1 = S1(:,:,i)*A1(:,i);
                % Intersection of the two planes should give a line on the
                % polar plane with one vertex on f1 and the other on the
                % surface of S1 in the Pa plane.
                L1 = lineFromPlanes(P1,Pa);
                % Compute the actual surface intersection point on the
                % sphere.
                X1 = intersectQuadricAndLine(S1(:,:,i),L1,[],'real','all');

                % Same thing for f2
                P2 = S1(:,:,i)*A2(:,i);
                L2 = lineFromPlanes(P2,Pa);
                X2 = intersectQuadricAndLine(S1(:,:,i),L2,[],'real','all');

                [~, mx1i] = max(sqrt(sum((X1-f1(:,i)).^2,1)));
                [~, mx2i] = max(sqrt(sum((X2-f1(:,i)).^2,1)));
                X1 = X1(:,mx1i);
                X2 = X2(:,mx2i);

                LA = X1*A1(:,1)'-A1(:,1)*X1';
                LB = X2*A2(:,1)'-A2(:,1)*X2';

                coneApex(:,i) = intersect2Lines(LA,LB);
            end
        end

        function center = get.center(this)
            % center
            nH = size(this.H,3);
            if nH==1
                center = this.H*[
                    zeros(3,numel(this.a));
                    ones(1,numel(this.a)); ];
            else
                center = zeros(4,numel(this.a));
                for i=1:nH
                    center(:,i) = this.H(:,:,i)*[0;0;0;1];
                end
            end
        end

        function [A1,A2,B1,B2] = getExtrema(this)
            A1 = zeros(4,size(this.H,2));
            A2 = zeros(4,size(this.H,2));
            B1 = zeros(4,size(this.H,2));
            B2 = zeros(4,size(this.H,2));
            for i=1:size(this.H,3)
                A1(:,i) = this.H(:,:,i)*[this.a(i);0;0;1];
                A2(:,i) = this.H(:,:,i)*[-this.a(i);0;0;1];
                B1(:,i) = this.H(:,:,i)*[0;this.b(i);0;1];
                B2(:,i) = this.H(:,:,i)*[0;-this.b(i);0;1];
            end
        end

        function [S1,S1c,S1r] = getS1(this, r)
            % Returns the first Dendelin Sphere
            %
            % In geometry, the Dandelin spheres are one or two spheres that
            % are tangent both to a plane and to a cone that intersects the
            % plane. The intersection of the cone and the plane is a conic
            % section, and the point at which either sphere touches the
            % plane is a focus of the conic section, so the Dandelin
            % spheres are also sometimes called focal spheres.
            %
            % https://en.wikipedia.org/wiki/Dandelin_spheres
            if nargin < 2
                r = this.e*this.a;
            end
            S1 = zeros(4,4,numel(this.a));
            S1c = zeros(4,numel(this.a));
            S1r = zeros(1,numel(this.a));
            for i=1:numel(this.a)
                % Make the 1st Dendelin Sphere
                %S1r(i) = (this.a(i)+this.b(i));
                %S1r(i) = (this.c(i));
                S1r(i) = r(i);
                S1(1:4,1:4,i) = diag([1./S1r(i).^2,1./S1r(i).^2,1./S1r(i).^2,-1]);
                Hs = this.H(:,:,i)*makehgtform('translate',[this.c(i);0;S1r(i)]);
                S1(1:4,1:4,i) = pinv(Hs)'*S1(1:4,1:4,i)*pinv(Hs);
                S1c(1:4,i) = this.H(:,:,i)*[this.c(i);0;S1r(i);1]; % Center of sphere 1
            end
        end

        function [S2,S2c,S2r] = getS2(this)
            % Returns the second Dendelin Sphere
            %
            % In geometry, the Dandelin spheres are one or two spheres that
            % are tangent both to a plane and to a cone that intersects the
            % plane. The intersection of the cone and the plane is a conic
            % section, and the point at which either sphere touches the
            % plane is a focus of the conic section, so the Dandelin
            % spheres are also sometimes called focal spheres.
            %
            % https://en.wikipedia.org/wiki/Dandelin_spheres
            S2 = zeros(4,4,numel(this.a));
            S2c = zeros(4,numel(this.a));
            S2r = zeros(1,numel(this.a));
            [~,S1c] = this.getS1();
            apex = this.coneApex();
            f1 = this.posFocus();
            f2 = this.negFocus();
            P = this.plane;
            Np = P ./ sqrt(sum(P(1:3,:).^2,1));
            Np(4,:) = 0;
            for i=1:numel(this.a)
                % %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
                % Now we need to compute the second sphere
                Lc = S1c(:,i)*apex(:,i)'-apex(:,i)*S1c(:,i)'; % Central line
                fp2= f2(:,i)-Np(:,i);
                Ln = f2(:,i)*fp2'-fp2*f2(:,i)';
                S2c(:,i) = intersect2Lines(Ln,Lc);
                S2r(i) = norm(S2c(:,i)-f2(:,i));
                S2(:,:,i) = diag([1./S2r(i).^2,1./S2r(i).^2,1./S2r(i).^2,-1]);
                Hs2 = makehgtform('translate',S2c(1:3,i));
                S2(:,:,i) = pinv(Hs2)'*S2(:,:,i)*pinv(Hs2);
            end
        end


        function [coeffs,params,cost,Axt] = get_ma2ta_coeffs(this)
            % Focus 1
            xf1 = [this.c;0;1];

            % The orbital conic in perifocal coords as a homogeneous
            % matrix
            %C3 = diag([1/this.a/this.a,1/this.b/this.b,-1]);

            % Explicitly compute mean, true, and eccentric anomalies
            % for this eccentricity over one period.  Each column is
            % time synced, so the ma(i) corresponds with t(i) and
            % ea(i), etc.  These will be used for generating our
            % formulas for our polynomials, as well as providing for
            % our error checks.
            ma =(-pi+2*pi/5000):2*pi/5000:pi;
            ta = ma2ta(this.e,ma,'iterative');

            % Unit circle directions
            Uta = [cos(ta);sin(ta)]; Uta(3,:) = 0;
            Uma = [cos(ma);sin(ma)]; Uma(3,:) = 0;

            %Compute the point where the mean anomaly vector and the true
            %anomaly vector intersect.
            %
            % Observe that this intersection point follows the trace of an
            % "egg" in the 2D XY plane.  Inverting this curve through the
            % equation of the orbital ellipse (by computing the polar)
            % results in what looks like a slightly skewed Viviani or Celia
            % curve.
            %
            % So if we can find the implicit projective equation of
            % this egg or its inversion, we could intersect the
            % mean anomaly vector with this surface to find the position
            % where the true anomaly vector intersects this surface.  Which
            % would be cool because it would provide a non-iterative
            % solution to determining the true anomaly from mean anomaly.
            lm = crossMatrix([0;0;1],[0;0;1]+Uma); %lines for mean anomaly
            lp = crossMatrix(xf1,xf1+Uta); %lines for (correct) true anomaly
            P = crossMatrix(lm,lp);  % Intersection Point (correct)
            P(3,P(3,:)==0) = 1;
            P = P ./ P(3,:);     % Normalize projective term

            %[P, H, B1, B2, ell, E, nu] = ...
            %    keplerian_egg_points(this.e, ma);

            % %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
            % Numerically solving the quartic coefficients

            %rownames = [
            %    "A*H*x^4",...
            %    "(2*H*D + 2*A*K)*x^3*y",...
            %    "(2*H*E + 2*A*L)*x^3",...
            %    "(A*I + 4*K*D + B*H)*x^2*y^2",...
            %    "(4*K*E + 4*L*D + 2*A*M + 2*F*H)*x^2*y",...
            %    "(4*L*E + A*J + C*H)*x^2",...
            %    "(2*D*I + 2*B*K)*x*y^3",...
            %    "(4*M*D + 2*E*I + 2*B*L + 4*F*K)*x*y^2",...
            %    "(2*J*D + 4*M*E + 4*F*L + 2*C*K)*x*y",...
            %    "(2*J*E + 2*C*L)*x",...
            %    "B*I*y^4",...
            %    "(2*F*I + 2*B*M)*y^3",...
            %    "(C*I + B*J + 4*F*M)*y^2",...
            %    "(2*F*J + 2*C*M)*y",...
            %    "C*J"];
            Axt = @(x,y,w) [
                x.^4;
                x.^3.*y;
                x.^3;
                x.^2.*y.^2;
                x.^2.*y;
                x.^2;
                x.*y.^3;
                x.*y.^2;
                x.*y;
                x;
                y.^4;
                y.^3;
                y.^2;
                y;
                ones(1,numel(y))]';

            % Evaluate the equation to solve for the coefficients
            % using the brute force computed results for this
            % eccentricity value
            [~,~,V] = svd(Axt(P(1,2:end-1),P(2,2:end-1)));
            V = V ./ V(4,:); % Normalize by c22 term.
            coeffs = V(:,end);

            % We have the coefficients to now map back to the
            % individual 3 x 3 matrix forms that make up the full
            % quartic.  This uses Levenberg Marquardt to try and do the
            % recovery.  Unfortunately there does not appear to be a clean
            % mapping back to dual 3x3 matrices.
            % [x y 1]*[A D E; D B F; E F C]*[x;y;1] * ...
            %       [x y 1]*[H K L; K I M; M L J]*[x; y; 1] := 0
            pidx = [1; 3; 4; 5; 6; 8; 10; 11; 12; 13; 14; 15];
            [params, cost] = kepler_egg_fit_matrices(V(:,end));
        end

        function [X12t,X34t] = plot(this)
            theta = 0:2*pi/100:2*pi;
            %whitebg k;
            nH = size(this.H,3);

            apex = this.coneApex;
            [S1,S1c,S1r] = this.getS1();
            [S2,S2c,S2r] = this.getS2();
            [A1,A2,B1,B2] = this.getExtrema();
            dpts1p = zeros(4,numel(this.a));
            dpts2p = zeros(4,numel(this.a));
            dpts1n = zeros(4,numel(this.a));
            dpts2n = zeros(4,numel(this.a));

            for i = 1:numel(this.a)
                dpts1p(:,i) = this.H(:,:,i)*[this.a(i)./this.e(i);-1;0;1];
                dpts2p(:,i) = this.H(:,:,i)*[this.a(i)./this.e(i);1;0;1];
                dpts1n(:,i) = this.H(:,:,i)*[-this.a(i)./this.e(i);-1;0;1];
                dpts2n(:,i) = this.H(:,:,i)*[-this.a(i)./this.e(i);1;0;1];

                Xn =[this.a(i).*cos(theta);
                    this.b(i).*sin(theta);
                    zeros(1,numel(theta));
                    ones(1,numel(theta))];
                X = this.H(:,:,min(nH,i))*Xn;
                x = X(1,:)'./X(4,:)';
                y = X(2,:)'./X(4,:)';
                z = X(3,:)'./X(4,:)';

                plot3(x,y,z,'m');
                hold on;

                Pd = S1(:,:,i)*apex(:,i);
                Pa = planeFromPoints([A1(:,i),A2(:,i),apex(:,i)]);
                Pb = planeFromPoints([B1(:,i),B2(:,i),apex(:,i)]);

                %Ld1 = lineFromPlanes(Pd,pinv(el.H)*[0;0;1;0]); %Directrix 1
                %x1d1 = intersectLineAndPlane(Ld1,pinv(el.H)*[0;1;0;1]);
                %x2d1 = intersectLineAndPlane(Ld1,pinv(el.H)*[0;-1;0;1]);

                La = lineFromPlanes(Pd,Pa);
                X12t = intersectQuadricAndLine(S1(:,:,i),La,[],'real','all');
                Lb = lineFromPlanes(Pd,Pb);
                X34t = intersectQuadricAndLine(S1(:,:,i),Lb,[],'real','all');
                plotPoints([X12t,X34t],'wo');

                Pd = S2(:,:,i)*apex(:,i);

                %Ld2 = lineFromPlanes(Pd,pinv(el.H)*[0;0;1;0]); %Directrix 2
                %x2d1 = intersectLineAndPlane(Ld2,pinv(el.H)*[0;1;0;1]);
                %x2d1 = intersectLineAndPlane(Ld2,pinv(el.H)*[0;-1;0;1]);

                La = lineFromPlanes(Pd,Pa);
                X12 = intersectQuadricAndLine(S2(:,:,i),La,[],'real','all');
                Lb = lineFromPlanes(Pd,Pb);
                X34 = intersectQuadricAndLine(S2(:,:,i),Lb,[],'real','all');
                plotPoints([X12,X34],'wo');

                plotPoints([apex(:,i),X12(:,1)],'w:');
                plotPoints([apex(:,i),X12(:,2)],'w:');
                plotPoints([apex(:,i),X34(:,1)],'w:');
                plotPoints([apex(:,i),X34(:,2)],'w:');

                plotPoints([dpts1p(:,i) dpts2p(:,i)],'w');
                plotPoints([dpts1n(:,i) dpts2n(:,i)],'w');

                %
                [xs,ys,zs] = sphere;
                Hs = makehgtform('translate',S1c(1:3,i),'scale',S1r);
                Xs = [xs(:),ys(:),zs(:)]'; Xs(4,:) = 1;
                Xs = Hs*Xs;
                xs(:) = Xs(1,:);
                ys(:) = Xs(2,:);
                zs(:) = Xs(3,:);
                %surf(xs,ys,zs,'FaceColor','none','EdgeColor','w','LineStyle',':');

                [xs,ys,zs] = sphere;
                Hs = makehgtform('translate',S2c(1:3,i),'scale',S2r);
                Xs = [xs(:),ys(:),zs(:)]'; Xs(4,:) = 1;
                Xs = Hs*Xs;
                xs(:) = Xs(1,:);
                ys(:) = Xs(2,:);
                zs(:) = Xs(3,:);
                %surf(xs,ys,zs,'FaceColor','none','EdgeColor','w','LineStyle',':');
                %
            end

            %plotQuadric(S1,[],'b.');
            %plotQuadric(S2,[],'b.');

            plotPoints(apex,'w.');
            %plotPoints(this.posFocus,'y+');
            %plotPoints(this.negFocus,'yo');
            %plotPoints(this.center,'y.');
            hold off;
            axis equal;
            xlim(1.2*[-max(this.a),max(this.a)]);
            ylim(1.2*[-max(this.a),max(this.a)]);
            zlim(2*[-max(this.a),max(this.a)]);
            grid on;
            grid minor;
            title('Ellipse with conic section determined by Dandelin Spheres');
        end
    end
end

