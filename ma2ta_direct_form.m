function [ta,ta_res,t,ri] = ...
    ma2ta_direct_form(e,ma,A,B,C,D,E,F,H,I,J,K,L,M)
% e := eccentricity
% a := semi-major 
% ma := mean anomaly angle in radians
% [A,B,C,D,E,F,H,I,J,K,L,M] := precomputed quartic coefficients for this
%   eccentricity

% Generate the direct form of the transformation from mean anomaly to true
% anomaly using the intersection of the mean anomaly line with the plane
% quartic for the specific eccentricity.

% syms ma t A B C D E F H I J K L M real;
% x = t*cos(ma);
% y = t*sin(ma);
% Q1 = [A D E; D B F; E F C];
% Q2 = [H K L; K I M; L M J];
% Xv = [x;y;1];
% Q = Xv'*Q1*Xv*Xv'*Q2*Xv;
% S = solve(Q==0,t,'maxdegree',4);
%
% matlabFunction(S, ...
%    'File', "ma2ta_direct_form", ...
%    'Vars', ["ma","A","B","C","D","E","F","H","I","J","K","L","M"], ...
%    'Outputs',"ta",...
%    'Optimize', true, ...
%    'Comments', "");  


% Semi-major axis
a = 1;
% Scaled semi-minor axis
b = sqrt(1-a.*a);
% Scaled focus offset
c = sqrt(a^2-b*2);

if nargin == 2
    % We will need to compute the parameters for this eccentricity
    el = Ellipse(a, b);
    [coeffs,params,cost] = el.get_ma2ta_coeffs();

    A = params(1);  B = params(2);  C = params(3);
    D = params(4);  E = params(5);  F = params(6);
    H = params(7);  I = params(8);  J = params(9);
    K = params(10);  L = params(11);  M = params(12);
end

if nargin == 3
    params = A;

    A = params(1);  B = params(2);  C = params(3);
    D = params(4);  E = params(5);  F = params(6);
    H = params(7);  I = params(8);  J = params(9);
    K = params(10);  L = params(11);  M = params(12);
end

% Define the two quadratics that make up the quartic
%Q1 = [A D E; D B F; E F C];
%Q2 = [H K L; K I M; L M J];

% Compute the line parameterization terms for each of the four roots of the
% quartic given the precomputed coefficients for Q1 and Q2.
t2 = cos(ma);
t3 = sin(ma);
t8 = sqrt(3.0);
t9 = sqrt(6.0);
t4 = A.*t2;
t5 = D.*t2;
t6 = B.*t3;
t7 = D.*t3;
t10 = E.*t2.*2.0;
t11 = F.*t3.*2.0;
t12 = C.*H.*t2;
t13 = C.*K.*t2;
t14 = C.*I.*t3;
t15 = C.*K.*t3;
t16 = C.*L.*t2.*2.0;
t17 = C.*M.*t3.*2.0;
t18 = t4+t7;
t19 = t5+t6;
t20 = t10+t11;
t21 = t2.*t18;
t22 = t3.*t19;
t23 = J.*t20;
t24 = L.*t20;
t25 = M.*t20;
t26 = H.*t2.*t20;
t27 = K.*t2.*t20;
t29 = I.*t3.*t20;
t30 = K.*t3.*t20;
t28 = t2.*t24;
t31 = t3.*t25;
t32 = t12+t15+t24;
t33 = t13+t14+t25;
t34 = t21+t22;
t35 = t16+t17+t23;
t36 = t2.*t32;
t37 = J.*t34;
t38 = L.*t34;
t39 = M.*t34;
t40 = t3.*t33;
t41 = I.*t3.*t34;
t42 = K.*t3.*t34;
t44 = H.*t2.*t34;
t45 = K.*t2.*t34;
t43 = t3.*t39;
t46 = t2.*t38;
t47 = t26+t30+t38;
t48 = t27+t29+t39;
t49 = t42+t44;
t50 = t41+t45;
t55 = t28+t31+t36+t37+t40;
t51 = t2.*t47;
t52 = t3.*t48;
t53 = t2.*t49;
t54 = t3.*t50;
t56 = t53+t54;
t65 = t43+t46+t51+t52;
t57 = 1.0./t56;
t66 = t65.^2;
t67 = t65.^3;
t58 = t57.^2;
t59 = t57.^3;
t61 = C.*J.*t57;
t64 = t35.*t57;
t68 = t66.^2;
t69 = t55.*t57;
t70 = (t57.*t65)./4.0;
t60 = t58.^2;
t63 = t61.*1.2e+1;
t71 = -t70;
t72 = t58.*t66.*(3.0./8.0);
t73 = (t59.*t67)./8.0;
t78 = t35.*t58.*t65.*3.0;
t80 = (t35.*t58.*t65)./4.0;
t81 = (t55.*t58.*t65)./2.0;
t83 = t55.*t59.*t66.*(3.0./4.0);
t84 = (t55.*t59.*t66)./1.6e+1;
t74 = -t72;
t75 = t60.*t68.*(3.0./2.56e+2);
t76 = t60.*t68.*(9.0./6.4e+1);
t79 = -t78;
t82 = -t81;
t77 = -t76;
t86 = t69+t74;
t92 = t64+t73+t82;
t99 = (t61-t75-t80+t84).^2;
t101 = (t61-t75-t80+t84).^3.*-2.56e+2;
t87 = t86.^2;
t88 = t86.^3;
t93 = t92.^2;
t103 = t86.*(t61-t75-t80+t84).*(-4.0./3.0);
t104 = t86.*(t61-t75-t80+t84).*-7.2e+1;
t89 = t87.^2;
t90 = t88.*2.0;
t91 = t88./2.7e+1;
t94 = t93.^2;
t95 = t93.*2.7e+1;
t97 = t93./2.0;
t102 = t88.*t93.*4.0;
t106 = t87.*t99.*1.28e+2;
t107 = t86.*t93.*(t61-t75-t80+t84).*-1.44e+2;
t96 = t94.*2.7e+1;
t105 = t89.*(t61-t75-t80+t84).*-1.6e+1;
t108 = t96+t101+t102+t105+t106+t107;
t109 = sqrt(t108);
t110 = t8.*t109.*3.0;
t111 = (t8.*t109)./1.8e+1;
t112 = t90+t95+t104+t110;
t114 = t91+t97+t103+t111;
t113 = sqrt(t112);
t115 = t114.^(1.0./3.0);
t117 = 1.0./t114.^(1.0./6.0);
t116 = t115.^2;
t119 = t86.*t115.*6.0;
t121 = t9.*t92.*t113.*3.0;
t118 = t116.*9.0;
t120 = -t119;
t122 = -t121;
t123 = t63+t77+t79+t83+t87+t118+t120;
t124 = sqrt(t123);
t125 = 1.0./t123.^(1.0./4.0);
t126 = t87.*t124;
t128 = t124.*(t61-t75-t80+t84).*-1.2e+1;
t130 = t116.*t124.*-9.0;
t131 = (t117.*t124)./6.0;
t133 = t86.*t115.*t124.*1.2e+1;
t127 = -t126;
t132 = -t131;
t134 = -t133;
t135 = t121+t127+t128+t130+t134;
t136 = t122+t127+t128+t130+t134;
t137 = sqrt(t135);
t138 = sqrt(t136);
t139 = (t117.*t125.*t137)./6.0;
t140 = (t117.*t125.*t138)./6.0;
t = real([t71+t132-t139; t71+t132+t139; t71+t131-t140; t71+t131+t140]);

[ta, ta_res,ri] = t2ta(e,ma,t);