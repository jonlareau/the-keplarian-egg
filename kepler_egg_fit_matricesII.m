function Z = kepler_egg_fit_matricesII(obs)

% A*H = c04
% (2*H*D + 2*A*K) = c13
% (2*H*E + 2*A*L) = c03 
% (A*I + 4*K*D + B*H) = c22 
% (4*K*E + 4*L*D + 2*A*M + 2*F*H) = c12 
% (4*L*E + A*J + C*H) = c02 
% (2*D*I + 2*B*K) = c31 
% (4*M*D + 2*E*I + 2*B*L + 4*F*K) = c21
% (2*J*D + 4*M*E + 2*C*K + 4*F*L) = c11
% (2*J*E + 2*C*L) = c01 
% B*I = c40
% (2*F*I + 2*B*M) = c30 
% (C*I + B*J + 4*F*M) = c20 
% (2*C*M + 2*F*J) = c10 
% C*J = c00

syms A B C D E F G H I J K L M real;

eqs = [A*H == obs(1);
    (2*H*D + 2*A*K) == obs(2);
    (2*H*E + 2*A*L) == obs(3); 
    (A*I + 4*K*D + B*H) == obs(4); 
    (4*K*E + 4*L*D + 2*A*M + 2*F*H) == obs(5); 
    (4*L*E + A*J + C*H) == obs(6); 
    (2*D*I + 2*B*K) == obs(7); 
    (4*M*D + 2*E*I + 2*B*L + 4*F*K) == obs(8); 
    (2*J*D + 4*M*E + 2*C*K + 4*F*L) == obs(9); 
    (2*J*E + 2*C*L) == obs(10) ; 
    B*I == obs(11); 
    (2*F*I + 2*B*M) == obs(12); 
    (C*I + B*J + 4*F*M) == obs(13); 
    (2*C*M + 2*F*J) == obs(14); 
    C*J == obs(15)];
vars = [A B C D E F H I J K L M];
 Z = solve(eqs)