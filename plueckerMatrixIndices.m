function [Ui Vi A B] = plueckerMatrixIndices(varargin)
%Return the indices in a Pluecker line matrix L that represent the U and V
%components of the corresponding line vector l.
%
%line := {U:V}, with 3-tuples U and V, with U.V = 0, and with U non-null.
%line := [L(Ui);L(Vi)] = [l(ui);l(vi)]
%
%line := {P-Q:PxQ}, for P and Q distinct points on L, and line is directed Q->P.
%line := {U:UxQ}, for U the direction of L and Q a point on L.
%line := {qP-pQ:PxQ}, for (P:p) and (Q:q) distinct homogeneous points on L.
%line := {ExF:fE-eF}, for [E:e] and [F:f] distinct planes containing L.
%
%[Ui Vi] = plueckerMatrixIndices;
%[Ur Uc Vr Vc] = plueckerMatrixIndices;
%

Ui = (13:15)';
Vi = [10,3,5]';

if nargout == 4
    Ui = (1:3)';
    Vi = [4;4;4];
    
    A = [2;3;1];
    B = [3;1;2];
end