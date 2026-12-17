function [Ui Vi] = plueckerVectorIndices(varargin)
%Return the indices in a Pluecker line vector l that represent the U and V
%components.
%
%line := {U:V}, with 3-tuples U and V, with U.V = 0, and with U non-null.
%line := [L(Ui);L(Vi)] = [l(ui);l(vi)]
%
%line := {P-Q:PxQ}, for P and Q distinct points on L, and line is directed Q->P.
%line := {U:UxQ}, for U the direction of L and Q a point on L.
%line := {qP-pQ:PxQ}, for (P:p) and (Q:q) distinct homogeneous points on L.
%line := {ExF:fE-eF}, for [E:e] and [F:f] distinct planes containing L.
%
%[ui vi] = plueckerVectorIndices;
%

Ui = (1:3)';
Vi = (4:6)';