function X = uminus(X)
% UMINUS (overloaded)

X.basis = -X.basis;
X.conicinfo = [0 0];
