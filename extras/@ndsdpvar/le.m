function Z = le(X,Y)
%LE (overloaded)

Z = constraint(X,'<=',Y);
