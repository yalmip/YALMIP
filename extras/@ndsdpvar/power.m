function Z = power(X,Y)
%POWER (overloaded)

[X,Y,dim] = expandNDElements(X,Y);
Z = reshape(X .^ Y,dim);
