function Z = times(X,Y)
%TIMES (overloaded)

[X,Y,dim] = expandNDElements(X,Y);
Z = reshape(X .* Y,dim);
