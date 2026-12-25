function X=tril(X,r)
%TRIL (overloaded)
if nargin==1
    r = 0;
end
X = triangularPart(X,r,false);
