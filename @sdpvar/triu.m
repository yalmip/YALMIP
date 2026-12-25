function X=triu(X,r)
%TRIU (overloaded)
if nargin==1
    r = 0;
end
X = triangularPart(X,r,true);
