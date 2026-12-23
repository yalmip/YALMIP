function X=diag(X,k)
%DIAG (overloaded)

n = X.dim(1);
m = X.dim(2);

if nargin == 1
    k = 0;
else
    validateattributes(k,{'numeric'},{'real','scalar','finite','integer'});
    k = double(k);
end

% Map the diagonal to linear indices once for all coefficient columns.
if min(n,m)==1
    count = n*m;
    side = count+abs(k);
    first = 1+max(-k,0)+side*max(k,0);
    [i,j,v] = find(X.basis);
    rows = first+(i-1)*(side+1);
    X.basis = sparse(rows,j,v,side^2,size(X.basis,2));
    X.dim = [side side];
else
    count = max(0,min(n+min(k,0),m-max(k,0)));
    first = 1+max(-k,0)+n*max(k,0);
    rows = first+(0:count-1)*(n+1);
    X.basis = X.basis(rows,:);
    X.dim = [count 1];
    X = clean(X);
end
% Reset info about conic terms
if isa(X,'sdpvar')    
    X.conicinfo = [0 0];
    X.extra.opname = '';
end
