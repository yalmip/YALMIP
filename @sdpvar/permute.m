function X=permute(X,p)
%PERMUTE (overloaded)

% Validate the permutation without allocating a matrix of linear indices.
permute(0,p);
if numel(p) == 2
    if p(1) == 2
        X = transpose(X);
    end
else
    % Inserting singleton axes only changes the storage order when the
    % two original axes exchange positions.
    sz = [X.dim ones(1,numel(p)-2)];
    if find(p==2,1) < find(p==1,1)
        X = transpose(X);
    end
    sz = sz(p);
    while numel(sz)>2 && sz(end)==1
        sz(end) = [];
    end
    X.dim = sz;
end
X.conicinfo = [0 0];
X.extra.opname = '';
if numel(X.dim)>2
    X = ndsdpvar(X);
end
