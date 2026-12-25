function X = triangularPart(X,r,upper)
% The diagonal offset of a stored entry follows from its linear index.
% Avoid building a full mask of the matrix just to filter a sparse basis.
validateattributes(r,{'numeric'},{'real','scalar','finite','integer'});
n = X.dim(1);
[i,j,v] = find(X.basis);
offset = floor((i-1)/n)-mod(i-1,n);
if upper
    keep = offset>=double(r);
else
    keep = offset<=double(r);
end
B = sparse(i(keep),j(keep),v(keep),size(X.basis,1),size(X.basis,2));
if ~nnz(B(:,2:end))
    X = reshape(B(:,1),X.dim);
else
    X.basis = B;
    X.conicinfo = [0 0];
    X = clean(X);
end
