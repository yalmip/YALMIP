function B = applyBasisColumns(B,n,m,operation)
% Apply a column-wise linear map to each n-by-m coefficient matrix.
p = size(B,2);
if issparse(B) && nnz(B) < m*p && nnz(B) > 0
    % A matrix of free variables has only one active column per term.
    % Pack those columns before reshaping to avoid m*p column pointers.
    [i,j,v] = find(B);
    [row,col] = ind2sub([n m],i);
    first = [true;diff(j)~=0 | diff(col)~=0];
    active = find(first);
    Z = operation(sparse(row,cumsum(first),v,n,numel(active)));
    h = size(Z,1);
    [r,k,v] = find(Z);
    a = active(k(:));
    B = sparse(r(:)+(col(a)-1)*h,j(a),v(:),h*m,p);
else
    Z = operation(reshape(B,n,m*p));
    B = reshape(Z,size(Z,1)*m,p);
end
