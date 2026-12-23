function yes = isSymmetricBasis(B,n,hermitian,exact)
% Each column is one vectorized coefficient matrix, including the constant.
if ~isa(B,'double')
    B = mid(B);
end
% For large sparse matrices, transpose only the stored entries. This
% also avoids a costly sparse row permutation for bases with thousands
% of columns and only one or two entries per variable, such as P+I.
stored = nnz(B);
if stored < n*n || (n>=64 && stored<=4*size(B,2))
    [i,j,v] = find(B);
    col = ceil(i/n);
    row = i - (col-1)*n;
    T = sparse(col+(row-1)*n,j,v,n*n,size(B,2));
else
    order = reshape(1:n*n,n,n).';
    T = B(order(:),:);
end
if hermitian && ~isreal(B)
    T = conj(T);
end
residual = B-T;
yes = nnz(residual)==0;
if ~yes && ~exact
    % Both orientations are tested. A missing mirrored coefficient has
    % zero tolerance, regardless of the scale of the other coefficients.
    yes = nnz(abs(residual) > (100*eps)*abs(B))==0;
end
