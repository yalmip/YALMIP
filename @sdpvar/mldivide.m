function y = mldivide(X,Y)
%MLDIVIDE (overloaded)

if isa(X,'sdpvar')
    error('Division of matrix variables not possible.')
end

y = Y;
y.conicinfo = [0 0];
n = Y.dim(1);
m = Y.dim(2);
if isscalar(X)
    y.basis = X\Y.basis;
    return
elseif m == 1
    y.basis = solveColumns(X,Y.basis);
    y.dim(1) = size(y.basis,1);
    return
end

% Treat all coefficient matrices as multiple right-hand sides so that
% backslash chooses and reuses a single factorization, even for tall X.
p = size(Y.basis,2);
h = size(X,2);
if issparse(Y.basis) && nnz(Y.basis) < m*p && nnz(Y.basis) > 0
    % A matrix of independent variables has only one active column per
    % coefficient matrix. Avoid forming or solving all the empty columns.
    [i,j,v] = find(Y.basis);
    [row,col] = ind2sub([n m],i);
    first = [true;diff(j)~=0 | diff(col)~=0];
    active = find(first);
    Z = solveColumns(X,sparse(row,cumsum(first),v,n,numel(active)));
    [r,k,v] = find(Z);
    a = active(k(:));
    y.basis = sparse(r(:)+(col(a)-1)*h,j(a),v(:),h*m,p);
else
    Z = solveColumns(X,reshape(Y.basis,n,m*p));
    y.basis = reshape(Z,h*m,p);
end
y.dim(1) = h;

function Z = solveColumns(A,B)
% Dense backslash can expand every sparse RHS to a full column. For a
% tall matrix of free variables that workspace grows quadratically.
limit = 2^21; % 16 MiB of real doubles
[n,h] = size(A);
if numel(B)<=limit || issparse(A) || ~issparse(B) || n<=h
    Z = A\B;
    return
end
% Project the sparse columns before the solve. Economy Q has only h
% columns and the projected RHS is the same size as the result.
[Q,R] = qr(A,0);
if rcond(R) > sqrt(eps(class(R)))
    Z = R\(Q'*B);
    return
end
% Let MATLAB decide the numerical rank in difficult cases. Bound the
% temporary RHS even on releases without reusable decompositions.
clear Q R
if exist('decomposition','class') == 8
    A = decomposition(A);
end
width = max(1,floor(limit/n));
Z = zeros(h,size(B,2));
for start = 1:width:size(B,2)
    k = start:min(size(B,2),start+width-1);
    Z(:,k) = A\full(B(:,k));
end
