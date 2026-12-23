function [R,p,cols] = factorizeQuadratic(Q)
%FACTORIZEQUADRATIC Find R with Q = R'*R, or return p ~= 0.
% R(:,cols) is an invertible triangular factor of an independent block.
% Q is the real symmetric matrix returned by quaddecomp. Never add a
% diagonal perturbation to Q, since R is used to build the actual model.
R = [];
p = 1;
cols = [];
d = full(diag(Q));
if isempty(Q) || ~isreal(Q) || any(d<0) || any(~isfinite(nonzeros(Q)))
    return
end
if any(d==0)
    % A PSD matrix has zero rows and columns at every zero diagonal.
    if nnz(Q(d==0,:))
        return
    end
    active = find(d>0);
    if isempty(active)
        R = sparse(0,length(d));
        p = 0;
        return
    end
    [B,p,independent] = factorizeQuadratic(Q(active,active));
    if ~p
        [i,j,v] = find(B);
        R = sparse(i,active(j),v,size(B,1),length(d));
        cols = active(independent);
    end
    return
end

% Keep the common positive definite case sparse.
[R,p] = chol(Q);
if ~p
    cols = (1:length(d))';
    return
end
R = [];
% Disconnected blocks can have very different scales and ranks. Avoid
% forming a dense matrix for the entire problem if a single block fails.
if issparse(Q) && length(d)>64
    [order,~,start] = dmperm(Q);
    if length(start)>2
        blocks = cell(1,length(start)-1);
        independent = cell(size(blocks));
        for k = 1:length(blocks)
            idx = order(start(k):start(k+1)-1);
            [B,p,pivots] = factorizeQuadratic(Q(idx,idx));
            if p
                return
            end
            blocks{k} = sparse(B);
            independent{k} = idx(pivots);
        end
        R = blkdiag(blocks{:});
        R(:,order) = R;
        cols = [independent{:}]';
        return
    end
end

% Test curvature in coordinates with unit diagonal so that small but
% independent terms survive. Eigenvalues retain the sign of each mode.
n = length(d);
D = spdiags(1./sqrt(d),0,n,n);
A = D*Q*D;
if norm(A(:),inf)>1+16*eps
    return
end
A = full((A+A')/2);
[V,S] = eig(A);
e = diag(S);
tol = 16*eps(max(abs(e)));
if any(e < -tol)
    return
end
% Factor independent columns and solve for dependent ones. This keeps
% exact null directions such as (x+y)^2 even when x and y are large.
keep = e>tol;
[~,~,order] = qr(bsxfun(@times,sqrt(e(keep)),V(:,keep)'),'vector');
cols = order(1:nnz(keep))';
[U,p] = chol(A(cols,cols));
if p
    return
end
B = U'\A(cols,:);
B(:,cols) = U;
R = B*spdiags(sqrt(d),0,n,n);
