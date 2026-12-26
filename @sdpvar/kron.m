function y = kron(X,Y)
%KRON (overloaded)

if isequal(X,1)
    y = Y;
    return;
end

if isequal(Y,1)
    y = X;
    return
end

if (isa(X,'sdpvar') & isa(Y,'sdpvar'))
    y = [];
    s.type = '()';
    for i = 1:size(X,1)
        this_row = [];       
        for j = 1:size(X,2);
            s.subs = {i,j};
            this_row = [this_row subsref(X,s)*Y];
        end
        y = [y;this_row];
    end    
    return
end

% Form all coefficient products at once, including the constant column.
sx = size(X);
sy = size(Y);
if isa(X,'sdpvar')
    y = X;
    B = kron(X.basis,sparse(Y(:)));
else
    y = Y;
    B = kron(sparse(X(:)),Y.basis);
end

% Rows of B vary in order (rowY,colY,rowX,colX). Vectorizing the
% Kronecker product interchanges the middle two dimensions.
if sy(2)>1 && sx(1)>1
    if nnz(B)<size(B,1)/4
        % Avoid allocating a permutation the size of a sparse result.
        [i,j,v] = find(B);
        [ry,cy,rx,cx] = ind2sub([sy sx],i);
        rows = sub2ind([sy(1) sx(1) sy(2) sx(2)],ry,rx,cy,cx);
        B = sparse(rows,j,v,size(B,1),size(B,2));
    else
        rows = permute(reshape(1:size(B,1),[sy sx]),[1 3 2 4]);
        B = B(rows(:),:);
    end
end
y.basis = B;
y.dim = sx.*sy;
y = clean(y);
% Reset info about conic terms
if isa(y,'sdpvar')
    y.conicinfo = [0 0];
end
