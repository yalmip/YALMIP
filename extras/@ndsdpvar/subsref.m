function X = subsref(Y,refs)
% SUBSREF (overloaded)

for i = 1:length(refs.subs)
    if isa(refs.subs{i},'sdpvar')
        X = milpsubsref(Y,refs);
        return
    end
end
if isequal(refs.type,'()')
    if length(refs.subs)==3 && length(Y.dim)==3 && strcmp(refs.subs{3},':')
        i = refs.subs{1};
        j = refs.subs{2};
        if isa(i,'double') && isscalar(i) && isreal(i) && i>=1 && i<=Y.dim(1) && i==fix(i) && ...
                isa(j,'double') && isscalar(j) && isreal(j) && j>=1 && j<=Y.dim(2) && j==fix(j)
            % Compute just the requested rows, even for transformed arrays.
            rows = i + (j-1)*Y.dim(1) + (0:Y.dim(3)-1)*Y.dim(1)*Y.dim(2);
            X = Y;
            X.dim = [1 1 Y.dim(3)];
            X.conicinfo = [0 0];
            if isequal(Y.conicinfo,[-1 0])
                X.basis = [spalloc(Y.dim(3),1,0) speye(Y.dim(3))];
                X.lmi_variables = Y.lmi_variables(rows);
            else
                X.basis = Y.basis(rows,:);
                X = clean(X);
            end
            return
        end
    elseif length(refs.subs)==1 && strcmp(refs.subs{1},':')
        X = Y;
        X.conicinfo = [0 0];
        X.dim = [prod(X.dim) 1];
        X = sdpvar([],[],[],[],[],[],[],struct(X));
        return
    end
end
X = Y;
base = reshape(1:size(Y.basis,1),X.dim);
base = subsref(base,refs);
X.basis = X.basis(base(:),:);
X.conicinfo = [0 0];
X.dim = size(base);
if nnz(X.basis)>0
    X = clean(X);
else
    X = reshape(full(X.basis(:,1)),X.dim);
end
