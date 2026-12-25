function Z = variable_replace(X,Y,W)

[mt,variabletype] = yalmip('monomtable');
Yvariables = getvariablesSORTED(Y);
Xbase = getbase(X);
Xvariables = getvariables(X);

if any(variabletype(Yvariables))
    % Replace whole monomials before substituting the remaining factors.
    % Add their new values last so substitutions are simultaneous and
    % terms with a shared variable ID combine into one basis column.
    monoms = find(variabletype(Yvariables));
    [hit,idx] = ismember(Xvariables,Yvariables(monoms));
    Z = X;
    if any(hit)
        columns = 1+find(hit);
        direct = Xbase(:,columns)*reshape(W(monoms(idx(hit))),[],1);
        Xbase(:,columns) = 0;
        Z = clean(setbase(X,Xbase));
    end
    ordinary = find(variabletype(Yvariables)==0);
    if ~isempty(ordinary)
        Z = replace(Z,Y(ordinary),W(ordinary),0);
    end
    if any(hit)
        Z = Z + reshape(direct,size(X));
    end
    return
end

% Linear, or at least linear in Y
if all(variabletype(Xvariables) == 0) %| all(sum(mt(any(mt(getvariables(X),getvariables(Y)),2),:),2)==1)
    % Simple linear replacement    
    [aa,bb] = ismember(Xvariables,Yvariables);
    i1 = find(aa);
    v1 = bb(i1);
    i2 = find(~aa);
    v2 = Xvariables(i2);    
    v = sparse(i1,ones(length(i1),1),W(v1),length(Xvariables),1);
    v = v + sparse(i2,ones(length(i2),1),recover(v2),length(Xvariables),1);    
    Z = Xbase*[1;v];    
    Z = reshape(Z,size(X,1),size(X,2));
else
    if nnz(mt(getvariables(X),getvariables(Y)))==0
        Z = X;
    else
        Z = nonlinearreplace(X,Y,W);
    end
    return
end

function Yvariables = getvariablesSORTED(Y)
B = getbase(Y);
v = getvariables(Y);
[rows,cols,coeffs] = find(B(:,2:end));
if any(B(:,1)) || any(coeffs~=1) || numel(unique(rows))~=size(B,1) || numel(rows)~=size(B,1)
    error('YALMIP:InvalidReplaceTarget','Symbolic replacement requires a vector of variables.');
end
% The rows of Y select variables in the user's substitution order.
Yvariables(rows) = v(cols);

