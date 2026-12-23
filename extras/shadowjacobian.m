function dfdx = shadowjacobian(f,x)
% See SDPVAR/jacobian

if nargin==1
    x = recover(depends(f));
end
if isa(f,'double')
    dfdx = zeros(size(f,1),numel(x));
    return
end
if size(f,2)>1
    error('Jacobian only defined for column vectors.')
end

% Differentiate each distinct monomial once for each variable it contains.
% The coefficient matrix maps the resulting terms to entries of J(:).
mt = yalmip('monomtable');
fvars = getvariables(f);
xvars = getvariables(x);
nf = numel(f);
nx = numel(xvars);
[term,col,power] = find(mt(fvars,xvars));
if isempty(term)
    dfdx = zeros(nf,numel(x));
    return
end
term = term(:);
col = col(:);
power = power(:);
nt = numel(term);
basis = getbase(f);
[row,k,v] = find(basis(:,1+term));
row = row(:) + nf*(col(k(:))-1);
coeff = sparse(row,k(:),v(:).*power(k(:)),nf*nx,nt);

% Subtract one only from the exponent being differentiated. No conjugate
% transpose is involved, even when the polynomial coefficients are complex.
vars = find(any(mt(fvars,:),1));
[~,wrt] = ismember(xvars,vars);
powers = mt(fvars(term),vars) - sparse(1:nt,wrt(col),1,nt,numel(vars));
if nnz(powers)==0
    dfdx = reshape(full(sum(coeff,2)),nf,nx);
else
    monomials = recovermonoms(powers,recover(vars));
    dfdx = reshape(coeff*monomials,nf,nx);
end

% The monomial table is ordered by variable ID. The input can contain a
% permutation or repeated entries, e.g. the two halves of a symmetric X.
if nargin==2
    [rows,columns] = find(getbase(x));
    if numel(rows)~=numel(x) || any(columns==1) || numel(unique(rows))~=numel(x)
        error('YALMIP:InvalidJacobianVariables','Each entry of x must identify one variable.');
    end
    order = zeros(1,numel(x));
    order(rows) = columns-1;
    if numel(order)~=nx || any(order~=(1:nx))
        dfdx = dfdx(:,order);
    end
end
