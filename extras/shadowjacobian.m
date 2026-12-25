function dfdx = shadowjacobian(f,x)
% See SDPVAR/jacobian

if nargin==1
    x = recover(differentiationVariables(f));
end
if isa(f,'double')
    dfdx = zeroJacobian(numel(f),numel(x));
    return
end
if size(f,2)>1
    error('Jacobian only defined for column vectors.')
end

extended = yalmip('extvariables');
if ~isempty(extended)
    % Explicit differentiation variables remain independent, even when
    % the user asks for a partial with respect to an operator output.
    active = setdiff(intersect(depends(f),extended),getvariables(x));
    if ~isempty(active)
        dfdx = callbackJacobian(f,x,active);
        return
    end
end
dfdx = polynomialJacobian(f,x);

function dfdx = polynomialJacobian(f,x)
% Differentiate each distinct monomial once for each variable it contains.
% The coefficient matrix maps the resulting terms to entries of J(:).
mt = yalmip('monomtable');
fvars = getvariables(f);
xvars = getvariables(x);
nf = numel(f);
nx = numel(xvars);
[term,col,power] = find(mt(fvars,xvars));
if isempty(term)
    dfdx = zeroJacobian(nf,numel(x));
    return
end
term = term(:);
col = col(:);
power = power(:);
nt = numel(term);
basis = getbase(f);
[row,k,v] = find(basis(:,1+term));
weights = v(:).*power(k(:));

% Subtract one only from the exponent being differentiated. No conjugate
% transpose is involved, even when the polynomial coefficients are complex.
vars = find(any(mt(fvars,:),1));
[~,wrt] = ismember(xvars,vars);
powers = mt(fvars(term),vars) - sparse(1:nt,wrt(col),1,nt,numel(vars));
if nnz(powers)==0
    % Form the numeric Jacobian directly. In particular, avoid an nf*nx
    % workspace when differentiating a large sparse linear mapping.
    dfdx = sparse(row(:),col(k(:)),weights,nf,nx);
    if 2*nnz(dfdx)+nx+1 >= nf*nx
        dfdx = full(dfdx);
    end
else
    row = row(:) + nf*(col(k(:))-1);
    coeff = sparse(row,k(:),weights,nf*nx,nt);
    monomials = recovermonoms(powers,recover(vars));
    dfdx = reshape(coeff*monomials,nf,nx);
end

% The monomial table is ordered by variable ID. The input can contain a
% permutation or repeated entries, e.g. the two halves of a symmetric X.
[rows,columns] = find(getbase(x));
if numel(rows)~=numel(x) || any(columns==1) || numel(unique(rows))~=numel(x)
    error('YALMIP:InvalidJacobianVariables','Each entry of x must identify one variable.');
end
order = zeros(1,numel(x));
order(rows) = columns-1;
if numel(order)~=nx || any(order~=(1:nx))
    dfdx = dfdx(:,order);
end

function J = callbackJacobian(f,x,active)
% First differentiate the polynomial treating callback outputs as
% independent, then propagate their derivatives through the arguments.
n = numel(x);
partial = polynomialJacobian(f,[x(:);recover(active(:))]);
J = partial(:,1:n);
ops = yalmip('extstruct',active);
if ~iscell(ops)
    ops = {ops};
end
for i = 1:numel(active)
    op = ops{i};
    arg = op.arg{1};
    if ~isa(arg,'sdpvar') || numel(op.computes)~=1 || ...
            any(cellfun(@(a)isa(a,'sdpvar'),op.arg(2:end-1)))
        error('YALMIP:jacobian:UnsupportedOperator','Cannot differentiate %s symbolically.',op.fcn);
    end
    D = shadowjacobian(arg(:),x);
    if isnumeric(D) && ~nnz(D)
        continue
    end
    try
        [~,properties] = feval(op.fcn,'callback',op.var,op.arg{1:end-1});
        gradient = properties.derivative(arg);
        if numel(gradient)~=numel(arg)
            error('Expected one derivative per argument entry.');
        end
    catch err
        error('YALMIP:jacobian:UnsupportedOperator', ...
            'Cannot differentiate %s symbolically. %s',op.fcn,err.message);
    end
    J = J + partial(:,n+i)*(gradient(:).'*D);
end

function J = zeroJacobian(n,m)
if n<=1 || m<=1
    J = zeros(n,m);
else
    J = sparse(n,m);
end
