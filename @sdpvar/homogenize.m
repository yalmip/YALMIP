function p_homo = homogenize(p,y)
%HOMOGENIZE Homogenize polynomial
%
% f = homogenize(p,t)
% t must be a scalar homogeneous polynomial of positive degree. Each
% monomial's degree deficit must be divisible by the degree of t.

[mt,types] = yalmip('monomtable');
if ~isa(y,'sdpvar') || numel(y)~=1 || nnz(y.basis(:,1)) || ...
        isempty(y.lmi_variables) || any(types(y.lmi_variables)==4)
    error('YALMIP:homogenize:InvalidHomogenizer','Expected a scalar homogeneous polynomial of positive degree.');
end
ypowers = mt(y.lmi_variables,:);
yd = full(sum(ypowers,2));
if yd(1)<=0 || any(yd~=yd(1)) || any(any(ypowers(:,yalmip('extvariables'))))
    error('YALMIP:homogenize:InvalidHomogenizer','Expected a scalar homogeneous polynomial of positive degree.');
end
if isnumeric(p)
    p_homo = p;
    return
end

% Align the exponent rows with the active columns of the basis.
constant = nnz(p.basis(:,1))>0;
powers = mt(p.lmi_variables,:);
if constant
    powers = [sparse(1,size(mt,2));powers];
end
d = full(sum(powers,2));
order = (max(d)-d)/yd(1);
if any(order~=fix(order))
    error('YALMIP:homogenize:InvalidDegree','Each degree deficit must be divisible by the degree of the homogenizer.');
end
if ~any(order)
    p_homo = p;
    return
end
if numel(yd)==1
    % A monomial homogenizer only shifts exponents. Recover all terms in
    % one pass, including coincident monomials if y occurs in p.
    powers = powers + sparse(order)*ypowers;
    vars = find(any(powers,1));
    terms = recovermonoms(powers(:,vars),recover(vars));
    coeff = p.basis(:,2-constant:end);
    scale = full(y.basis(1,2));
    if scale~=1
        coeff = coeff*spdiags(scale.^order,0,numel(order),numel(order));
    end
    p_homo = reshape(coeff*terms,p.dim);
else
    % For a sum of monomials, multiply each homogeneous component once.
    p_homo = 0;
    for k = unique(order).'
        part = p;
        part.basis(:,find(order~=k)+1-constant) = 0;
        part.conicinfo = [0 0];
        p_homo = p_homo + clean(part)*y^k;
    end
end
