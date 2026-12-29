function z = quadratic_over_affine(p,t)
%QUADRATIC_OVER_AFFINE Elementwise quotient of a homogeneous PSD quadratic
% numerator and an affine denominator, with scalar expansion.

if isnumeric(p) && isnumeric(t)
    z = p./t;
    return
end
if ~isreal(p) || ~isreal(t) || (~isnumeric(t) && ~is(t,'linear'))
    error('YALMIP:quadratic_over_affine:InvalidInput','Expected a real quadratic numerator and a real affine denominator.');
end
if ~isscalar(p) && ~isscalar(t) && ~isequal(size(p),size(t))
    error('YALMIP:quadratic_over_affine:SizeMismatch','Expected equal sizes or a scalar operand.');
end

if numel(p)>1 || numel(t)>1
    if numel(p)>1
        dims = size(p);
    else
        dims = size(t);
    end
    terms = cell(prod(dims),1);
    for i = 1:numel(terms)
        terms{i} = quadratic_over_affine(p(min(i,numel(p))),t(min(i,numel(t))));
    end
    z = reshape(vertcat(terms{:}),dims);
    return
end

if isnumeric(p)
    if p<0
        error('YALMIP:quadratic_over_affine:Indefinite','The numerator must be nonnegative.');
    end
    q = sqrt(p);
else
    [Q,c,f,x,info] = quaddecomp(p);
    if info || nnz(c) || f~=0
        error('YALMIP:quadratic_over_affine:InvalidNumerator','Expected a homogeneous quadratic numerator.');
    end
    % Retain small positive modes and reject negative curvature. Singular
    % values alone cannot distinguish the two signs.
    [R,failed] = factorizeQuadratic(Q);
    if failed
        error('YALMIP:quadratic_over_affine:Indefinite','The quadratic numerator must be positive semidefinite.');
    end
    q = R*x;
end
% Solver callbacks substitute one symbolic argument at a time.
z = yalmip('define','quadratic_over_affine_expanded',[q;t]);
