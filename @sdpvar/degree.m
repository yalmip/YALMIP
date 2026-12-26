function deg=degree(p,y,flag,vector)
%DEGREE Polynomial degree
%
% DEG = DEGREE(p,x,flag,vector)
%
% p      : SDPVAR object.
% x      : Degree w.r.t linear SDPVAR objects, in column-major order.
%          Omit x or use [] to compute total degree.
% flag   : 'max', 'min'. Default 'max'
% vector : If vector = 1, returns degree of each element in p
%
% Examples
% x1 = sdpvar(1,1);x2 = sdpvar(1,1);
% p = [x1;x1*x2+x2^2];
%
% degree(p) returns 2
%
% degree(p,x1) returns 1
%
% degree(p,[x1 x2]) returns [1 2]
%
% degree(p,[x1 x2],[],1) returns [1 0;1 2]
%
% degree(p,[],1) returns [1;2]

if nargin < 4
    vector = 0;
end
if nargin == 3 && isnumeric(flag) && isscalar(flag)
    % Older syntax degree(p,y,vector).
    vector = flag;
    flag = 'max';
end
if nargin < 3 || isempty(flag)
    flag = 'max';
end
switch flag
    case 'max'
        reduce = @max;
    case 'min'
        reduce = @min;
    otherwise
        error('YALMIP:degree:InvalidFlag','Expected ''max'' or ''min''.');
end

total = nargin<2 || isempty(y);
if isnumeric(p)
    deg = 0;
    if ~total
        deg = zeros(1,numel(y));
    end
    if vector
        deg = repmat(deg,numel(p),1);
    end
    return
end

% Sum the powers of each monomial before taking extrema. The largest
% exponents of different variables can come from different terms.
constant = nnz(p.basis(:,1))>0;
if total
    [mt,types] = yalmip('monomtable');
    if any(types(p.lmi_variables))
        powers = sum(mt(p.lmi_variables,:),2);
    else
        powers = ones(numel(p.lmi_variables),1);
    end
    if constant
        powers = [0;powers];
    end
else
    powers = exponents(p,y);
end
if ~vector
    deg = full(reduce(powers,[],1));
    return
end

% Each row of powers corresponds to a column of the coefficient basis.
if size(powers,2)==1
    % Group the active monomials by element, including the constant
    % column when present. A zero element has degree zero.
    [row,term] = find(p.basis(:,2-constant:end));
    deg = accumarray(row(:),full(powers(term(:))),[numel(p) 1],reduce,0);
    return
end
B = p.basis(:,2-constant:end).';
deg = zeros(numel(p),size(powers,2));
for i = 1:numel(p)
    active = find(B(:,i));
    if ~isempty(active)
        deg(i,:) = full(reduce(powers(active,:),[],1));
    end
end
