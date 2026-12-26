function [F,M,m] = max_integer_model(X,t,M,m)

if size(X,2)~=1
    X = X(:);
end
if nargin < 3
    [M,m,infbound] = derivebounds(X);
else
    M = M(:);
    m = m(:);
    infbound = false;
end

if ~infbound && all(M==m)
    F = [t == max(M)];
    return
end

n = numel(X);
if n==1
    F = (t==X);
elseif n==2
    % A single binary chooses the larger entry. When entry i is not
    % selected, t-X(i) is bounded by the other upper bound minus m(i).
    gap = flipud(M)-m;
    B = getbase(X);
    if nnz(B(:,2:end))>size(B,2)-1 && all(ismember(getvariables(X),yalmip('binvariables')))
        % Shared binary terms can cancel. Bound the difference itself
        % over the binary box before applying the individual bounds.
        delta = B(2,:)-B(1,:);
        gap = min(gap,[delta(1)+sum(max(delta(2:end),0)); ...
                      -delta(1)-sum(min(delta(2:end),0))]);
    end
    b = binvar(1);
    F = [t>=X, t<=X+gap.*[b;1-b]];
elseif infbound
    % Missing bounds are replaced by estimates in derivebounds. Use them
    % only for differences, never as absolute bounds on the selected value.
    d = binvar(n,1);
    F = [sum(d)==1, t>=X, t<=X+(max(M)-m).*(1-d)];
else
    % Only the selected entry can contribute to t. Its contribution is
    % at most X(i), while t dominates every entry. Both upper bounds also
    % apply to fractional selectors and keep the formulation linear in n.
    d = binvar(n,1);
    v = sdpvar(n,1);
    F = [sum(d)==1, t>=X, t==sum(v), ...
         max(m)*d<=v<=M.*d, v<=X-m.*(1-d)];
end
