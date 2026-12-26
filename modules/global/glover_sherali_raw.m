function [L,U,infeasible] = glover_sherali_raw(a,a0,u,d)

n = length(a);
L_ = -inf(n,1);
U_ = inf(n,1);
infeasible = 0;
% Relax the threshold before summing or complementing the row. A rounded
% partial sum must not force a binary at the feasibility boundary.
scale = full(max(abs(a0),sum(abs(a))));
if ~isfinite(scale)
    L = L_;
    U = U_;
    return
end
a0 = a0 - (n+4)*eps(scale);
if n==1
    % After fixing other columns there may be no useful cardinality
    % bound left, but the row alone can still force this last binary.
    if nargin<4
        d = 0;
    end
    x = [0;1];
    x = x(x>=d & x<=u & a*x>=a0);
    infeasible = isempty(x);
    if isscalar(x)
        L = x;
        U = x;
    else
        L = L_;
        U = U_;
    end
    return
end
if u>=n || a0<=0 || all(a<=0)
    % For y=1-x, -a*y >= a0-sum(a) and sum(y) <= n-d.
    if nargin >= 4 && d > 0
        [L_,U_,infeasible] = glover_sherali_raw(-a,-sum(a)+a0,length(a)-d);
        L = 1-U_;
        U = 1-L_;
        return
    end
    L = L_;
    U = U_;
    return
end

% Map to sorted
[a_, loc] = sort(a,'descend');
if sum(max(a_(1:u),0)) < a0
    infeasible = 1;
    L = L_;
    U = U_;
    return
end

if any(a<0)
    last = find(cumsum(a_) >= a0,1,'last');
    if ~isempty(last)
        u = min(u,last);
    end
end

% From here, we only work with binary and in sorted order.
SN_u_plus_1 = sum(max(0,a_(1:u+1)));
SN_u_minus_1 = sum(max(0,a_(1:u-1)));

fixed_at_one = find(a_ > SN_u_plus_1-a0);
if ~isempty(fixed_at_one)
    L_(fixed_at_one) = 1;
    U_(fixed_at_one) = 1;
end

jhat = u+1:n;
fixed_at_zero = jhat(a_(jhat) < a0-SN_u_minus_1);
if ~isempty(fixed_at_zero)
    U_(fixed_at_zero) = 0;
    L_(fixed_at_zero) = 0;
end

% if all(a>0) && u == d
%     % Special case which can be exploited further
%     % We must set u variables true
%     SN_u_minus_1 = sum(a_(1:u-1));
%     a_ + SN_u_minus_1 
% end

L = -inf(n,1);
U = inf(n,1);
L(loc) = L_;
U(loc) = U_;
