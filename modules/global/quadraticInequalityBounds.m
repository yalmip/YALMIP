function [lb,ub] = quadraticInequalityBounds(a,b,c,lb,ub)
% Intersect a box with a*x^2 + b*x + c <= 0, componentwise.
% Skip uncertain discriminants and overflow rather than discard a branch.
bb = b.^2;
ac = 4*a.*c;
disc = bb-ac;
scale = bb+abs(ac);
ok = isfinite(scale) & disc>32*eps*scale & ...
    (bb>=realmin | b==0) & (abs(ac)>=realmin | c==0);
i = find(ok);
if isempty(i)
    return
end
% Form the root of larger magnitude using like-signed terms, then
% recover the small root from their product. A direct subtraction
% loses that root completely when |b| is large compared to sqrt(|a*c|).
s = sqrt(disc(i));
negative = b(i)<0;
s(negative) = -s(negative);
q = -(b(i)+s)/2;
r = q./a(i);
t = c(i)./q;
left = min(r,t);
right = max(r,t);
% Include roundoff in the discriminant and root arithmetic. Expand a
% feasible interval, or shrink the open gap between exterior branches.
pad = (16*eps + 8*eps*(scale(i)./disc(i))).*sign(a(i));
left = left - pad.*abs(left) - sign(a(i))*eps(0);
right = right + pad.*abs(right) + sign(a(i))*eps(0);
valid = isfinite(left) & isfinite(right) & left<right;
inside = valid & a(i)>0;
outside = valid & a(i)<0;
lo = outside & lb(i)>left;
hi = outside & ub(i)<right;
lb(i(inside)) = max(lb(i(inside)),left(inside));
ub(i(inside)) = min(ub(i(inside)),right(inside));
lb(i(lo)) = max(lb(i(lo)),right(lo));
ub(i(hi)) = min(ub(i(hi)),left(hi));
