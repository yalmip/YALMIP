function [F,h,ok] = logdetFallback(F,h,objective,expcones)
% A determinant root r satisfies log(det(P)) = size(P,1)*log(r).
% Build its graph separately for each block so different gains and
% different matrix sizes both contribute with the correct weights.
ok = false;
if isempty(h)
    h = 0;
end
gain = -objective.gain(:);
if ~isreal(gain) || any(~isfinite(gain) | gain<0)
    return
end
active = find(gain>0);
if isempty(active)
    ok = true;
    return
end
if ~expcones && ~isnumeric(h)
    % The geometric mean preserves the optimizer only when the entire
    % nonconstant objective is a weighted sum of log determinants.
    return
end
r = sdpvar(numel(active),1);
weight = gain(active);
for k = 1:numel(active)
    P = objective.P{active(k)};
    F = F + detset(r(k),P);
    weight(k) = weight(k)*size(P,1);
end
if expcones
    z = sdpvar(numel(active),1);
    F = F + expcone([z';ones(1,numel(active));r']);
    h = h-weight'*z;
else
    % Maximize the weighted geometric mean of the roots. Repeated
    % factors need only logarithmically many cones, not repeated LMIs.
    t = r(1);
    total = weight(1);
    for k = 2:numel(active)
        [t,G] = combineRoots(t,r(k),total,weight(k));
        if isempty(t)
            return
        end
        F = F + G;
        total = total+weight(k);
    end
    h = h-t;
end
ok = true;
end

function [t,F] = combineRoots(x,y,a,b)
% t^(m+n) <= x^m*y^n. Pad with t up to the next power of two,
% combining identical siblings without introducing extra variables.
t = [];
F = [];
ratio = min(a,b)/max(a,b);
if ~isfinite(ratio) || ratio<=0
    return
end
[m,n] = rat(ratio,eps(ratio));
if m<=0 || n<=0 || m+n>flintmax || abs(m/n-ratio)>eps(ratio)
    return
end
if a>b
    [m,n] = deal(n,m);
end
t = sdpvar(1);
count = [m;n;2^nextpow2(m+n)-m-n];
leaves = [x;y;t];
while sum(count)>2
    odd = find(mod(count,2));
    count = floor(count/2);
    keep = count>0;
    count = count(keep);
    paired = leaves(keep);
    if ~isempty(odd)
        z = sdpvar(numel(odd)/2,1);
        for j = 1:numel(z)
            F = [F,gmset(z(j),leaves(odd(2*j-1)),leaves(odd(2*j)))];
        end
        paired = [paired;z];
        count = [count;ones(numel(z),1)];
    end
    leaves = paired;
end
F = [F,gmset(t,leaves(1),leaves(2))];
end
