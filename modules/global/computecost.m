function cost = computecost(f,c,Q,x,p)

if isempty(f)
    f = 0;
end
% Keep the quadratic contribution in the same sum as the constant and
% linear terms so cancellation cannot discard the objective offset.
q = x'*Q*x;
if q~=0
    cost = linearObjectiveValue(f,[c;1],[x;q]);
else
    cost = linearObjectiveValue(f,c,x);
end
if nargin>4 && ~isequal(p.K.m,0)
    top = size(p.F_struc,1)-sum(p.K.m.^2)+1;
    for i = 1:length(p.K.m)
        X = p.F_struc(top:top + p.K.m(i)^2-1,:)*[1;x];
        X = reshape(X,p.K.m(i),p.K.m(i));
        cost = cost + p.K.maxdetgain(i)*sum(real(log(real(eig(X)))));
        top = top + p.K.m(i)^2;
    end
end
