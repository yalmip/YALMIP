function [res,X,detailed] = constraint_residuals(p,x)
res= [];
X = [];
detailed.f = [];
detailed.l = [];
detailed.q = [];
detailed.e = [];
detailed.p = [];
detailed.s = [];
detailed.b = [];
if ~isempty(p.F_struc)
    r = constraintRowValues(p.F_struc,x);
end
if any(p.K.f)
    detailed.f = -abs(r(1:p.K.f));
    res = detailed.f;
end
if any(p.K.l)
    top = startofLPCone(p.K);
    detailed.l = r(top:top+p.K.l-1);
    res = [res;detailed.l];
end
if any(p.K.q)
    top = startofSOCPCone(p.K);
    for i = 1:length(p.K.q)
        zi = r(top:top + p.K.q(i)-1);top = top + p.K.q(i);
        detailed.q = [detailed.q;zi(1)-norm(zi(2:end))];
    end
    res = [res;detailed.q];
end
if any(p.K.e)
    top = startofEXPCone(p.K);
    for i = 1:p.K.e
        zi = r(top:top + 2);top = top + 3;
        if any(~isfinite(zi))
            slack = -inf;
        elseif zi(2)<=0
            % At y=0 the closed cone requires x<=0 and z>=0.
            slack = min([-zi(1);zi(2);zi(3)]);
        else
            slack = zi(3)-scaledExponential(zi(2),zi(1)/zi(2));
        end
        detailed.e = [detailed.e;slack];
    end
    res = [res;detailed.e];
end
if any(p.K.p)
    top = startofPOWCone(p.K);
    for i = 1:length(p.K.p)
        zi = r(top:top + p.K.p(i)-1);top = top + p.K.p(i);
        a = zi(end);
        if any(~isfinite(zi))
            slack = -inf;
        else
            radius = powerConeRadius(max(0,zi(1)),max(0,zi(2)),a);
            slack = min([zi(1:2);radius-norm(zi(3:end-1))]);
        end
        detailed.p = [detailed.p;slack];
    end
    res = [res;detailed.p];
end
if any(p.K.s)
    top = startofSDPCone(p.K);
    for i = 1:length(p.K.s)
        n = p.K.s(i);
        X{i} = r(top:top+n^2-1);top = top+n^2;
        X{i} = reshape(X{i},n,n);
        detailed.s = [detailed.s;min(real(eig(X{i})))];
    end
    res = [res;detailed.s];
end
detailed.b = min([p.ub-x;x-p.lb]);
res = [res;detailed.b];

function r = powerConeRadius(x,y,a)
% Two independently rounded powers can put an exact boundary point
% outside the cone. Keep the axes and equal-coordinate identity exact.
if x==y || a==1
    r = x;
elseif a==0
    r = y;
elseif x==0 || y==0
    r = 0;
elseif a==.5
    % Take one square root, without overflowing or underflowing x*y.
    [fx,ex] = log2(full(x));
    [fy,ey] = log2(full(y));
    e = ex+ey;
    r = pow2(sqrt(fx*fy*2^mod(e,2)),floor(e/2));
else
    % Form the two powers directly. Taking x/y can lose a boundary
    % point even when both individual powers are exactly representable.
    r = x^a*y^(1-a);
    r = min(max(x,y),max(min(x,y),r));
end
