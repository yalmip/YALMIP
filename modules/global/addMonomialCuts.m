function p = addMonomialCuts(p)

monomials = find(p.originalModel.variabletype==3);
if isempty(monomials)
    return
end
p_cut = emptyNumericalModel;
for i = monomials(:)'
    [~,j,n] = find(p.originalModel.monomtable(i,:));
    if numel(j)~=1 || n < 3 || n~=fix(n)
        continue
    end
    L = p.lb(j);
    U = p.ub(j);
    if ~isfinite(L) || ~isfinite(U) || L>=U
        continue
    end
    fL = L^n;
    fU = U^n;
    if ~isfinite(fL) || ~isfinite(fU)
        continue
    end
    if ~even(n) && L<0 && U>0
        % Reflect the lower support in the origin for the upper support.
        t = contactRatio(n);
        [s1,b1] = oddSupport(L,U,n,t,fL,fU);
        [s2,b2] = oddSupport(-U,-L,n,t,-fU,-fL);
        Ax = [s1;-s2];
        Ay = [-1;1];
        b = [b1;b2];
        keep = isfinite(Ax) & isfinite(b);
        Ax = Ax(keep);
        Ay = Ay(keep);
        b = b(keep);
    else
        % Interior tangent parallel to the chord. Clip against endpoint
        % cancellation when the interval is very narrow.
        slope = (fU-fL)/(U-L);
        M = sign(slope)*(abs(slope)/n)^(1/(n-1));
        direction = 1;
        if ~even(n) && U<=0
            M = -M;
            direction = -1;
        end
        M = min(U,max(L,M));
        [Ax,Ay,b] = convexhullScalar(direction,L,M,U,fL,M^n,fU, ...
            n*L^(n-1),n*M^(n-1),n*U^(n-1));
    end
    if ~isempty(b)
        rows = p_cut.K.l+(1:numel(b));
        p_cut.F_struc(rows,[1 1+j 1+i]) = [b -Ax -Ay];
        p_cut.K.l = p_cut.K.l+numel(b);
    end
end
p = mergeNumericalModels(p,p_cut);

function t = contactRatio(n)
% For x^n the contact point is -L*t, where 0 < t < 1 and
% t^(n-1)*(n+(n-1)*t) = 1. Newton on the logarithm avoids a polynomial
% root solve with coefficients ranging from 1 to |L|^n.
t = (2*n-1)^(-1/(n-1));
for k = 1:5
    a = n+(n-1)*t;
    t = t-(log(t)+log(a)/(n-1))/(1/t+1/a);
end

function [s,b] = oddSupport(L,U,n,t,fL,fU)
% Choose the chord when the contact point lies outside this interval.
if -L*t >= U
    s = (fU-fL)/(U-L);
else
    s = n*(-L*t)^(n-1);
end
% For the rounded slope s, maximize s*x-x^n over both endpoints
% and the positive stationary point. The negative one is a minimum.
b = max(s*L-fL,s*U-fU);
r = (s/n)^(1/(n-1));
if r <= U
    b = max(b,(1-1/n)*s*r);
end
b = b + 16*eps(max([abs(b) abs(s*L) abs(fL)]));
