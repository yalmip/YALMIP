function [Fconv,no_changed,infeasible,Forigquad] = convertquadratics(F)
%CONVERTQUADRATICS Internal function to extract quadratic constraints

% ******************************
% LINEAR?
% ******************************

infeasible = 0;
Fconv = F;
no_changed = 0;
Forigquad = [];

if islinear(F)
    return
end

[monomtable,variabletype] = yalmip('monomtable');

if any(variabletype == 4)
    if issignomial(F)
        return
    end
end

Fconv = lmi;
no_changed = 0;
i_changed = [];
% Make sure bounds a pre-processed, in case we look for rotated cone which
% requires us to know lower bounds
nv = yalmip('nvars');
LU = yalmip('getbounds',1:nv);
LUhere = getbounds(F,[],LU);
for i = 1:1:length(F)
    if max(variabletype(getvariables(F(i)))) <= 1
        % Definitely no quadratic to model as all variables are bilinear at
        % most
        Fconv = Fconv + F(i);
    elseif is(F(i),'element-wise') & ~is(F(i),'linear') & ~is(F(i),'signomial')
        % f-c'*x-x'*Q*x>0
        fi = sdpvar(F(i));fi = fi(:);
        %[Qs,cs,fs,x,info] = vecquaddecomp(fi);
        for j = 1:length(fi)
            fij = fi(j);
            if isa(fij,'double')
                if fij < 0
                    infeasible = 1;
                    warning('The problem is trivially infeasible. You have a term POSITIVE NUMBER < 0.');
                    return
                end
            end
            % Q = Qs{j};c = cs{j};f = fs{j};
            if max(variabletype(getvariables(fij))) <= 1
                % There are at most bilinear terms, so it cannot be convex
                info = 1;
            else
                [Q,c,f,x,info] = quaddecomp(fij);
            end
            if info==0
                if nnz(Q)==0
                    % Oh, linear,...
                    Fconv = Fconv + (fi(j)>=0);
                else
                    % Yes, quadratic, but convex?
                    % Change sign definitions
                    Q = -Q;
                    c = -c;
                    f = -f;
                    % Semi-definite case when only part of x in Q
                    % Occurs, e.g, in constraints like y'*Q*y < t
                    used = any(Q,1);
                    Qred = Q(used,used);
                    xred = x(used);
                    [R,p] = factorizeQuadratic(Qred);
                    G = [];
                    if ~p
                        % Write x'*Q*x <= d as a second order cone.
                        d = -c'*x-f;
                        if isa(d,'double')
                            if d<0
                                infeasible = 1;
                                return
                            end
                            G = cone(R*xred,sqrt(d));
                        else
                            G = cone([R*xred;.5*(1-d)],.5*(1+d));
                        end
                    elseif ~nnz(c(~used))
                        G = specialCone(Qred,c(used),f,xred,LUhere);
                    end
                    if isempty(G)
                        Fconv = Fconv + lmi(fi(j));
                    else
                        Fconv = Fconv + G;
                        no_changed = no_changed + 1;
                        i_changed = [i_changed i];
                    end
                end
            else
                Fconv = Fconv + lmi(fi(j));
            end
        end
    else
        Fconv = Fconv + F(i);
    end
end
if ~isempty(i_changed)
    Forigquad = F(i_changed);
else
    Fconv = F;
end

function G = specialCone(Q,c,f,x,LU)
% Recognize a squared norm bounded by either a scaled square or a
% product. The signs of the right-hand variables must be known.
G = [];
diagonal = full(diag(Q));
rhs = find(diagonal==0);
if isempty(rhs)
    rhs = find(diagonal<0);
    if length(rhs)~=1
        return
    end
elseif length(rhs)~=2 || Q(rhs(1),rhs(2))>=0
    return
end
lhs = find(diagonal>0);
if isempty(lhs) || length(lhs)+length(rhs)~=length(diagonal) || ...
        nnz(Q(lhs,rhs)) || nnz(c(rhs)) || f<0
    return
end
z = x(rhs);
bounds = LU(getvariables(z),:);
if all(bounds(:,2)<=0)
    z = -z;
elseif ~all(bounds(:,1)>=0)
    return
end

% Complete the square only if B'*d = c/2 in every coordinate, including
% those dependent on other columns. A least squares fit alone could lose
% a linear term in a null direction.
if f==0 && nnz(c(lhs))
    return
end
A = Q(lhs,lhs);
[B,p,cols] = factorizeQuadratic(A);
if p
    return
end
u = B*x(lhs);
if nnz(c(lhs))
    b = c(lhs)/2;
    n = length(cols);
    D = spdiags(1./sqrt(diagonal(lhs(cols))),0,n,n);
    U = B(:,cols)*D;
    d = U'\(D*b(cols));
    residual = B'*d-b;
    tol = 16*n*eps;
    linearScale = abs(B')*abs(d);
    if n<length(lhs)
        % Account for the solve that produced dependent columns without
        % letting a large shift in one block hide an error in another.
        linearScale = linearScale + abs(A(:,cols))*abs(D*(U\d));
    end
    if any(~isfinite(residual)) || any(~isfinite(linearScale)) || ...
            any(abs(residual)>tol*(linearScale+abs(b)))
        return
    end
    shift = d'*d;
    if ~isfinite(shift) || f-shift < -tol*max(f,shift)
        return
    end
    f = f-shift;
    u = u+d;
end
if f>0
    u = [u;sqrt(f)];
end
if length(rhs)==1
    G = cone(u,sqrt(-diagonal(rhs))*z);
else
    G = rcone(u,-Q(rhs(1),rhs(2))*z(1),z(2));
end
