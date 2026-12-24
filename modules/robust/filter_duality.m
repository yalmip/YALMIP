function [F,feasible] = filter_duality(F_xw,Zmodel,x,w,ops)

% Creates robustified version of the uncertain set of linear inequalities
% s.t A(w)*x <= b(w) for all F(w) >= 0 where F(w) is a conic set, here
% given in YALMIP numerical format.
%
% Based on Robust Optimization - Methodology and Applications. A. Ben-Tal
% and A. Nemerovskii. Mathematical Programming (Series B), 92:453-480, 2002
% Note, there are some sign errors in the paper.
%
% The method introduces a large amount of new variables, equalities and
% inequalities. By turning on robust.reducedual, the equalities are
% eliminated, thus reducing the number of variables slightly

feasible = 1;

if length(F_xw) == 0
    F = [];
    return
end

X = sdpvar(F_xw);
[Qs,cs,fs,vars,nonquadratic] = vecquaddecomp(X,[x;w]);
if nonquadratic
    error('Constraints can be at most quadratic, with the linear term uncertain');
end
wind = ismember(getvariables(vars),getvariables(w));
xind = ~wind;
x = vars(xind);

if ops.verbose
    disp(' - Using duality to eliminate uncertainty');
end

% Explicit maximization over independent boxes is handled by filter_normball.
% For the remaining rows dualize only the coefficient of w. Everything
% independent of w, including the quadratic in x, stays in the primal row.
F = [];
simple_rows = [];
for i = 1:length(X)
    Q = Qs{i};
    c = cs{i};
    if nnz(Q(wind,wind))
        error('The constraints must be affine in the uncertainty.');
    end
    Bi = 2*Q(xind,wind);
    ci = c(wind);
    if ~nnz(Bi) && ~nnz(ci)
        simple_rows(end+1) = i;
    else
        offset = c(xind)'*x + fs{i};
        if nnz(Q(xind,xind))
            offset = offset + x'*Q(xind,xind)*x;
        end
        coefficient = Bi'*x + ci;

        lhs1 = 0;
        lhs2 = 0;
        top = 1;

        Flocal = [];

        if Zmodel.K.f > 0
            zeta = sdpvar(Zmodel.K.f,1);
            lhs1 = lhs1 + Zmodel.F_struc(top:top + Zmodel.K.f-1,2:end)'*zeta;
            lhs2 = lhs2 - Zmodel.F_struc(top:top + Zmodel.K.f-1,1)'*zeta;
            top = top + Zmodel.K.f;
        end

        if Zmodel.K.l > 0
            zeta = sdpvar(Zmodel.K.l,1);
            Flocal = Flocal + (zeta >= 0);
            lhs1 = lhs1 + Zmodel.F_struc(top:top + Zmodel.K.l-1,2:end)'*zeta;
            lhs2 = lhs2 - Zmodel.F_struc(top:top + Zmodel.K.l-1,1)'*zeta;
            top = top + Zmodel.K.l;
        end

        if any(Zmodel.K.q)
            if all(Zmodel.K.q == Zmodel.K.q(1)) && Zmodel.K.q(1)>2
                % Complete vectorization possible
                zeta = sdpvar(Zmodel.K.q(1),length(Zmodel.K.q),'full');
                Flocal = Flocal + cone(zeta);
                lhs1 = lhs1 + Zmodel.F_struc(top:top + sum(Zmodel.K.q)-1,2:end)'*zeta(:);
                lhs2 = lhs2 - Zmodel.F_struc(top:top + sum(Zmodel.K.q)-1,1)'*zeta(:);
                top = top + sum(Zmodel.K.q);
            else
                for j = 1:length(Zmodel.K.q)
                    zeta = sdpvar(Zmodel.K.q(j),1);
                    if length(zeta)>2
                        Flocal = Flocal + (cone(zeta));
                    else
                        Flocal = Flocal + (zeta(2) <= zeta(1)) + (-zeta(2) <= zeta(1));
                    end
                    lhs1 = lhs1 + Zmodel.F_struc(top:top + Zmodel.K.q(j)-1,2:end)'*zeta(:);
                    lhs2 = lhs2 - Zmodel.F_struc(top:top + Zmodel.K.q(j)-1,1)'*zeta(:);
                    top = top + Zmodel.K.q(j);
                end
            end
        end

        if Zmodel.K.e
            % (a,b,c) is in the dual exponential cone precisely when
            % (-b,-a,e*c) is in the primal cone, including the closed face.
            zeta = sdpvar(3,Zmodel.K.e,'full');
            Flocal = Flocal + expcone([-zeta(2,:);-zeta(1,:);exp(1)*zeta(3,:)]);
            rows = top:top+numel(zeta)-1;
            lhs1 = lhs1 + Zmodel.F_struc(rows,2:end)'*zeta(:);
            lhs2 = lhs2 - Zmodel.F_struc(rows,1)'*zeta(:);
            top = top + numel(zeta);
        end
        if any(Zmodel.K.p)
            for j = 1:numel(Zmodel.K.p)
                % The last row holds the exponent, not a dual coordinate.
                rows = top:top+Zmodel.K.p(j)-2;
                a = full(Zmodel.F_struc(rows(end)+1,1));
                zeta = sdpvar(numel(rows),1);
                Flocal = Flocal + pcone(zeta(1)/a,zeta(2)/(1-a),zeta(3:end),a);
                lhs1 = lhs1 + Zmodel.F_struc(rows,2:end)'*zeta;
                lhs2 = lhs2 - Zmodel.F_struc(rows,1)'*zeta;
                top = top + Zmodel.K.p(j);
            end
        end
        if Zmodel.K.s(1) > 0
            for j = 1:length(Zmodel.K.s)
                zeta = sdpvar(Zmodel.K.s(j));
                Flocal = Flocal + (zeta >= 0);
                lhs1 = lhs1 + Zmodel.F_struc(top:top + Zmodel.K.s(j)^2-1,2:end)'*zeta(:);
                lhs2 = lhs2 - Zmodel.F_struc(top:top + Zmodel.K.s(j)^2-1,1)'*zeta(:);
                top = top + Zmodel.K.s(j)^2;
            end
        end

        if ops.robust.reducedual
            Ablhs = getbase(lhs1);
            blhs = Ablhs(:,1);
            Alhs = Ablhs(:,2:end);
            Anull = null(full(Alhs));
        end
        % Backslash only gives a solution for every right-hand side at
        % full row rank. Otherwise keep the range conditions explicitly.
        if ops.robust.reducedual && size(Alhs,2)-size(Anull,2)==size(Alhs,1)
            zeta2 = Alhs\(coefficient-blhs);
            if ~isempty(Anull)
                zeta2 = zeta2 + Anull*sdpvar(size(Anull,2),1);
            end
            lhs2 = replace(lhs2,recover(depends(lhs1)),zeta2);
            Flocal = replace(Flocal,recover(depends(lhs1)),zeta2);
        else
            Flocal = [Flocal,lhs1 == coefficient];
        end
        % A support value can only be precomputed if it is independent of x.
        if ops.robust.reducesemiexplicit && ~nnz(Bi)
            sol = solvesdp(Flocal,-lhs2,ops);
            if sol.problem == 0
                lhs2 = value(lhs2);
                Flocal = [];
            end
        end
        F = [F,Flocal,lhs2 >= -offset];
    end
end
if ~isempty(simple_rows)
    F = [F,X(simple_rows)>=0];
end












