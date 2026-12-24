function [F_xw,F_polya] = filter_polya(F_xw,w,N,simplexSum,allw)

if nargin < 4
    simplexSum = 1;
end
if nargin < 5
    allw = w;
end
F_polya = [];
wvars = getvariables(w);
allvars = getvariables(allw);
mt = yalmip('monomtable');
if ~isscalar(N) || (~isnan(N) && (~isfinite(N) || N<0 || N~=ceil(N)))
    error('The power in robust.polya must be a non-negative integer');
end

% Only a polynomial identity needs coefficient matching. For inequalities
% the Polya relaxation is optional. Leave affine inequalities and other cones
% intact for the exact filters, even if a different block is polynomial.
removeF = false(length(F_xw),1);
for i = 1:length(F_xw)
    block = F_xw(i);
    equality = is(block,'equality');
    if ~equality && ~(is(block,'sdp') || is(block,'elementwise'))
        continue
    end
    vars = getvariables(block);
    degrees = sum(mt(vars,wvars),2);
    if ~any(degrees) || (~equality && isnan(N) && any(degrees>1))
        continue
    end
    order = N;
    if ~equality && ~any(degrees>1)
        % Products across independent groups are affine in this simplex
        % alone. Its vertex conditions are exact, with no elevation.
        if ~any(sum(mt(vars(degrees>0),allvars),2)>1)
            continue
        end
        order = 0;
    end
    Fi = sdpvar(block);
    if equality
        % A homogeneous polynomial vanishing on a positive simplex
        % vanishes on the whole positive orthant. No elevation is needed.
        for k = 1:numel(Fi)
            ci = polyaCoefficients(Fi(k),w,0,simplexSum);
            B = getbase(ci);
            constant = ~any(B(:,2:end),2);
            if any(B(constant,1))
                % Keep an explicit contradiction for the solver.
                z = sdpvar(1);
                F_polya = F_polya + ([z;-z-1]>=0);
                break
            elseif any(~constant)
                scale = full(max(abs(B(~constant,:)),[],2));
                F_polya = F_polya + (ci(~constant)./scale==0);
            end
        end
    elseif is(block,'sdp')
        C = polyaCoefficients(Fi,w,order,simplexSum);
        for k = 1:size(C,1)
            Q = reshape(C(k,:),size(Fi));
            if isa(Q,'sdpvar')
                F_polya = F_polya + (Q >= 0);
            elseif any(eig(full(Q))<0)
                error('Trivially infeasible. A constant Polya coefficient matrix is not positive semidefinite.')
            end
        end
    else
        for k = 1:numel(Fi)
            ci = polyaCoefficients(Fi(k),w,order,simplexSum);
            if isa(ci,'sdpvar')
                F_polya = F_polya + (ci >= 0);
            elseif any(ci < 0)
                error('Trivially infeasible. There are negative constant coefficients in the Polya relaxation.')
            end
        end
    end
    removeF(i) = true;
end
if any(removeF)
    F_xw(find(removeF)) = [];
end


function C = polyaCoefficients(p,w,N,simplexSum)
% Collect the coefficients of each matrix entry in column-major order.
% Each row of v is a single monomial in w, possibly the constant 1.
coeff = cell(numel(p),1);
monom = cell(numel(p),1);
for i = 1:numel(p)
    [coeff{i},monom{i}] = coefficients(p(i),w);
end
v = vertcat(monom{:});
c = vertcat(coeff{:});
if numel(p)>1
    entry = repelem((1:numel(p))',cellfun(@numel,coeff));
    c = sparse(1:numel(c),entry,c,numel(c),numel(p));
end

% On the unit simplex a degree-d term in p(simplexSum*w) acquires
% a factor simplexSum^d before homogenization to the common degree.
mt = yalmip('monomtable');
degrees = getbase(v)*[0;sum(mt(getvariables(v),:),2)];
maxDegree = max(degrees);
s = sum(w);
for d = unique(full(degrees(:)))'
    k = find(degrees==d);
    v(k) = v(k)*(simplexSum^d * s^(maxDegree-d));
end

% The basis of the stacked monomials aligns equal powers across all
% entries, including zeros and terms missing from part of the matrix.
B = getbase(v*s^N);
B = B(:,any(B,1));
C = B.'*c;
