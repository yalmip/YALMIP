function [F_xw,F_polya] = filter_polya(F_xw,w,N,simplexSum)

if nargin < 4
    simplexSum = 1;
end
F_polya = [];
Fvars = getvariables(F_xw);
wvars = getvariables(w);
mt = yalmip('monomtable');
if ~isscalar(N) || ~isfinite(N) || N<0 || N~=ceil(N)
    error('The power in robust.polya must be a non-negative integer');
end
F_new = [];
if any(sum(mt(Fvars,wvars),2)>1)
    removeF = zeros(length(F_xw),1);
    for i = 1:length(F_xw)
        Fi = sdpvar(F_xw(i));
        if length(Fi)>1 && is(Fi,'symmetric')
            C = polyaCoefficients(Fi,w,N,simplexSum);
            for k = 1:size(C,1)
                Q = reshape(C(k,:),size(Fi));
                if isa(Q,'sdpvar')
                    F_new = F_new + (Q >= 0);
                elseif any(eig(full(Q))<0)
                    error('Trivially infeasible. A constant Polya coefficient matrix is not positive semidefinite.')
                end
            end
            removeF(i) = 1;
        else
            Fi = Fi(:);
            removeFi = zeros(length(Fi),1);
            if ~isempty(intersect(depends(Fi),wvars))
                for k = 1:length(Fi)
                    if any(sum(mt(getvariables(Fi(k)),wvars),2)>=1)
                        ci = polyaCoefficients(Fi(k),w,N,simplexSum);
                        if isa(ci,'sdpvar')
                            F_polya = F_polya + (ci >= 0);
                        elseif any(ci < 0)
                            error('Trivially infeasible. There are negative constant coefficients in the Polya relaxation.')
                        end
                        removeFi(k) = 1;
                    end
                end
            end
            if all(removeFi)
                % all elements removed, so we can remove the whole
                % constraint
                removeF(i) = 1;
            else
                % Keep some of the elements
                F_xw(i) = (Fi(find(~removeFi)) >= 0);
            end
        end
    end
    F_xw(find(removeF)) = [];
end
F_polya = F_polya + F_new;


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
