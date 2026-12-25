function quadcon = appendGurobiQuadratics(quadcon,rows,monomials,factors,linear,n)
% Construct each quadratic from its nonzero monomials. Both converters
% use the same coefficient convention, but only the nonlinear converter
% keeps the monomial columns in the solver's variable vector.
for block = 1:2
    if block==1
        F = rows.eq;
        sense = '=';
    else
        F = rows.ineq;
        sense = '<';
    end
    if isempty(F)
        continue
    end
    D = F(:,1+monomials).';
    if isempty(linear)
        L = F(:,2:end).';
        L(monomials,:) = 0;
    else
        L = F(:,1+linear).';
    end
    if size(L,1)<n
        L(n,end) = 0;
    end
    for i = 1:size(F,1)
        [k,~,v] = find(D(:,i));
        Q = sparse(factors(k,1),factors(k,2),-v,n,n);
        quadcon(end+1).Qc = (Q+Q.')/2;
        quadcon(end).q = -L(:,i);
        quadcon(end).rhs = F(i,1);
        quadcon(end).sense = sense;
    end
end
