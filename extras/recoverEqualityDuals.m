function dual = recoverEqualityDuals(F,K,c,Q,x,remaining)
% Recover eliminated multipliers from stationarity in the original basis.
% F(:,2:end)'*dual = c + (Q+Q')*x for the objective c'*x + x'*Q*x.
dual = [];
remaining = remaining(:);
if size(x,2)~=1 || numel(remaining)~=size(F,1)-K.f-nnz(K.p)
    return
end
rhs = c;
if nnz(Q)
    rhs = rhs+(Q+Q')*x;
end
if ~isempty(remaining)
    rows = (K.f+1:size(F,1))';
    if any(K.p)
        % The last row of each power cone stores its exponent.
        rows(K.l+sum(K.q)+sum(K.r)+3*K.e+cumsum(K.p)) = [];
    end
    rhs = rhs-F(rows,2:end)'*remaining;
end
A = F(1:K.f,2:end)';
scale = full(max(abs(A),[],1))';
scale(scale==0) = 1;
A = A*spdiags(1./scale,0,K.f,K.f);
% Match the variable scaling in solveequalities. A small coefficient
% can be the only pivot for an independent stationarity equation.
rowScale = full(max(abs(A),[],2));
rowScale(rowScale==0) = 1;
if any(rowScale<sqrt(eps))
    D = spdiags(1./rowScale,0,size(A,1),size(A,1));
    lambda = solveMultipliers(D*A,D*rhs);
    % A tiny row can also belong to a free variable. Scaling it can
    % amplify solver residuals in the remaining multipliers. Compare
    % both fits in the original coordinates if stationarity is lost.
    err = stationarityError(A,rhs,lambda);
    if ~isfinite(err) || err>1e-10
        unscaled = solveMultipliers(A,rhs);
        if ~isfinite(err) || stationarityError(A,rhs,unscaled)<err
            lambda = unscaled;
        end
    end
else
    lambda = solveMultipliers(A,rhs);
end
dual = [lambda./scale;remaining];

function err = stationarityError(A,rhs,lambda)
err = max(abs(A*lambda-rhs)./(1+abs(rhs)+abs(A)*abs(lambda)));

function lambda = solveMultipliers(A,rhs)
% Redundant equalities need not have unique multipliers.
if exist('lsqminnorm','builtin') || exist('lsqminnorm','file')
    lambda = lsqminnorm(A,rhs);
else
    lambda = A\rhs;
end
