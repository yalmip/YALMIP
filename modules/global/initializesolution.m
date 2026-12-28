function [p,x_min,upper] = initializesolution(p,x_min,upper,feastol)

if nargin < 4
    eqtol = p.options.bmibnb.eqtol;
    pdtol = p.options.bmibnb.pdtol;
    midpointSlack = pdtol;
else
    % BNB uses one tolerance for all constraints, including bounds.
    eqtol = feastol;
    pdtol = feastol;
    midpointSlack = -feastol;
end

% Evaluating a lifted warm start outside an operator's real domain can
% produce complex or infinite entries. Fall back to the usual seeds and keep this
% start out of the real-valued relaxation solver.
if p.options.warmstart && (~isreal(p.x0) || any(~isfinite(p.x0)))
    p.options.warmstart = 0;
    p.x0 = [];
end

% A singleton constraint may have been absorbed into a bound. A small
% bound violation can then be large in the original row or objective.
% Project before evaluating the dependent variables and scoring the seed.
if p.options.warmstart
    x = min(p.ub,max(p.lb,p.x0));
    z = evaluate_nonlinear(p,x);
    if validSeed(p,z,eqtol,-pdtol)
        upper_ = computecost(p.f,p.c,p.Q,z,p);
        if isfinite(upper_) && upper_ <= upper
            upper = upper_;
            x_min = z;
        end
    end
else
    % Save for later
    startx0 = p.x0;
    
    p.x0 = zeros(length(p.c),1);
    % Avoid silly warnings
    if ~isempty(p.evalMap)
        for i = 1:length(p.evalMap)
            if (isequal(p.evalMap{i}.fcn,'log') || isequal(p.evalMap{i}.fcn,'log2') || isequal(p.evalMap{i}.fcn,'log10'))
                p.x0(p.evalMap{i}.variableIndex) = (p.lb(p.evalMap{i}.variableIndex) +  p.ub(p.evalMap{i}.variableIndex))/2;
            end
        end
    end
    p = correctEXPConeClosureInitial(p);
    x = min(p.ub,max(p.lb,p.x0));
    if nargin<4 && ~isempty(p.bilinears) && isempty(p.evalMap) && ...
            isempty(p.binary_variables) && isempty(p.integer_variables)
        % A projected zero cannot satisfy x*y >= L > 0 on the positive
        % orthant. Try the balanced point of the product tangent before
        % the ordinary midpoint. All constraints are still checked below.
        a = p.bilinears(:,2);
        b = p.bilinears(:,3);
        L = p.lb(p.bilinears(:,1));
        use = a~=b & L>0 & L<p.ub(p.bilinears(:,1)) & ...
            p.lb(a)>=0 & p.lb(b)>=0 & x(a).*x(b)<L;
        if any(use)
            v = [a(use);b(use)];
            target = accumarray(v,repmat(sqrt(L(use)),2,1),[numel(x) 1],@max);
            x(v) = min(p.ub(v),max(x(v),target(v)));
        end
    end
    z = evaluate_nonlinear(p,x);
    z = propagateAuxilliary(p,z);
    z = sdpextendsolution(p,z);
    if validSeed(p,z,eqtol,-pdtol)
        upper_ = computecost(p.f,p.c,p.Q,z,p);
        if isfinite(upper_) && upper_ <= upper
            upper = upper_;
            x_min = z;
        end
    end
    p.x0 = (p.lb + p.ub)/2;
    p.x0(isinf(p.ub))=p.lb(isinf(p.ub));
    p.x0(isinf(p.lb))=p.ub(isinf(p.lb));
    p.x0(isinf(p.lb) & isinf(p.ub))=0;
    if ~isempty(p.integer_variables)
        p.x0(p.integer_variables) = round(p.x0(p.integer_variables));
    end
    if ~isempty(p.binary_variables)
        binary = p.binary_variables;
        if p.binarycardinality.up < numel(binary)
            % Reserve places for forced ones, then try the cheapest free
            % binaries in the seed that will actually be evaluated.
            forced = p.lb(binary)>0;
            free = binary(~forced & p.ub(binary)>=1);
            count = min(numel(free),max(0,floor(p.binarycardinality.up)-nnz(forced)));
            [~,order] = sort(p.c(free));
            p.x0(binary) = forced;
            p.x0(free(order(1:count))) = 1;
        else
            p.x0(binary) = round(p.x0(binary));
        end
    end
    p = correctEXPConeClosureInitial(p);
    x = p.x0;
    x(isinf(x))=eps;
    x(isnan(x))=eps;
    x = min(p.ub,max(p.lb,x));
    z = evaluate_nonlinear(p,x);
    z = propagateAuxilliary(p,z);  
    z = sdpextendsolution(p,z);
    if validSeed(p,z,eqtol,midpointSlack)
        tempcost = computecost(p.f,p.c,p.Q,z,p);
        if isfinite(tempcost) && tempcost < upper
            upper = tempcost;
            x_min = z;
        end
    end    
    p.x0 = startx0;
end


function ok = validSeed(p,z,eqtol,minSlack)
% A pole can give an infinite slack and a finite objective. Reject such
% points before computing any residuals, including cone eigenvalues.
ok = isreal(z) && all(isfinite(z));
if ~ok
    return
end
% A fractional starting point may seed the relaxation but cannot bound
% the integer optimum. Check the actual values used to compute the cost.
binary = z(p.binary_variables);
integer = z(p.integer_variables);
ok = all(binary==0 | binary==1) && all(integer==round(integer));
if ok && isfield(p,'semibounds') && isstruct(p.semibounds) && ~isempty(p.semicont_variables)
    x = z(p.semicont_variables);
    ok = all(x==0 | (x>=p.semibounds.lb & x<=p.semibounds.ub));
end
if ok && ~isempty(p.evalMap)
    ok = outsideForbiddenRegions(p,z);
end
if ok
    residual = constraint_residuals(p,z);
    ok = all(residual(1:p.K.f)>=-eqtol) && all(residual(1+p.K.f:end)>=minSlack);
end

function z = propagateAuxilliary(p,z)

try
    % New feature. If we introduce new variables xx = f(x) to be used
    % in a nonlinear operator, we can derive its value when x is chosen
    
    if ~isempty(p.aux_variables)
        if p.K.f > 1
            A = p.F_struc(1:p.K.f,2:end);
            b = p.F_struc(1:p.K.f,1);
            for i = 1:length(p.aux_variables)
                j = find(A(:,p.aux_variables(i)));
                if length(j)==1
                    if A(j,p.aux_variables(i))==1
                        z(p.aux_variables(i)) = -b(j)-A(j,:)*z;
                    end
                end
            end
            z = evaluate_nonlinear(p,z);
        end
    end
catch
end
