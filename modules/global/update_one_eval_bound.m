function [p,L,U] = update_one_eval_bound(p,i)

% This function computes upper and lower bounds on the scalar nonlinear
% nonlinear functions modelled using nonlinear evaluation-based operators.
% Given a lower bound xL and upper bound xU on x, find upper and lower
% bounds on f(x)

arg = p.evalMap{i}.variableIndex;
xL = p.lb(arg);
xU = p.ub(arg);
L = -inf;
U = inf;
if ~isempty(p.evalMap{i}.properties.bounds)
    % A bound generator is available!
    try
        % Default operators return [L,U]
        [L,U] = feval(p.evalMap{i}.properties.bounds,xL,xU,p.evalMap{i}.arg{2:end-1});
    catch
        % but to use anonymous functions in blackbox we support 
        [LU] = feval(p.evalMap{i}.properties.bounds,xL,xU);
        L = LU(1);
        U = LU(2);
    end
else
    if isa(p.evalMap{i}.properties.monotonicity,'char')
        monotonicity = p.evalMap{i}.properties.monotonicity;
    elseif isa(p.evalMap{i}.properties.monotonicity,'function_handle')
        monotonicity =  p.evalMap{i}.properties.monotonicity(xL,xU);
    elseif ~isempty(p.evalMap{i}.properties.stationary) && (isequal(p.evalMap{i}.properties.convexity,'convex') || isequal(p.evalMap{i}.properties.convexity,'concave'))
         monotonicity = DeriveMonotonicityFromStationary(p.evalMap{i}.properties,xL,xU);
    elseif ~isempty(p.evalMap{i}.properties.stationary) && (isequal(p.evalMap{i}.properties.shape,'bell-shape') || isequal(p.evalMap{i}.properties.shape,'v-shape'))
         monotonicity = DeriveMonotonicityFromShape(p.evalMap{i}.properties,xL,xU);         
    else
        monotonicity = 'none';
    end
    
    if strcmpi(monotonicity,'increasing')
        % No generator is available, but bound follows from monotinicity
        arg = p.evalMap{i}.arg;
        if length(arg{1}) > 1 && ~strcmp(p.evalMap{i}.fcn,'blackbox')
            disp(['The ' p.evalMap{i}.fcn ' operator does not have a bound operator'])
            disp('This is required for multi-input single output operators');
            error('Missing bound operator');
        end
        arg{1} = xL;
        L = real(feval(p.evalMap{i}.fcn,arg{1:end-1}));
        if isnan(L)            
            L = p.evalMap{i}.properties.range(1);                        
        end
        arg{1} = xU;
        U = real(feval(p.evalMap{i}.fcn,arg{1:end-1}));
        if isnan(U)            
            U = p.evalMap{i}.properties.range(2);            
        end
    elseif strcmpi(monotonicity,'decreasing')
        arg = p.evalMap{i}.arg;
        arg{1} = xL;
        U = real(feval(p.evalMap{i}.fcn,arg{1:end-1}));
        if isnan(U)            
            U = p.evalMap{i}.properties.range(2);            
        end
        arg{1} = xU;
        L = real(feval(p.evalMap{i}.fcn,arg{1:end-1}));
        if isnan(L)            
            L = p.evalMap{i}.properties.range(1);                        
        end
    elseif isequal(p.evalMap{i}.properties.convexity,'convex') && ~isempty(p.evalMap{i}.properties.stationary)
        stationary_x = p.evalMap{i}.properties.stationary(1);
        arg = p.evalMap{i}.arg;
        arg{1} = xL;
        val_left = real(feval(p.evalMap{i}.fcn,arg{1:end-1}));
        arg{1} = xU;
        val_right = real(feval(p.evalMap{i}.fcn,arg{1:end-1}));
        if xL >= stationary_x || xU <= stationary_x
            L = min(val_left,val_right);
        else
            arg{1} = stationary_x;
            L = real(feval(p.evalMap{i}.fcn,arg{1:end-1}));
        end
        U = max(val_left,val_right);
    elseif isequal(p.evalMap{i}.properties.convexity,'concave') && ~isempty(p.evalMap{i}.properties.stationary)
        stationary_x = p.evalMap{i}.properties.stationary(1);
        arg = p.evalMap{i}.arg;
        arg{1} = xL;
        val_left = real(feval(p.evalMap{i}.fcn,arg{1:end-1}));
        arg{1} = xU;
        val_right = real(feval(p.evalMap{i}.fcn,arg{1:end-1}));
        if xL >= stationary_x || xU <= stationary_x
            U = max(val_left,val_right);
        else
            arg{1} = stationary_x;
            U = real(feval(p.evalMap{i}.fcn,arg{1:end-1}));
        end
        L = min(val_left,val_right);
    elseif isscalar(xL) && isfinite(xL) && isfinite(xU) && ...
            (xL==xU || (xU-xL<=100 && ...
            ((isfield(p,'integer_variables') && ismember(arg,p.integer_variables)) || ...
             (isfield(p,'binary_variables') && ismember(arg,p.binary_variables)))))
        % Fixed arguments and small discrete domains can be exhausted.
        % Samples from a continuous interval cannot bound its extrema.
        if xL==xU
            points = xL;
        else
            points = ceil(xL):floor(xU);
        end
        args = p.evalMap{i}.arg;
        vals = arrayfun(@(x)feval(p.evalMap{i}.fcn,x,args{2:end-1}),points);
        if ~isempty(vals) && isreal(vals) && all(isfinite(vals))
            L = min(vals);
            U = max(vals);
        end
    end
end
p.lb(p.evalVariables(i)) = max([p.lb(p.evalVariables(i)) L],[],2);
p.ub(p.evalVariables(i)) = min([p.ub(p.evalVariables(i)) U],[],2);
