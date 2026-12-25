function p = update_one_inverseeval_bound(p,i,L,U)

arg = p.evalMap{i}.variableIndex;
xL = p.lb(arg);
xU = p.ub(arg);
if ~all(xL==xU)
    fL = p.lb(p.evalMap{i}.computes);
    fU = p.ub(p.evalMap{i}.computes);
    try
        if ~isempty(p.evalMap{i}.properties.inverse)
            % Invert only bounds tighter than the forward image [L,U].
            % Near saturation erfinv(erf(x)) can differ from x by far
            % more than roundoff, or even be infinite for a finite x.
            if nargin<4
                [~,L,U] = update_one_eval_bound(p,i);
            end
            op = p.evalMap{i}.properties;
            increasing = strcmpi(op.monotonicity,'increasing');
            if fL>fU || (~increasing && ~strcmpi(op.monotonicity,'decreasing'))
                return
            end
            % Round an independent bound outwards before inversion to
            % cover values that round to the same floating-point endpoint.
            if fL>L && isfinite(fL) && fL-eps(fL)>op.range(1)
                v = feval(op.inverse,fL-eps(fL),p.evalMap{i}.arg{2:end-1});
                if increasing
                    p.lb(arg) = max(xL,v);
                else
                    p.ub(arg) = min(xU,v);
                end
            end
            if fU<U && isfinite(fU) && fU+eps(fU)<op.range(2)
                v = feval(op.inverse,fU+eps(fU),p.evalMap{i}.arg{2:end-1});
                if increasing
                    p.ub(arg) = min(xU,v);
                else
                    p.lb(arg) = max(xL,v);
                end
            end
        elseif ~isempty(p.evalMap{i}.properties.inversebounds)
            [invfiL,invfiU] = feval(p.evalMap{i}.properties.inversebounds,fL,fU,xL,xU);
             p.lb(arg) = max(p.lb(arg),invfiL);
             p.ub(arg) = min(p.ub(arg),invfiU);
        end
    catch
    end
end
