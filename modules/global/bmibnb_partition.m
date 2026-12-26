function bounds = bmibnb_partition(p,options,spliton,x_min)
% Prefer interior singularities, inflections and stationary points before
% applying the generic branching rule.

L = p.lb(spliton);
U = p.ub(spliton);
for i = 1:length(p.evalMap)
    if ~isempty(p.evalMap{i}.properties.singularity)
        if isequal(spliton, p.evalMap{i}.variableIndex)
            poles = p.evalMap{i}.properties.singularity;
            if isa(poles,'function_handle')
                poles = poles(p.lb(spliton),p.ub(spliton));
            end
            poles = poles(1:3:end);
            first = find(poles>p.lb(spliton) & poles<p.ub(spliton),1);
            if ~isempty(first)
                bounds = [p.lb(spliton) poles(first) p.ub(spliton)];
                return
            end
        end
    end
    if ~isempty(p.evalMap{i}.properties.inflection)
        if isequal(spliton, p.evalMap{i}.variableIndex)
            if isa(p.evalMap{i}.properties.inflection,'function_handle')
                inflections = p.evalMap{i}.properties.inflection(p.lb(spliton),p.ub(spliton));
            else
                inflections = p.evalMap{i}.properties.inflection;
            end
            % Find first non-infinite inflection point in interval
            for k = 1:length(inflections)/2
                if ~isinf(inflections(2*k-1)) && (inflections(2*k-1) > p.lb(spliton)) && (inflections(2*k-1) < p.ub(spliton))
                    bounds = [p.lb(spliton) inflections(2*k-1) p.ub(spliton)];
                    return
                end
            end
        end
    end
    stationary = p.evalMap{i}.properties.stationary;
    if ~isempty(stationary) && isequal(spliton,p.evalMap{i}.variableIndex)
        if isa(stationary,'function_handle')
            xS = stationary(L,U);
            if nargout(stationary)<=1 && ~isempty(xS)
                % Single-output callbacks supply a location/value pair.
                xS = xS(1);
            end
        else
            % Static data is a location, optionally followed by f(x).
            xS = stationary(1);
        end
        xS = xS(xS>L & xS<U);
        if ~isempty(xS)
            [~,loc] = min(abs(L/2+U/2-xS));
            bounds = [L xS(loc) U];
            return
        end
    end
end
if ~isempty(p.possibleSol) && any(spliton == p.possibleSol(:,1))
    % Simple box-constrained min x'*Q*x with negative element Q_ii will
    % have optimal point at bound
    bounds = [L nan U];
    return
end
omega = strcmp(options.bmibnb.branchrule,'omega') && ...
    ~isempty(x_min) && isfinite(x_min(spliton));
if omega
    x = max(L,min(x_min(spliton),U));
end
if isfinite(L) && isfinite(U)
    center = L/2+U/2;
    if omega
        center = x/2+center/2;
    end
elseif omega
    lower = max(min(-1,x-1),L);
    upper = min(max(1,x+1),U);
    center = lower/2+upper/2;
else
    center = 0;
end
% Bisection of a half-line needs a finite point inside the original
% domain, even if the finite endpoint is far from zero.
if isinf(U) && center<=L
    center = min(realmax,L+max(1,abs(L)/2));
elseif isinf(L) && center>=U
    center = max(-realmax,U-max(1,abs(U)/2));
end
bounds = [L center U];
