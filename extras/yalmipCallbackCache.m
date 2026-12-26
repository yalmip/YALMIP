classdef yalmipCallbackCache < handle
    % A compiled nonlinear model shares its evaluations between callbacks.
    % Different models can have the same point and derivative request.
    properties (Transient)
        point
        values
        derivative
        objectivePoint
        cost
        gradient
        jacobianPoint
        jacobian
        constraints
    end
    methods
        function values = evaluate(cache,x,model)
            if ~isempty(cache.values) && isequal(x,cache.point)
                values = cache.values;
                return
            end
            values = zeros(1,numel(model.c));
            values(model.linearindicies) = x;
            values = apply_recursive_evaluation(model,values);
            cache.point = x;
            cache.values = values;
        end

        function [f,df] = objective(cache,x,model)
            % Several interfaces request the value and gradient separately.
            if ~isempty(cache.cost) && isequal(x,cache.objectivePoint)
                f = cache.cost;
                df = cache.gradient;
            else
                [f,df] = fmincon_fun_liftlayer(x,model);
                cache.objectivePoint = x;
                cache.cost = f;
                cache.gradient = df;
            end
        end
    end
end
