function [f,df,xevaledout,dx] = fmincon_fun(x,model)

global latest_xevaled
global latest_x_xevaled

% Apply the precomputed evaluation scheme (if necessary)
xevaled = zeros(1,length(model.c));
xevaled(model.linearindicies) = x;
if ~model.SimpleLinearObjective
    if isequal(x,latest_x_xevaled)
        xevaled = latest_xevaled;
    else       
        xevaled = apply_recursive_evaluation(model,xevaled);
        latest_xevaled = xevaled;
        latest_x_xevaled = x;
    end
end
xevaledout=xevaled;

xevaled = xevaled(:);
if model.SimpleLinearObjective
    f = model.f + model.c'*xevaled;
else
    f = model.f + (model.c'+xevaled'*model.Q)*xevaled;
    if isnan(f)
        f = inf;
    end
end
f=full(f);
df = [];
dx = [];
if nargout==1 || ~model.derivative_available
    return
elseif model.SimpleLinearObjective
    df = full(model.c(model.linearindicies));
elseif model.SimpleQuadraticObjective
    df = full(model.c(model.linearindicies) + 2*model.Q(model.linearindicies,model.linearindicies)*x);
elseif model.SimpleNonlinearObjective
    x = x(:);
    pattern = model.objectiveDiff;
    factors = x(pattern.variable);
    partial = factors.^(pattern.power-1);
    if pattern.multi
        % Multiply by the other factors on each side. Dividing by the
        % differentiated variable would lose valid derivatives at zero.
        values = factors.^pattern.power;
        term = pattern.term;
        left = 1;
        right = 1;
        for i = 2:numel(term)
            j = numel(term)+1-i;
            if term(i)==term(i-1)
                left = left*values(i-1);
                partial(i) = partial(i)*left;
            else
                left = 1;
            end
            if term(j)==term(j+1)
                right = right*values(j+1);
                partial(j) = partial(j)*right;
            else
                right = 1;
            end
        end
    end
    if pattern.signomial
        partial(isnan(partial)) = 0;
    end
    idx = model.linearindicies;
    df = accumarray(pattern.variable,pattern.weight.*real(partial),[numel(x) 1]);
    df = full(df + model.c(idx) + 2*model.Q(idx,idx)*x);
elseif nargout > 1
    requested = model.c | any(model.Q,2);
    [i,j,k] = find((model.deppattern(find(requested),:)));
    requested(j) = 1;
    dx = apply_recursive_differentiation(model,xevaled,requested,model.frecursivederivativeprecompute); 
    df = model.c'*dx+2*xevaled'*model.Q*dx;
    df = full(df);
else
    df = [];
end






