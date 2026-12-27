function [f,df,xevaledout] = fmincon_fun_liftlayer(x,model)

if ~isempty(model.lift)
    xlift = zeros(length(model.linearindicies),1);
    xlift(model.lift.linearIndex) = x;
    xlift(model.lift.liftedIndex) = model.lift.d + model.lift.T*x;
    x = xlift;
end
% Line searches only need the objective value.
if nargout<2
    f = fmincon_fun(x,model);
    return
end
[f,df,xevaledout] = fmincon_fun(x,model);
if ~isempty(model.lift) && ~isempty(df)
    df = df(:)';
    df = df(model.lift.linearIndex) + df(model.lift.liftedIndex)*model.lift.T;
end
