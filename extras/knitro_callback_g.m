function [g,geq,dg,dgeq] = knitro_callback_g(x,model)

x = x(:);
entry = model.callbackCache.constraints;
if ~isempty(entry) && isequal(x,entry.x)
    g = entry.g;
    geq = entry.geq;
    dg = entry.dg;
    dgeq = entry.dgeq;
else
    [g,geq,dg,dgeq] = fmincon_con(x,model);
    model.callbackCache.constraints = struct('x',x,'g',g,'geq',geq,'dg',dg,'dgeq',dgeq);
end
