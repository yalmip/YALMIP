function [F,G] = snoptgp_callback(x,mmodel)
persistent model
if nargin > 1
    model = mmodel;
    return
end

if nargout > 1
    [f,df] = fmincon_fungp(x,model);
    [g,geq,dg,dgeq] = fmincon_congp(x,model);
    G = [df;dg';dgeq'];
else
    f = fmincon_fungp(x,model);
    [g,geq] = fmincon_congp(x,model);
end
F = [f;g;geq];
