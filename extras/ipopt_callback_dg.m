function G = ipopt_callback_dg(x,model)

x = x(:);
if ~isequal(x,model.callbackCache.jacobianPoint)
    ipopt_callback_g(x,model);
end
G = model.callbackCache.jacobian;
if model.dense
    G = full(G);
end
