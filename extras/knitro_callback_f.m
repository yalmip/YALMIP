function [f,df] = knitro_callback_f(x,model)

[f,df] = model.callbackCache.objective(x(:),model);
