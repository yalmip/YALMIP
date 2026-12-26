function [f,model] = penlab_callback_f(x,model)

f = model.callbackCache.objective(x(:),model);
