function [df,model] = penlab_callback_df(x,model)

[~,df] = model.callbackCache.objective(x(:),model);
df = df(:);
