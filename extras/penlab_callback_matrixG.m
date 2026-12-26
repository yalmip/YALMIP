function [G,model] = penlab_callback_matrixG(x,k,model)

x = x(:);
xevaled = model.callbackCache.evaluate(x,model);
    
vecG = model.vecF{k}*[1;xevaled];
G = reshape(vecG,model.K.s(k),model.K.s(k));
