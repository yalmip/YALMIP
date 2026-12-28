function f = ipoptgp_callback_f(x,prob)
f = fmincon_fungp(x(:),prob);
