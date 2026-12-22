function [Ax,Ay,b,K] = createConvexHullMethodConcave(xL,xU,f,df,dummy)
% Generate supports for -f and substitute -y for the output.
[Ax,Ay,b,K] = createConvexHullMethodConvex(xL,xU,@(x)-f(x),@(x)-df(x));
Ay = -Ay;
