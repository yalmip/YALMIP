function [Ax,Ay,b,K] = createConvexHullMethodConvex(xL,xU,f,df,dummy)
% Find an interior support approximately parallel to the chord.
fL = f(xL);
fU = f(xU);
dfL = df(xL);
dfU = df(xU);
x1 = xL;
x2 = xU;
xM = x1/2+x2/2;
dfM = df(xM);
target = (fU-fL)/(xU-xL);
for i = 1:4
    if ~isreal(dfM) || ~isreal(target) || ~isfinite(target)
        break
    end
    if dfM>target
        x2 = xM;
    else
        x1 = xM;
    end
    xM = x1/2+x2/2;
    dfM = df(xM);
end
[Ax,Ay,b,K] = convexhullConvex(xL,xM,xU,fL,f(xM),fU,dfL,dfM,dfU);
