function [Ax,Ay,b,K] = convexhullConcave2D(x1,f1,df1,x2,f2,df2,x3,f3,df3,x4,f4,df4,x5,f5,df5)
% Apply the convex construction to -f and substitute -y for its output.
[Ax,Ay,b,K] = convexhullConvex2D(x1,-f1,-df1,x2,-f2,-df2,x3,-f3,-df3,x4,-f4,-df4,x5,-f5,-df5);
Ay = -Ay;
