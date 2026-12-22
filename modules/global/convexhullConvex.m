function [Ax,Ay,b,K] = convexhullConvex(varargin)
% Tangents below and a chord above a convex scalar function.
[Ax,Ay,b,K] = convexhullScalar(1,varargin{:});
