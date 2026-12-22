function [Ax,Ay,b,K] = convexhullConcave(varargin)
% Tangents above and a chord below a concave scalar function.
[Ax,Ay,b,K] = convexhullScalar(-1,varargin{:});
