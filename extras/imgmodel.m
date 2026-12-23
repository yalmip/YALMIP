function [Fimage,objimage,x,y] = imgmodel(F,obj,options)
% IMGMODEL Explicitely removes equality constraints from model.
%
% [Fi,hi,x,y] = imgmodel(F,h)
%
% Input
%  F   : Constraint in form F(x)>0, Ax=b
%  h   : objective function h(x)
%
% Output
%  Fi  : Constraints in form F(y)>0
%  hi  : objective function h(y)
%  x   : original variables
%  z   : old variables expressed in basis y
%
% To obtain a solution in the original variables x, use assign(x,double(y))
%
% Note that this reduction is automatically done when you call solvesdp and use 
% a solver that cannot handle equality constraints. Hence, there is typically no
% reason to use this command, unless some further manipulations are going
% to be done.
%
% See also DUALIZE, PRIMALIZE

% A single constraint uses the same reduction as a list of constraints.
if nargin < 3
    [Fimage,objimage,x,y] = imgmodel(lmi(F),obj);
else
    [Fimage,objimage,x,y] = imgmodel(lmi(F),obj,options);
end
