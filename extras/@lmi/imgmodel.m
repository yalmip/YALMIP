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

F = flatten(F);
if ~isreal(F) || ~isreal(obj)
    error('Cannot construct an image model for a complex-valued problem.')
end
if ~islinear(F) || ~islinear(obj)
    error('Cannot construct an image model for a nonlinear problem.')
end
% A binvar or intvar declaration need not appear as a separate clause.
discrete = union(yalmip('binvariables'),yalmip('intvariables'));
discrete = union(discrete,yalmip('semicontvariables'));
if any(is(F,'integer')) || any(is(F,'binary')) || ...
        (~isempty(discrete) && any(ismember([getvariables(F) getvariables(obj)],discrete)))
    error('YALMIP:imgmodel:Discrete','Cannot construct an image model for a discrete problem.')
end

if nargin < 3
    options = sdpsettings('solver','sedumi','remove',1);
else
    options = sdpsettings(options,'remove',1);
end
    
if any(is(F,'equality'))
    [model,recoverdata,~,diagnostic] = compileinterfacedata(F,[],[],obj,options,0);
    if isfield(diagnostic,'problem')
        if diagnostic.problem == 1
            warning('Problem is infeasible');
            Fimage = [];
            objimage = [];
            x = [];
            y = [];
            return
        elseif diagnostic.problem~=0
            error('YALMIP:imgmodel:Compilation','%s',diagnostic.info)
        end
    end
    if isempty(model)
        Fimage = [];
        objimage = [];
        x = [];
        y = [];
        warning('Reduced problem does not have free variables. Optimal solution computed');
        return
    elseif model.K.f || isfield(model.K,'fold')
        error('YALMIP:imgmodel:Equalities','The model does not support a change of basis.')
    end
else
    Fimage = F;
    objimage = obj;
    x  = recover(unique([depends(obj) depends(F)]));
    y = x;
    return
end

y = sdpvar(length(model.c),1);

vecF = model.F_struc*[1;y];
K = model.K;
Fimage = lmi([]);
start = 1;
if any(model.K.l)
    Fimage = Fimage + lmi(vecF(start:start+K.l-1) >= 0);
    start = start + K.l;
end

if any(model.K.q)
    for i = 1:length(model.K.q)
        z = vecF(start:start+K.q(i)-1);
        Fimage = Fimage + lmi(cone(z(2:end),z(1)));
        start = start + K.q(i);
    end
end

if any(model.K.s)
    for i = 1:length(model.K.s)
        z = vecF(start:start+K.s(i)^2-1);
        Fimage = Fimage + lmi(reshape(z,K.s(i),K.s(i)));
        start = start + K.s(i)^2;
    end
end

objimage = model.c'*y+y'*model.Q*y+model.f;

x = recover(recoverdata.used_variables);
y = recoverdata.H*y+recoverdata.x_equ;
