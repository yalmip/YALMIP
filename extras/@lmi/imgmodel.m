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
    % The image is assembled from the compiler output. SeDuMi does
    % not accept exponential or power cones.
    if ~isempty(F) && any(cellfun(@(c) any(c.type==[20 21 22 58]),F.clauses))
        options = sdpsettings('solver','none','remove',1);
    else
        options = sdpsettings('solver','sedumi','remove',1);
    end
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

K = model.K;
if any(K.c)
    error('YALMIP:imgmodel:Complementarity','Cannot construct an image model for complementarity constraints.')
end
% Follow the exact block order in lmi2sedumistruct. Power cone sizes
% include the final exponent row, and each exponential cone has 3 rows.
vars = getvariables(y);
Fimage = lmi([]);
start = 1;
if K.l
    Fimage = Fimage + imageBlock(model.F_struc(1:K.l,:),vars,K.l,1,2);
    start = start + K.l;
end
for n = K.q(K.q>0)
    Fimage = Fimage + imageBlock(model.F_struc(start:start+n-1,:),vars,n,1,4);
    start = start+n;
end
for n = K.r(K.r>0)
    Fimage = Fimage + imageBlock(model.F_struc(start:start+n-1,:),vars,n,1,5);
    start = start+n;
end
if K.e
    Fimage = Fimage + imageBlock(model.F_struc(start:start+3*K.e-1,:),vars,3,K.e,21+(K.e>1));
    start = start+3*K.e;
end
for n = K.p(K.p>0)
    Fimage = Fimage + imageBlock(model.F_struc(start:start+n-1,:),vars,n,1,20);
    start = start+n;
end
for n = K.s(K.s>0)
    Fimage = Fimage + imageBlock(model.F_struc(start:start+n^2-1,:),vars,n,n,1);
    start = start+n^2;
end

objimage = model.c'*y+y'*model.Q*y+model.f;

x = recover(recoverdata.used_variables);
y = recoverdata.H*y+recoverdata.x_equ;

function F = imageBlock(B,vars,n,m,type)
% An equation can fix an entire block, even to an infeasible value.
% Preserve its cone type when there are no remaining nonzero coefficients.
used = find(any(B(:,2:end),1));
if isempty(used)
    used = 1;
end
z = sdpvar(n,m,[],vars(used),B(:,[1 1+used]),type);
F = lmi(z,[],[],[]);
